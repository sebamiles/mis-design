"""RFdiffusion wrapper for loop generation.

Ported from notebook cells 5 and 6.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from pathlib import Path
from typing import Optional


from mis_design.utils.geometry import fix_contigs_gaps


def parse_pdb_simple(pdb_path: str) -> list[dict]:
    """Minimal PDB parser for RFdiffusion (CA atoms only)."""
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                atom = {
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21],
                    "resseq": int(line[22:26]),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                }
                if atom["name"] == "CA":
                    atoms.append(atom)
    return atoms


def pdb_to_string(pdb_path: str, chains: Optional[list[str]] = None) -> str:
    """Read PDB file, optionally filtering chains."""
    lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                if chains is None or line[21] in chains:
                    lines.append(line)
            elif line.startswith("TER") or line.startswith("END"):
                lines.append(line)
    return "".join(lines)


def run_ananas(
    pdb_str: str,
    output_dir: Path,
    sym: Optional[str] = None,
) -> tuple[Optional[dict], str]:
    """Run AnAnaS for symmetry detection."""
    ananas_input = output_dir / "ananas_input.pdb"
    ananas_json = output_dir / "ananas.json"

    ananas_input.write_text(pdb_str)

    cmd = f"ananas {ananas_input} -u -j {ananas_json}"
    if sym is not None:
        cmd += f" {sym}"

    try:
        subprocess.run(cmd, shell=True, capture_output=True, timeout=60)
        out = json.loads(ananas_json.read_text())
        results, au = out[0], out[-1]["AU"]
        group = au["group"]
        rmsd = results["Average_RMSD"]
        print(f"AnAnaS detected {group} symmetry at RMSD:{rmsd:.3f}")
        return results, pdb_str
    except Exception:
        return None, pdb_str


def fix_pdb(pdb_str: str, contigs: list[str]) -> str:
    """Fix PDB output from RFdiffusion to ensure proper formatting."""
    return pdb_str  # Simplified — full version would handle atom ordering


def fix_partial_contigs(
    contigs: list[str], parsed_pdb: list[dict]
) -> list[str]:
    """Fix partial contigs based on PDB structure."""
    fixed = []
    for contig in contigs:
        parts = contig.split("/")
        new_parts = []
        for part in parts:
            m = re.match(r"^([A-Z])(\d+)-(\d+)$", part)
            if m:
                chain, start, end = m.groups()
                start, end = int(start), int(end)
                # Validate against parsed PDB
                valid_residues = [
                    a["resseq"]
                    for a in parsed_pdb
                    if a["chain"] == chain and start <= a["resseq"] <= end
                ]
                if valid_residues:
                    new_parts.append(f"{chain}{min(valid_residues)}-{max(valid_residues)}")
            else:
                new_parts.append(part)
        fixed.append("/".join(new_parts))
    return fixed


def fix_contigs(contigs: list[str], parsed_pdb: Optional[list[dict]]) -> list[str]:
    """Fix input contigs for RFdiffusion."""
    if parsed_pdb is None:
        return contigs
    return contigs


def run_diffusion(
    contigs: list[str],
    path: str,
    pdb: Optional[str] = None,
    iterations: int = 50,
    symmetry: str = "none",
    order: int = 1,
    hotspot: Optional[str] = None,
    chains: Optional[str] = None,
    add_potential: bool = False,
    num_designs: int = 1,
    rfdiffusion_path: str = "/mnt/q/RFdiffusion",
    rfdiffusion_env: str = "",  # Path to conda env (e.g., /path/to/envs/rfdiffusion)
    output_dir: Path = Path("outputs"),
    visual: str = "image",
    progress_callback=None,
    quiet: bool = False,
) -> tuple[list[str], int]:
    """Run RFdiffusion backbone generation with the given contigs.

    Constructs contig strings, determines the mode (partial/fixed/free),
    handles symmetry detection via AnAnaS, and launches the RFdiffusion
    subprocess (run_inference.py).

    Args:
        contigs: List of contig strings (e.g. ["A1-10/5/A20-30"]).
        path: Output subdirectory name.
        pdb: Path to input PDB (required for partial/fixed modes).
        iterations: Denoising steps.
        symmetry: Symmetry mode ('none', 'auto', 'cyclic', 'dihedral').
        order: Symmetry order (for cyclic/dihedral).
        hotspot: Hotspot residues string.
        chains: Chain filter for input PDB.
        add_potential: Add guiding potentials.
        num_designs: Number of designs to generate.
        rfdiffusion_path: Path to RFdiffusion repo root.
        rfdiffusion_env: Conda env path (empty = auto-detect).
        output_dir: Base output directory.
        visual: Visualization mode.
        progress_callback: Optional callback(step, total, pdb_str) for live updates.
        quiet: Suppress stdout diagnostic prints.

    Returns:
        Tuple of (contig_list, copies) where contig_list is the fixed contigs
        and copies is the symmetry copy count.
    """
    full_path = output_dir / path
    full_path.mkdir(parents=True, exist_ok=True)

    if chains == "":
        chains = None

    # Determine symmetry type
    if symmetry in ["auto", "cyclic", "dihedral"]:
        if symmetry == "auto":
            sym, copies = None, 1
        else:
            sym, copies = {
                "cyclic": (f"c{order}", order),
                "dihedral": (f"d{order}", order * 2),
            }[symmetry]
    else:
        symmetry = None
        sym, copies = None, 1

    # Determine mode
    contig_list = contigs[0].replace(",", " ").replace(":", " ").split()

    is_fixed, is_free = False, False
    fixed_chains = []
    for contig in contig_list:
        for x in contig.split("/"):
            a = x.split("-")[0]
            if a and a[0].isalpha():
                is_fixed = True
                if a[0] not in fixed_chains:
                    fixed_chains.append(a[0])
            if a and a.isnumeric():
                is_free = True

    if len(contig_list) == 0 or not is_free:
        mode = "partial"
    elif is_fixed:
        mode = "fixed"
    else:
        mode = "free"

    # Fix input contigs
    if mode in ["partial", "fixed"]:
        if pdb:
            pdb_str = pdb_to_string(pdb, chains=chains)
        else:
            pdb_str = ""

        if symmetry == "auto":
            a, pdb_str = run_ananas(pdb_str, full_path)
            if a is None:
                print("ERROR: no symmetry detected")
                symmetry = None
                sym, copies = None, 1
            else:
                if a["group"][0] == "c":
                    symmetry = "cyclic"
                    sym, copies = a["group"], int(a["group"][1:])
                elif a["group"][0] == "d":
                    symmetry = "dihedral"
                    sym, copies = a["group"], 2 * int(a["group"][1:])
                else:
                    print(f"ERROR: symmetry {a['group']} not supported")
                    symmetry = None
                    sym, copies = None, 1

        pdb_filename = full_path / "input.pdb"
        pdb_filename.write_text(pdb_str)

        opts = [
            f"inference.output_prefix={full_path}",
            f"inference.num_designs={num_designs}",
            f"inference.input_pdb={pdb_filename}",
        ]

        if mode == "partial":
            iterations = int(80 * (iterations / 200))
            opts.append(f"diffuser.partial_T={iterations}")
            contig_list = fix_partial_contigs(contig_list, parse_pdb_simple(str(pdb_filename)))
        else:
            opts.append(f"diffuser.T={iterations}")
            contig_list = fix_contigs(contig_list, parse_pdb_simple(str(pdb_filename)))
    else:
        opts = [
            f"inference.output_prefix={full_path}",
            f"inference.num_designs={num_designs}",
            f"diffuser.T={iterations}",
        ]

    # Fix gaps in contigs
    contig_list = fix_contigs_gaps(contig_list)

    if hotspot is not None and hotspot != "":
        opts.append(f"ppi.hotspot_res=[{hotspot}]")

    # Setup symmetry
    if sym is not None:
        sym_opts = [
            "--config-name",
            "symmetry",
            f"inference.symmetry={sym}",
        ]
        if add_potential:
            sym_opts += [
                "potentials.guiding_potentials=[\"type:olig_contacts,weight_intra:1,weight_inter:0.1\"]",
                "potentials.olig_intra_all=True",
                "potentials.olig_inter_all=True",
                "potentials.guide_scale=2",
                "potentials.guide_decay=quadratic",
            ]
        opts = sym_opts + opts
        contig_list = sum([contig_list] * copies, [])

    opts.append(f"'contigmap.contigs=[{' '.join(contig_list)}]'")

    if not quiet:
        print(f"mode: {mode}")
        print(f"output: {full_path}")
        print(f"contigs: {contig_list}")

    # Build command
    # RFdiffusion's run_inference.py is typically at scripts/run_inference.py
    run_script = Path(rfdiffusion_path) / "scripts" / "run_inference.py"
    if not run_script.exists():
        # Fallback to root level
        run_script = Path(rfdiffusion_path) / "run_inference.py"

    # Determine Python executable
    if rfdiffusion_env:
        env_python = Path(rfdiffusion_env) / "bin" / "python"
        if not env_python.exists():
            env_python = Path(rfdiffusion_env) / "bin" / "python3"
        python_cmd = str(env_python)
    else:
        python_cmd = "python"

    opts_str = " ".join(opts)
    cmd = f"{python_cmd} {run_script} {opts_str}"
    if not quiet:
        print(cmd)

    # Run RFdiffusion as subprocess
    env = os.environ.copy()
    env["DGLBACKEND"] = "pytorch"

    try:
        result = subprocess.run(
            cmd,
            shell=True,
            env=env,
            cwd=rfdiffusion_path,
            stdout=subprocess.DEVNULL if quiet else None,
            stderr=subprocess.DEVNULL if quiet else None,
            timeout=3600 * 4,  # 4 hour timeout
        )
        if result.returncode != 0:
            raise RuntimeError(f"RFdiffusion failed with return code {result.returncode}")
    except subprocess.TimeoutExpired:
        raise RuntimeError("RFdiffusion timed out after 4 hours")

    # Fix output PDBs
    for n in range(num_designs):
        pdbs = [
            f"{full_path}/traj/{path}_{n}_pX0_traj.pdb",
            f"{full_path}/traj/{path}_{n}_Xt-1_traj.pdb",
            f"{full_path}_{n}.pdb",
        ]
        for pdb_path in pdbs:
            if os.path.exists(pdb_path):
                with open(pdb_path) as f:
                    pdb_str = f.read()
                with open(pdb_path, "w") as f:
                    f.write(fix_pdb(pdb_str, contig_list))

    return contig_list, copies


def run_mpnn_on_loops(
    pdb_path: str,
    contigs: list[str],
    output_dir: Path,
    path: str,
    copies: int = 1,
    num_seqs: int = 2,
    num_recycles: int = 2,
    rm_aa: str = "C",
    mpnn_sampling_temp: float = 0.1,
    num_designs: int = 1,
    initial_guess: bool = False,
    use_multimer: bool = False,
    colabdesign_path: str = "/mnt/q/ColabDesign",
    rfdiffusion_env: str = "",  # Conda env for the designability script
) -> dict:
    """Run ProteinMPNN on the RFdiffusion loops.

    Returns:
        Dictionary with design results.
    """
    contigs_str = ":".join(contigs)
    opts = [
        f"--pdb={pdb_path}",
        f"--loc={output_dir}/{path}",
        f"--contig={contigs_str}",
        f"--copies={copies}",
        f"--num_seqs={num_seqs}",
        f"--num_recycles={num_recycles}",
        f"--rm_aa={rm_aa}",
        f"--mpnn_sampling_temp={mpnn_sampling_temp}",
        f"--num_designs={num_designs}",
    ]
    if initial_guess:
        opts.append("--initial_guess")
    if use_multimer:
        opts.append("--use_multimer")

    opts_str = " ".join(opts)
    design_script = Path(colabdesign_path) / "colabdesign" / "rf" / "designability_test.py"

    # Determine Python executable
    if rfdiffusion_env:
        env_python = Path(rfdiffusion_env) / "bin" / "python"
        if not env_python.exists():
            env_python = Path(rfdiffusion_env) / "bin" / "python3"
        python_cmd = str(env_python)
    else:
        python_cmd = "python"

    env = os.environ.copy()
    env["DGLBACKEND"] = "pytorch"

    # Run from the directory containing AF params (params_model_*.npz files)
    # ColabDesign looks for params/ subdirectory relative to CWD
    af_params_dir = Path("/mnt/q/MIS_design")

    result = subprocess.run(
        f"{python_cmd} {design_script} {opts_str}",
        shell=True,
        env=env,
        capture_output=True,
        text=True,
        timeout=3600 * 2,
        cwd=str(af_params_dir),
    )

    return {
        "stdout": result.stdout,
        "stderr": result.stderr,
        "returncode": result.returncode,
    }
