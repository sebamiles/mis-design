"""Close MIS with RFdiffusion — runs loop generation for different offsets.

Ported from notebook cell-6: #CLOSE MIS with condition of num_section.
"""

from __future__ import annotations

import os
import random
import string
import shutil
from pathlib import Path
from typing import Optional


from mis_design.core.rfdiffusion import run_diffusion, run_mpnn_on_loops
from mis_design.utils.geometry import build_contigs, build_contigs_2section


def run_close_mis_sequential(
    pdb_file: Path,
    chain_id: str,
    optimized_sequences: list[list[int]],
    final_sequences: list[str],
    num_sections: int,
    rfdiffusion_path: str,
    rfdiffusion_env: str = "",
    colabdesign_path: str = "/mnt/q/ColabDesign",
    output_dir: Path = Path("outputs"),
    iterations: int = 25,
    num_designs: int = 4,
    visual: str = "image",
    offset_range: int = 12,
    mpnn_num_seqs: int = 2,
    mpnn_num_recycles: int = 2,
    mpnn_rm_aa: str = "C",
    mpnn_sampling_temp: float = 0.1,
    mpnn_initial_guess: bool = False,
    mpnn_use_multimer: bool = False,
    progress_callback=None,
    quiet: bool = False,
) -> tuple[list[dict], list[dict]]:
    """Close MIS loops sequentially, one gap at a time, closest first.

    Each gap is independently optimized (different offset lengths).
    After the best length is found for a gap, its output PDB is used
    as input for the next gap — the designed loop becomes 3D context.

    Returns:
        (all_results, loop_regions)
        all_results: list of result dicts (one per gap), each containing
            the best offset's details.
        loop_regions: list of {start, end, length, offset} for each
            designed loop, used by the viewer to color loops differently.
    """
    from scipy.spatial import distance as sp_dist
    import pandas as pd

    sequences = [(seq[0], seq[-1]) for seq in optimized_sequences]
    structure = _load_structure(pdb_file)
    chain = structure[0][chain_id]

    # Build atoms dict for distance calculations
    atoms_dict = {
        r.get_id()[1]: r["CA"]
        for r in chain.get_residues()
        if "CA" in r and r.get_id()[0] == " "
    }

    # Calculate gaps and sort by distance (closest first)
    gaps = []
    for i in range(len(sequences) - 1):
        end = sequences[i][1]
        start_next = sequences[i + 1][0]
        if end in atoms_dict and start_next in atoms_dict:
            d = float(sp_dist.euclidean(atoms_dict[end].coord, atoms_dict[start_next].coord))
        else:
            d = 999.0
        gaps.append({"idx": i, "dist": d, "end": end, "start_next": start_next})

    gaps.sort(key=lambda g: g["dist"])

    all_results = []
    loop_regions = []
    best_gap_lengths = {}  # gap_idx -> best_length
    current_pdb_path = str(pdb_file)  # updated after each gap with the best output PDB

    def _calc_gap_length(e, s):
        if e in atoms_dict and s in atoms_dict:
            d = float(sp_dist.euclidean(atoms_dict[e].coord, atoms_dict[s].coord))
            import math
            return max(1, math.ceil(d / 4))
        return 4

    from tqdm import tqdm
    total_offsets = len(gaps) * offset_range
    pbar = tqdm(total=total_offsets, desc="Closing loops", unit="off")

    for gap in gaps:
        gap_idx = gap["idx"]
        best_score = -1
        best_offset_result = None
        best_offset_val = 0
        best_contig_str = ""

        for offset in range(offset_range):
            pbar.set_description(f"Gap {gap_idx+1}/{len(gaps)} offset {offset}")
            if progress_callback:
                progress_callback("offset_start", f"Gap {gap_idx+1}/{len(gaps)} offset {offset}", {"gap": gap_idx, "offset": offset})

            # Build contig: all segments included, only this gap varies
            contig_parts = []
            for j in range(len(sequences)):
                if j > 0:
                    prev_gap_idx = j - 1
                    if prev_gap_idx == gap_idx:
                        # This gap is the one we're varying
                        base_len = _calc_gap_length(sequences[prev_gap_idx][1], sequences[j][0])
                        gap_len = max(1, base_len + offset)
                    elif prev_gap_idx in best_gap_lengths:
                        gap_len = best_gap_lengths[prev_gap_idx]
                    else:
                        base_len = _calc_gap_length(sequences[prev_gap_idx][1], sequences[j][0])
                        gap_len = base_len
                    contig_parts.append(str(gap_len))
                contig_parts.append(f"{chain_id}{sequences[j][0]}-{sequences[j][1]}")

            contig_str = "/".join(contig_parts)
            pbar.set_postfix_str(contig_str[:50])

            contigs_out = [contig_str]

            # Generate unique path for this offset
            path = f"{pdb_file.stem}-gap{gap_idx}-o{offset}"
            out_subdir = output_dir / path
            out_subdir.mkdir(parents=True, exist_ok=True)

            try:
                # Run RFdiffusion
                fixed_contigs, copies = run_diffusion(
                    contigs=contigs_out,
                    path=path,
                    pdb=current_pdb_path,
                    iterations=iterations,
                    num_designs=num_designs,
                    visual=visual,
                    rfdiffusion_path=rfdiffusion_path,
                    rfdiffusion_env=rfdiffusion_env,
                    output_dir=output_dir,
                    quiet=True,
                )

                # Run MPNN
                pdb_path = str(output_dir / f"{path}_0.pdb")
                if not os.path.exists(pdb_path):
                    pbar.update(1)
                    continue

                run_mpnn_on_loops(
                    pdb_path=pdb_path,
                    contigs=fixed_contigs,
                    output_dir=output_dir,
                    path=path,
                    copies=copies,
                    num_seqs=mpnn_num_seqs,
                    num_recycles=mpnn_num_recycles,
                    rm_aa=mpnn_rm_aa,
                    mpnn_sampling_temp=mpnn_sampling_temp,
                    num_designs=num_designs,
                    initial_guess=mpnn_initial_guess,
                    use_multimer=mpnn_use_multimer,
                    colabdesign_path=colabdesign_path,
                    rfdiffusion_env=rfdiffusion_env,
                )

                # Read MPNN results for this offset
                csv_file = out_subdir / "mpnn_results.csv"
                if csv_file.exists():
                    df = pd.read_csv(csv_file)
                    if "plddt" in df.columns:
                        max_plddt = df["plddt"].max()
                        if max_plddt > best_score:
                            best_score = max_plddt
                            best_row = df.loc[df["plddt"].idxmax()]
                            best_offset_result = {
                                "path": path,
                                "design": int(best_row["design"]),
                                "n": int(best_row["n"]),
                                "plddt": float(best_row["plddt"]),
                                "sequence": str(best_row.get("seq", "")),
                                "offset": offset,
                                "contig": contig_str,
                            }
                            best_offset_val = offset
                            best_contig_str = contig_str
                pbar.update(1)

            except Exception:
                pbar.update(1)
                continue

        if best_offset_result is None:
            base_len = _calc_gap_length(sequences[gap_idx][1], sequences[gap_idx + 1][0])
            best_gap_lengths[gap_idx] = base_len
            continue

        # Save best length for this gap
        actual_gap_len_str = best_contig_str.split("/")[gap_idx * 2 + 1]
        best_gap_lengths[gap_idx] = int(actual_gap_len_str.split("-")[0])

        # Use the best output PDB as input for the next gap (preserves numbering in the contig range)
        best_design = best_offset_result["design"]
        best_out = output_dir / f"{best_offset_result['path']}_{best_design}.pdb"
        if best_out.exists():
            current_pdb_path = str(best_out)

        # Track loop region
        loop_regions.append({
            "start": gap["end"] + 1,
            "end": gap["start_next"] - 1,
            "length": best_gap_lengths[gap_idx],
            "offset": best_offset_val,
            "pdb_path": current_pdb_path,
        })

        all_results.append(best_offset_result)

    pbar.close()

    return all_results, loop_regions


def run_close_mis(
    pdb_file: Path,
    chain_id: str,
    optimized_sequences: list[list[int]],
    final_sequences: list[str],
    num_sections: int,
    rfdiffusion_path: str,
    rfdiffusion_env: str = "",
    colabdesign_path: str = "/mnt/q/ColabDesign",
    output_dir: Path = Path("outputs"),
    iterations: int = 25,
    num_designs: int = 4,
    visual: str = "image",
    offset_range: int = 12,
    # MPNN settings
    mpnn_num_seqs: int = 2,
    mpnn_num_recycles: int = 2,
    mpnn_rm_aa: str = "C",
    mpnn_sampling_temp: float = 0.1,
    mpnn_initial_guess: bool = False,
    mpnn_use_multimer: bool = False,
    progress_callback=None,
    quiet: bool = False,
) -> list[dict]:
    """Run RFdiffusion for multiple offsets to close the MIS loops.

    For each offset, contigs are built to connect MIS segments, then
    RFdiffusion generates backbone structures and ProteinMPNN redesigns
    the loop sequences.

    Args:
        pdb_file: Path to input PDB structure.
        chain_id: Chain identifier for the primary chain.
        optimized_sequences: List of [start, end] residue ranges for each MIS segment.
        final_sequences: List of "start-end" strings for display.
        num_sections: Number of MIS segments.
        rfdiffusion_path: Path to RFdiffusion repository root.
        rfdiffusion_env: Path to conda environment with RFdiffusion deps (empty=auto-detect).
        colabdesign_path: Path to ColabDesign repository root.
        output_dir: Directory for output files.
        iterations: RFdiffusion denoising iterations per design.
        num_designs: Number of designs per offset.
        visual: Visualization mode ('none', 'image', 'interactive').
        offset_range: Number of offset variations to try.
        mpnn_num_seqs: Number of MPNN sequences per design.
        mpnn_num_recycles: Number of MPNN recycles.
        mpnn_rm_aa: Amino acids to remove from MPNN design.
        mpnn_sampling_temp: MPNN sampling temperature.
        mpnn_initial_guess: Use initial guess for MPNN.
        mpnn_use_multimer: Use multimer mode for MPNN.
        progress_callback: Optional callback(stage, message, data) for live updates.
        quiet: When True, suppress per-offset console output.

    Returns:
        List of design result dictionaries, one per offset.
    """
    original_name = pdb_file.stem
    sequences = [(seq[0], seq[-1]) for seq in optimized_sequences]
    results = []

    structure = _load_structure(pdb_file)

    def callback(stage: str, message: str, data: Optional[dict] = None):
        if progress_callback:
            progress_callback(stage, message, data)

    if num_sections == 1:
        # Single section: just save the MIS
        callback("info", "Single section — saving MIS directly")
        dest = output_dir / f"only_MIS_{original_name}.pdb"
        shutil.copy(pdb_file, dest)
        results.append({"pdb_path": str(dest), "offset": 0, "contigs": []})
        return results

    if num_sections == 2:
        offsets = range(offset_range)
    else:
        offsets = range(offset_range)

    for offset in offsets:
        callback(
            "offset_start",
            f"Offset {offset}/{offset_range - 1}",
            {"offset": offset},
        )

        # Build contigs
        if num_sections == 2:
            contig_str = build_contigs_2section(
                sequences, chain_id, final_sequences, structure, offset
            )
        else:
            contig_str = build_contigs(
                sequences, chain_id, structure, offset
            )

        contigs = [contig_str]
        if not quiet:
            print(f"Offset {offset}: {contig_str}")

        # Generate unique path
        path = f"{original_name}-{offset + 1}"
        while os.path.exists(output_dir / path / f"{path}_0.pdb"):
            path = f"{original_name}-{offset + 1}_" + "".join(
                random.choices(string.ascii_lowercase + string.digits, k=5)
            )

        callback("diffusion_start", f"Running RFdiffusion for offset {offset}")

        try:
            # Run RFdiffusion
            contigs_out, copies = run_diffusion(
                contigs=contigs,
                path=path,
                pdb=str(pdb_file),
                iterations=iterations,
                num_designs=num_designs,
                visual=visual,
                rfdiffusion_path=rfdiffusion_path,
                rfdiffusion_env=rfdiffusion_env,
                output_dir=output_dir,
                quiet=quiet,
                progress_callback=lambda step, total, pdb_str: callback(
                    "diffusion_progress",
                    f"Step {step}/{total}",
                    {"step": step, "total": total, "pdb": pdb_str},
                ),
            )

            callback("mpnn_start", f"Running MPNN for offset {offset}")

            # Run MPNN on the loops
            pdb_path = str(output_dir / f"{path}_0.pdb")
            if not os.path.exists(pdb_path):
                callback("error", f"RFdiffusion output not found: {pdb_path}")
                continue

            mpnn_result = run_mpnn_on_loops(
                pdb_path=pdb_path,
                contigs=contigs_out,
                output_dir=output_dir,
                path=path,
                copies=copies,
                num_seqs=mpnn_num_seqs,
                num_recycles=mpnn_num_recycles,
                rm_aa=mpnn_rm_aa,
                mpnn_sampling_temp=mpnn_sampling_temp,
                num_designs=num_designs,
                initial_guess=mpnn_initial_guess,
                use_multimer=mpnn_use_multimer,
                colabdesign_path=colabdesign_path,
                rfdiffusion_env=rfdiffusion_env,
            )

            callback(
                "offset_complete",
                f"Offset {offset} complete: {path}",
                {
                    "path": path,
                    "contigs": contigs_out,
                    "copies": copies,
                    "mpnn": mpnn_result,
                    "pdb_path": pdb_path,
                    "offset": offset,
                },
            )

            results.append(
                {
                    "path": path,
                    "contigs": contigs_out,
                    "copies": copies,
                    "mpnn": mpnn_result,
                    "pdb_path": pdb_path,
                    "offset": offset,
                }
            )

        except Exception as e:
            callback("error", f"Error in offset {offset}: {e}")
            print(f"Error in offset {offset}: {e}")
            continue

    return results


def _load_structure(pdb_file: Path):
    """Load a Biopython Structure from PDB file."""
    from Bio.PDB import PDBParser

    parser = PDBParser(QUIET=True)
    return parser.get_structure(pdb_file.stem, str(pdb_file))


def get_best_design(
    results: list[dict],
    output_dir: Path,
) -> Optional[dict]:
    """Find the best design based on pLDDT score from MPNN results.

    Returns:
        Dictionary with best design info, or None if no results.
    """
    import pandas as pd

    best = None
    best_plddt = -1

    for result in results:
        path = result["path"]
        mpnn_dir = output_dir / path
        csv_file = mpnn_dir / "mpnn_results.csv"

        if csv_file.exists():
            try:
                df = pd.read_csv(csv_file)
                if "plddt" in df.columns:
                    max_plddt = df["plddt"].max()
                    if max_plddt > best_plddt:
                        best_plddt = max_plddt
                        best_row = df.loc[df["plddt"].idxmax()]
                        best = {
                            "path": path,
                            "design": int(best_row["design"]),
                            "n": int(best_row["n"]),
                            "plddt": float(best_row["plddt"]),
                            "sequence": str(best_row.get("seq", "")),
                            "pdb_path": str(mpnn_dir / f"all_pdb/design{int(best_row['design'])}_n{int(best_row['n'])}.pdb"),
                        }
            except Exception:
                continue

    return best
