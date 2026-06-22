"""PDB download, mmCIF fallback, chain extraction."""

from __future__ import annotations

from pathlib import Path

import requests
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select


class SelectChains(Select):
    """Biopython Select subclass to filter specific chains."""

    def __init__(self, chains: list[str]):
        super().__init__()
        self.chains = set(chains)

    def accept_chain(self, chain) -> bool:
        return chain.get_id() in self.chains


def download_pdb(pdb_id: str, output_dir: Path) -> tuple[Path, str]:
    """Download a PDB file from RCSB. Falls back to mmCIF if PDB unavailable.

    Returns:
        (pdb_file_path, format_used) where format_used is 'pdb' or 'cif'
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    pdb_file = output_dir / f"{pdb_id}.pdb"
    cif_file = output_dir / f"{pdb_id}.cif"

    # Try PDB first
    pdb_url = f"https://files.rcsb.org/view/{pdb_id}.pdb"
    resp = requests.get(pdb_url, timeout=30)
    if resp.status_code == 200 and len(resp.content) > 100:
        pdb_file.write_bytes(resp.content)
        return pdb_file, "pdb"

    # Fallback to mmCIF
    cif_url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    resp = requests.get(cif_url, timeout=30)
    if resp.status_code == 200 and len(resp.content) > 100:
        cif_file.write_bytes(resp.content)
        # Convert mmCIF to PDB
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure(pdb_id, str(cif_file))
        pdb_io = PDBIO()
        pdb_io.set_structure(structure)
        pdb_io.save(str(pdb_file))
        return pdb_file, "cif"

    raise RuntimeError(f"Failed to download PDB or mmCIF for {pdb_id}")


def extract_chains(
    pdb_file: Path,
    chain_ids: list[str],
    output_dir: Path,
    pdb_id: str,
) -> Path:
    """Extract specific chains from a PDB file.

    Returns:
        Path to the filtered PDB file.
    """
    with open(pdb_file, "r") as f:
        pdb_lines = f.readlines()

    filtered_lines = [
        line for line in pdb_lines
        if line.startswith("ATOM") and line[21] in chain_ids
    ]

    filtered_path = output_dir / f"{pdb_id}_filtered.pdb"
    with open(filtered_path, "w") as f:
        f.writelines(filtered_lines)

    return filtered_path


def detect_chains(pdb_file: Path) -> list[str]:
    """Detect all chain IDs present in a PDB file."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("temp", str(pdb_file))
    model = structure[0]
    return [chain.get_id() for chain in model.get_chains()]


def get_chain_residues(pdb_file: Path, chain_id: str) -> list[tuple[int, str]]:
    """Get list of (residue_number, residue_name) for a given chain."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("temp", str(pdb_file))
    model = structure[0]
    chain = model[chain_id]
    return [
        (residue.get_id()[1], residue.get_resname())
        for residue in chain.get_residues()
        if residue.get_id()[0] == " "  # standard residues only
    ]


def get_structure(pdb_file: Path, pdb_id: str = "protein"):
    """Load a Biopython Structure object from a PDB file."""
    parser = PDBParser(QUIET=True)
    return parser.get_structure(pdb_id, str(pdb_file))


def get_pdb_content(pdb_file: Path) -> str:
    """Read PDB file content as string (for visualization)."""
    return pdb_file.read_text()
