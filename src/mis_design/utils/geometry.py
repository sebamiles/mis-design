"""Geometry utilities: distance calculations, contig building."""

from __future__ import annotations

import math
import re

import numpy as np
from scipy.spatial import distance as scipy_distance


def calculate_ca_distance(residue1, residue2) -> float:
    """Calculate Euclidean distance between CA atoms of two residues."""
    ca1 = residue1["CA"]
    ca2 = residue2["CA"]
    return float(np.sqrt(np.sum((ca1.coord - ca2.coord) ** 2)))


def euclidean_distance(coord1: np.ndarray, coord2: np.ndarray) -> float:
    """Calculate Euclidean distance between two coordinate arrays."""
    return float(scipy_distance.euclidean(coord1, coord2))


def build_contigs(
    sequences: list,
    chain_id: str,
    structure,
    offset: int = 0,
) -> str:
    """Build contig string for RFdiffusion from sequence ranges.

    Args:
        sequences: List of sequence specs. Each can be:
          - (start, end) tuple
          - [start, end] list  
          - [r1, r2, r3, ...] full residue list (will use min/max)
        chain_id: Chain identifier (e.g., "A").
        structure: Biopython Structure object.
        offset: Additional residues to add between segments.

    Returns:
        Contig string like "A69-79/4/A107-119/6/A158-180/3/A263-289"
    """
    # Normalize: convert full residue lists to (min, max) tuples
    normalized = []
    for seq in sequences:
        if len(seq) == 2:
            # Already (start, end) format
            normalized.append((int(seq[0]), int(seq[-1])))
        else:
            # Full residue list: use min and max
            normalized.append((min(seq), max(seq)))

    contigs = []
    for i in range(len(normalized) - 1):
        start_i, end_i = normalized[i]
        start_next, _ = normalized[i + 1]
        residue1 = structure[0][chain_id][end_i]
        residue2 = structure[0][chain_id][start_next]

        dist = calculate_ca_distance(residue1, residue2)
        residues = math.ceil(dist / 4)
        adjusted_residues = max(1, residues + offset)

        if len(normalized) == 2:
            contig = f"{chain_id}{start_i}-{end_i}/{adjusted_residues}/{chain_id}"
        else:
            contig = f"{chain_id}{start_i}-{end_i}/{adjusted_residues}"
        contigs.append(contig)

    # Add last sequence
    start_last, end_last = normalized[-1]
    contigs.append(f"{chain_id}{start_last}-{end_last}")
    return "/".join(contigs)


def build_contigs_2section(
    sequences: list,
    chain_id: str,
    final_sequences: list[str],
    structure,
    offset: int = 0,
) -> str:
    """Build contig string for 2-section case."""
    # Normalize sequences
    s0 = (min(sequences[0]), max(sequences[0])) if len(sequences[0]) != 2 else (sequences[0][0], sequences[0][-1])
    s1 = (min(sequences[1]), max(sequences[1])) if len(sequences[1]) != 2 else (sequences[1][0], sequences[1][-1])

    residue1 = structure[0][chain_id][s0[1]]
    residue2 = structure[0][chain_id][s1[0]]

    dist = calculate_ca_distance(residue1, residue2)
    residues = math.ceil(dist / 4)
    adjusted_residues = max(1, residues + offset)

    contig = f"{chain_id}{final_sequences[0]}/{adjusted_residues}/{chain_id}{final_sequences[1]}"
    return contig


def parse_contig_string(contig_str: str) -> list[str]:
    """Parse a contig string like '7-43, 57-81' into list of ranges."""
    parts = re.split(r"[,\s]+", contig_str.strip())
    return [p for p in parts if p and "-" in p]


def fix_contigs_gaps(contigs: list[str]) -> list[str]:
    """Fix gaps in contigs (from notebook cell-5).

    1. Inserts gap fillers between adjacent fixed regions.
    2. Converts single-number gaps (like '4') to '4-4' format for ColabDesign.
    """
    fixed_contigs_gaps = []
    for contig in contigs:
        parts = contig.split("/")
        new_parts = []
        for i in range(len(parts) - 1):
            new_parts.append(parts[i])
            if re.match(r"^[A-Z]\d+-\d+$", parts[i]) and re.match(
                r"^[A-Z]\d+-\d+$", parts[i + 1]
            ):
                end_first = int(parts[i].split("-")[1])
                start_second = int(parts[i + 1].split("-")[0][1:])
                fix_gaps_contigs = f"{start_second - end_first}-{start_second - end_first}"
                new_parts.append(fix_gaps_contigs)
        new_parts.append(parts[-1])

        # Convert single-number gaps to 'X-X' format for ColabDesign
        final_parts = []
        for part in new_parts:
            if re.match(r"^\d+$", part):
                final_parts.append(f"{part}-{part}")
            else:
                final_parts.append(part)

        fixed_contigs_gaps.append("/".join(final_parts))
    return fixed_contigs_gaps
