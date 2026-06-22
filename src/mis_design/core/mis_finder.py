"""Minimal Interface Sequence (MIS) identification and optimization.

Ported from notebook cell-4: Select the Minimal Interface Sequences (MIS).
"""

from __future__ import annotations

import warnings
from itertools import permutations

from Bio import BiopythonWarning
from Bio.PDB import NeighborSearch, PDBParser
from scipy.spatial import distance as scipy_distance


# Suppress Biopython warnings
warnings.simplefilter("ignore", BiopythonWarning)


def find_interface_residues(
    pdb_file: str,
    chain_id: str,
    distance_threshold: float = 15.0,
    gap_amino_acids: int = 7,
    min_sequence_length: int = 4,
) -> dict[int, list[int]]:
    """Find residues in chain_id that are within distance_threshold of other chains.

    Returns:
        Dictionary mapping min residue number -> list of residue numbers in the sequence.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)
    model = structure[0]
    chains = list(model.get_chains())
    chain_one = model[chain_id]

    # Collect CA atoms
    atoms_chain_one = [
        residue["CA"] for residue in chain_one.get_residues() if "CA" in residue
    ]
    atoms_other_chains = [
        residue["CA"]
        for chain in chains
        if chain.get_id() != chain_id
        for residue in chain.get_residues()
        if "CA" in residue
    ]

    if not atoms_other_chains:
        raise ValueError(
            f"No other chains found besides '{chain_id}'. "
            "MIS detection requires at least two chains to find interfaces. "
            "Either use the full multi-chain PDB or disable chain extraction."
        )

    neighbor_search = NeighborSearch(atoms_other_chains)

    # Find interface residues
    data = []
    for atom in atoms_chain_one:
        close_atoms = neighbor_search.search(atom.coord, distance_threshold)
        if close_atoms:
            residue = atom.get_parent()
            min_dist = min(atom - close_atom for close_atom in close_atoms)
            if min_dist <= distance_threshold:
                data.append((residue.get_id()[1], residue.get_resname()))

    # Group into sequences based on gap rule
    sequences = {}
    current_sequence = []
    last_residue_number = None
    for residue_number, _residue_name in data:
        if last_residue_number is None:
            current_sequence.append(residue_number)
        elif residue_number - last_residue_number <= gap_amino_acids:
            current_sequence.append(residue_number)
        else:
            if len(current_sequence) >= min_sequence_length:
                sequences[min(current_sequence)] = current_sequence
            current_sequence = [residue_number]
        last_residue_number = residue_number
    if len(current_sequence) >= min_sequence_length:
        sequences[min(current_sequence)] = current_sequence

    return sequences


def calc_distance(
    residue1: int,
    residue2: int,
    atoms_chain_one_dict: dict[int, any],
) -> float:
    """Calculate distance between two residue CA atoms."""
    return float(
        scipy_distance.euclidean(
            atoms_chain_one_dict[residue1].coord,
            atoms_chain_one_dict[residue2].coord,
        )
    )


def find_best_order(
    sequences: dict[int, list[int]],
    atoms_chain_one_dict: dict[int, any],
) -> tuple[list[list[int]], float]:
    """Find the ordering that minimizes a combined score of (total + max) distance.

    Using total + max instead of just total avoids orderings where one
    inter-segment gap is very large while others are small — RFdiffusion
    struggles with very long loops.

    Returns:
        (best_order, best_score) where best_score = total + max distance.
    """
    # Calculate distances between all pairs
    distances = {}
    for seq1 in sequences.values():
        for seq2 in sequences.values():
            if seq1 != seq2:
                last_residue_seq1 = atoms_chain_one_dict[seq1[-1]].coord
                first_residue_seq2 = atoms_chain_one_dict[seq2[0]].coord
                dist = float(scipy_distance.euclidean(last_residue_seq1, first_residue_seq2))
                distances[(tuple(seq1), tuple(seq2))] = dist

    # Find best permutation using score = sum + max (penalises one huge gap)
    best_score = float("inf")
    best_order = None
    best_total = 0.0
    best_max = 0.0
    for perm in permutations(sequences.values()):
        dists = [
            distances[(tuple(perm[i]), tuple(perm[i + 1]))]
            for i in range(len(perm) - 1)
        ]
        total = sum(dists)
        mx = max(dists) if dists else 0
        score = total + mx  # penalise a single large gap
        if score < best_score:
            best_score = score
            best_order = perm
            best_total = total
            best_max = mx

    return list(best_order), best_total, best_max


def optimize_sequences(
    best_order: list[list[int]],
    atoms_chain_one_dict: dict[int, any],
    max_iterations: int = 10,
    max_merge_residues: int = 5,
) -> list[list[int]]:
    """Iteratively optimize sequences by extending OR trimming residues.

    For each junction between segments the function evaluates four
    strategies and picks the one that reduces distance the most per
    residue added/removed:

      1. Extend end of seq1 (add residues to the right)
      2. Trim   end of seq1 (remove residues from the right)
      3. Extend start of seq2 (add residues to the left)
      4. Trim   start of seq2 (remove residues from the left)

    Returns:
        Optimized list of sequences.
    """

    def calc_dist(res1: int, res2: int) -> float:
        return float(
            scipy_distance.euclidean(
                atoms_chain_one_dict[res1].coord,
                atoms_chain_one_dict[res2].coord,
            )
        )

    optimized_sequences = []
    max_residue = max(atoms_chain_one_dict.keys())
    min_residue = min(atoms_chain_one_dict.keys())

    for iteration in range(max_iterations):
        old_optimized = optimized_sequences.copy()
        optimized_sequences = []
        current_order = [list(s) for s in best_order]  # mutable copy

        for i in range(len(current_order)):
            seq1 = list(current_order[i])
            if i < len(current_order) - 1:
                seq2 = list(current_order[i + 1])
            else:
                break

            candidates = []  # (sequence_to_emit, residues_changed, new_distance)

            # --- Strategy A: extend seq1 end to the right ---
            seq_a = seq1.copy()
            dist_a = calc_dist(seq_a[-1], seq2[0])
            added = 0
            while (
                seq_a[-1] < max_residue
                and (seq_a[-1] + 1) in atoms_chain_one_dict
                and added < max_merge_residues
            ):
                nd = calc_dist(seq_a[-1] + 1, seq2[0])
                if nd < dist_a:
                    dist_a = nd
                    seq_a[-1] = seq_a[-1] + 1
                    added += 1
                else:
                    break
            candidates.append((seq_a, added, dist_a))

            # --- Strategy B: trim seq1 end from the right ---
            seq_b = seq1.copy()
            if len(seq_b) > 1:
                dist_b = calc_dist(seq_b[-1], seq2[0])
                trimmed = 0
                while len(seq_b) > 1 and trimmed < max_merge_residues:
                    nd = calc_dist(seq_b[-2], seq2[0])
                    if nd < dist_b:
                        dist_b = nd
                        seq_b.pop()
                        trimmed += 1
                    else:
                        break
                candidates.append((seq_b, -trimmed, dist_b))

            # --- Strategy C: extend seq2 start to the left ---
            seq_c = seq2.copy()
            dist_c = calc_dist(seq1[-1], seq_c[0])
            added_c = 0
            while (
                seq_c[0] > min_residue
                and (seq_c[0] - 1) in atoms_chain_one_dict
                and added_c < max_merge_residues
            ):
                nd = calc_dist(seq1[-1], seq_c[0] - 1)
                if nd < dist_c:
                    dist_c = nd
                    seq_c[0] = seq_c[0] - 1
                    added_c += 1
                else:
                    break
            candidates.append(("modify_seq2", seq1, seq_c, added_c, dist_c))

            # --- Strategy D: trim seq2 start from the left ---
            seq_d = seq2.copy()
            if len(seq_d) > 1:
                dist_d = calc_dist(seq1[-1], seq_d[0])
                trimmed_d = 0
                while len(seq_d) > 1 and trimmed_d < max_merge_residues:
                    nd = calc_dist(seq1[-1], seq_d[1])
                    if nd < dist_d:
                        dist_d = nd
                        seq_d.pop(0)
                        trimmed_d += 1
                    else:
                        break
                candidates.append(("modify_seq2", seq1, seq_d, -trimmed_d, dist_d))

            # --- Pick best candidate ---
            sorted_candidates = sorted(candidates, key=lambda c: (c[2] if isinstance(c[2], (int, float)) else c[4], abs(c[1] if isinstance(c[1], int) else c[3])))
            best = sorted_candidates[0]

            if best[0] == "modify_seq2":
                _, seq1_out, new_seq2, _, _ = best
                optimized_sequences.append(seq1_out)
                current_order[i + 1] = new_seq2  # persist the change
            else:
                seq_out, _, _ = best
                optimized_sequences.append(seq_out)

        optimized_sequences.append(list(current_order[-1]))

        if old_optimized == optimized_sequences:
            break

    return optimized_sequences


def get_inter_segment_distances(
    optimized_sequences: list[list[int]],
    atoms_chain_one_dict: dict[int, any],
) -> list[dict]:
    """Calculate distances between consecutive segments."""

    def calc_dist(res1: int, res2: int) -> float:
        return float(
            scipy_distance.euclidean(
                atoms_chain_one_dict[res1].coord,
                atoms_chain_one_dict[res2].coord,
            )
        )

    distances = []
    for i in range(len(optimized_sequences) - 1):
        seq1_end = optimized_sequences[i][-1]
        seq2_start = optimized_sequences[i + 1][0]
        dist = calc_dist(seq1_end, seq2_start)
        distances.append(
            {
                "from": f"{optimized_sequences[i][0]}-{optimized_sequences[i][-1]}",
                "to": f"{optimized_sequences[i+1][0]}-{optimized_sequences[i+1][-1]}",
                "distance": dist,
            }
        )
    return distances


def run_mis_pipeline(
    pdb_file: str,
    chain_id: str,
    use_custom_contigs: bool = False,
    custom_contigs: str = "",
    distance_from_interacting_chain: float = 15.0,
    gap_amino_acids: int = 7,
    aminoacids_to_merge: int = 5,
    min_sequence_length: int = 4,
    minimize_distance: bool = True,
) -> dict:
    """Run the full MIS identification pipeline.

    Args:
        pdb_file: Path to PDB file.
        chain_id: Chain identifier for the primary chain.
        use_custom_contigs: If True, skip MIS detection and use custom ranges.
        custom_contigs: Comma-separated range strings (e.g. "69-79,107-119").
        distance_from_interacting_chain: Distance threshold in Angstroms.
        gap_amino_acids: Max gap between residues in a segment.
        aminoacids_to_merge: Max residues the optimizer can move per junction.
        min_sequence_length: Minimum length of a detected interface segment.
        minimize_distance: If True, reorder segments to minimize total
            inter-segment distance. If False, keep sequential order.

    Returns:
        Dictionary with:
            - sequences: dict of initial sequences {min_res: [residues]}
            - resseqs: list of ["start-end"] strings
            - num_sections: int
            - best_order: list of residue lists
            - total_distance: float
            - optimized_sequences: list of residue lists
            - final_sequences: list of ["start-end"] strings
            - inter_segment_distances: list of distance dicts
            - atoms_dict: CA atoms dict for visualization
            - is_custom: bool
    """
    if use_custom_contigs:
        # Parse custom contigs
        parts = [p.strip() for p in custom_contigs.replace(",", " ").split() if p.strip()]
        optimized_sequences = []
        for p in parts:
            if "-" in p:
                s, e = p.split("-")
                optimized_sequences.append((int(s), int(e)))
        return {
            "sequences": {},
            "resseqs": [f"{s[0]}-{s[1]}" for s in optimized_sequences],
            "num_sections": len(optimized_sequences),
            "best_order": optimized_sequences,
            "total_distance": 0.0,
            "sum_distance": 0.0,
            "max_distance": 0.0,
            "optimized_sequences": optimized_sequences,
            "final_sequences": [f"{s[0]}-{s[1]}" for s in optimized_sequences],
            "inter_segment_distances": [],
            "atoms_dict": {},
            "is_custom": True,
        }

    # Find interface residues (only this step uses the distance threshold)
    sequences = find_interface_residues(
        pdb_file, chain_id, distance_from_interacting_chain, gap_amino_acids, min_sequence_length
    )

    resseqs = [
        f"{min(residue_numbers)}-{max(residue_numbers)}"
        for residue_numbers in sequences.values()
    ]

    num_sections = len(sequences)

    # Build atoms dict
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)
    model = structure[0]
    chain = model[chain_id]
    atoms_dict = {
        residue.get_id()[1]: residue["CA"]
        for residue in chain.get_residues()
        if "CA" in residue
    }

    # Find best ordering (or keep sequential)
    if minimize_distance and num_sections > 1:
        best_order, total_dist, max_dist = find_best_order(sequences, atoms_dict)
    else:
        # Keep sequential order by residue number
        best_order = list(sequences.values())

    # Optimize sequences
    optimized_sequences = optimize_sequences(
        best_order, atoms_dict, max_merge_residues=aminoacids_to_merge
    )

    # Get inter-segment distances
    inter_distances = get_inter_segment_distances(optimized_sequences, atoms_dict)

    # Calculate post-optimisation score
    post_sum = sum(d["distance"] for d in inter_distances)
    post_max = max((d["distance"] for d in inter_distances), default=0.0)

    final_sequences = [f"{seq[0]}-{seq[-1]}" for seq in optimized_sequences]

    return {
        "sequences": sequences,
        "resseqs": resseqs,
        "num_sections": num_sections,
        "best_order": best_order,
        "total_distance": post_sum + post_max,
        "sum_distance": post_sum,
        "max_distance": post_max,
        "optimized_sequences": optimized_sequences,
        "final_sequences": final_sequences,
        "inter_segment_distances": inter_distances,
        "atoms_dict": atoms_dict,
        "is_custom": False,
    }


def calc_distance_proxy(res1: int, res2: int, atoms_dict: dict) -> float:
    """Calculate CA distance between two residue numbers."""
    from scipy.spatial import distance as sp_dist
    return float(sp_dist.euclidean(atoms_dict[res1].coord, atoms_dict[res2].coord))
