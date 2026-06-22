"""Tests for MIS identification logic."""

from __future__ import annotations

import tempfile
from pathlib import Path

import pytest

from mis_design.core.mis_finder import (
    find_interface_residues,
    optimize_sequences,
    get_inter_segment_distances,
    run_mis_pipeline,
)


# Minimal two-chain PDB for testing (poly-alanine, chains A and B)
MINIMAL_PDB = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       0.000   0.000   0.000  1.00  0.00           O
ATOM      5  N   ALA A   2       1.000   0.000   0.000  1.00  0.00           N
ATOM      6  CA  ALA A   2       1.000   0.000   0.000  1.00  0.00           C
ATOM      7  C   ALA A   2       1.000   0.000   0.000  1.00  0.00           C
ATOM      8  O   ALA A   2       1.000   0.000   0.000  1.00  0.00           O
ATOM      9  N   ALA A   3       2.000   0.000   0.000  1.00  0.00           N
ATOM     10  CA  ALA A   3       2.000   0.000   0.000  1.00  0.00           C
ATOM     11  C   ALA A   3       2.000   0.000   0.000  1.00  0.00           C
ATOM     12  O   ALA A   3       2.000   0.000   0.000  1.00  0.00           O
ATOM     13  N   ALA B   1       5.000   0.000   0.000  1.00  0.00           N
ATOM     14  CA  ALA B   1       5.000   0.000   0.000  1.00  0.00           C
ATOM     15  C   ALA B   1       5.000   0.000   0.000  1.00  0.00           C
ATOM     16  O   ALA B   1       5.000   0.000   0.000  1.00  0.00           O
ATOM     17  N   ALA B   2       5.000   1.000   0.000  1.00  0.00           N
ATOM     18  CA  ALA B   2       5.000   1.000   0.000  1.00  0.00           C
ATOM     19  C   ALA B   2       5.000   1.000   0.000  1.00  0.00           C
ATOM     20  O   ALA B   2       5.000   1.000   0.000  1.00  0.00           O
ATOM     21  N   ALA B   3       5.000   2.000   0.000  1.00  0.00           N
ATOM     22  CA  ALA B   3       5.000   2.000   0.000  1.00  0.00           C
ATOM     23  C   ALA B   3       5.000   2.000   0.000  1.00  0.00           C
ATOM     24  O   ALA B   3       5.000   2.000   0.000  1.00  0.00           O
TER
END
"""


@pytest.fixture
def two_chain_pdb(tmp_path: Path) -> Path:
    """Create a minimal two-chain PDB for testing."""
    pdb_path = tmp_path / "test_2chain.pdb"
    pdb_path.write_text(MINIMAL_PDB)
    return pdb_path


class TestFindInterfaceResidues:
    """Test the core interface residue detection."""

    def test_finds_interface_when_chains_are_close(self, two_chain_pdb: Path):
        """Chain A and B are 5A apart — should detect interface with threshold >= 6."""
        result = find_interface_residues(
            str(two_chain_pdb),
            chain_id="A",
            distance_threshold=6.0,
            gap_amino_acids=7,
            min_sequence_length=1,
        )
        # A1 (0,0,0) to B1 (5,0,0) = 5A -- within 6A
        # A2 (1,0,0) to B2 (5,1,0) = sqrt(16+1) = 4.12A -- within 6A
        # A3 (2,0,0) to B3 (5,2,0) = sqrt(9+4) = 3.6A -- within 6A
        # So all 3 residues of chain A should be detected
        assert len(result) > 0
        all_residues = []
        for seq in result.values():
            all_residues.extend(seq)
        assert len(all_residues) == 3  # All 3 chain A residues are interface

    def test_no_interface_with_low_threshold(self, two_chain_pdb: Path):
        """With distance_threshold=1, no chain A residues should be interface (B is 5A away)."""
        result = find_interface_residues(
            str(two_chain_pdb),
            chain_id="A",
            distance_threshold=1.0,
            gap_amino_acids=7,
            min_sequence_length=1,
        )
        assert len(result) == 0


class TestOptimizeSequences:
    """Test sequence optimization logic."""

    def test_optimize_returns_list(self):
        """Optimize with minimal input should not crash."""
        atoms_dict = {
            1: type("Atom", (), {"coord": [0.0, 0.0, 0.0]})(),
            2: type("Atom", (), {"coord": [5.0, 0.0, 0.0]})(),
        }
        best_order = [[1], [2]]
        result = optimize_sequences(best_order, atoms_dict, max_iterations=2, max_merge_residues=2)
        assert isinstance(result, list)
        assert len(result) > 0


class TestGetInterSegmentDistances:
    """Test distance calculation between segments."""

    def test_calculates_distances(self):
        atoms_dict = {
            1: type("Atom", (), {"coord": [0.0, 0.0, 0.0]})(),
            3: type("Atom", (), {"coord": [3.0, 0.0, 0.0]})(),
            10: type("Atom", (), {"coord": [10.0, 0.0, 0.0]})(),
        }
        optimized = [[1, 2, 3], [10, 11, 12]]
        distances = get_inter_segment_distances(optimized, atoms_dict)
        assert len(distances) == 1
        # Distance between residue 3 and 10: |10.0 - 3.0| = 7.0
        assert distances[0]["distance"] == 7.0

    def test_empty_for_single_segment(self):
        atoms_dict = {
            1: type("Atom", (), {"coord": [0.0, 0.0, 0.0]})(),
        }
        distances = get_inter_segment_distances([[1]], atoms_dict)
        assert len(distances) == 0


class TestRunMisPipeline:
    """Test the full MIS pipeline."""

    def test_custom_contigs(self):
        """Custom contigs should be returned as-is."""
        result = run_mis_pipeline(
            pdb_file="/nonexistent/test.pdb",
            chain_id="A",
            use_custom_contigs=True,
            custom_contigs="1-10, 20-30, 40-50",
        )
        assert result["is_custom"] is True
        assert result["num_sections"] == 3
        assert result["final_sequences"] == ["1-10", "20-30", "40-50"]

    def test_custom_contigs_single(self):
        result = run_mis_pipeline(
            pdb_file="/nonexistent/test.pdb",
            chain_id="A",
            use_custom_contigs=True,
            custom_contigs="100-200",
        )
        assert result["num_sections"] == 1
        assert result["final_sequences"] == ["100-200"]

    def test_raises_with_single_chain_pdb(self, tmp_path: Path):
        """A single-chain PDB should raise ValueError from find_interface_residues."""
        single_chain = tmp_path / "single.pdb"
        single_chain.write_text("""\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C
TER
END
""")
        with pytest.raises(ValueError, match="No other chains"):
            run_mis_pipeline(
                pdb_file=str(single_chain),
                chain_id="A",
                use_custom_contigs=False,
            )
