"""Configuration dataclasses for MIS Design pipeline."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


@dataclass
class PDBSettings:
    """Settings for PDB download/upload and chain selection."""

    project_name: str = ""
    pdb_id: str = ""
    pdb_file_path: Optional[Path] = None       # Active PDB (filtered or original)
    full_pdb_path: Optional[Path] = None       # Original full PDB (all chains, for MIS detection)
    chain_id: str = "A"
    selected_chains: list[str] = field(default_factory=list)
    extract_chains: bool = True


@dataclass
class MISSettings:
    """Settings for Minimal Interface Sequence identification.

    Active fields (wired into CLI pipeline):
        distance_from_interacting_chain, gap_amino_acids, aminoacids_to_merge,
        min_sequence_length, use_custom_contigs, custom_contigs, minimize_distance.

    Not yet wired (accepted in YAML/JSON but not in interactive menus):
        usecase, distance_between_selections, extend_threshold, trim_threshold,
        gly_only, variable_temp, num_seqs, num_seq_per_target, sampling_temp,
        high_drb, high_dp, high_dq, mouse.
    """

    usecase: str = "Vaccine antigen"  # Vaccine antigen | Diagnostic test | ELISA/ Flow cytometry
    distance_from_interacting_chain: int = 18
    gap_amino_acids: int = 22
    distance_between_selections: int = 7
    aminoacids_to_merge: int = 5   # how many residues the optimizer can move per junction per iteration
    min_sequence_length: int = 8
    extend_threshold: int = 22   # base + 4
    trim_threshold: int = 20    # base + 2
    gly_only: bool = False
    variable_temp: bool = True
    num_seqs: int = 16
    num_seq_per_target: int = 16
    sampling_temp: str = "0.2"
    use_custom_contigs: bool = False
    custom_contigs: str = ""
    minimize_distance: bool = True  # False = keep sequential order
    # MHC-II allele sets
    high_drb: bool = False
    high_dp: bool = False
    high_dq: bool = False
    mouse: bool = True


@dataclass
class RFdiffusionSettings:
    """Settings for RFdiffusion loop generation."""

    iterations: int = 25
    num_designs: int = 4
    visual: str = "interactive"  # none | image | interactive
    partial_T: str = "auto"
    offset_range: int = 12  # number of offset iterations
    # MPNN settings (used within RFdiffusion pipeline)
    mpnn_num_seqs: int = 2
    mpnn_initial_guess: bool = False
    mpnn_num_recycles: int = 2
    mpnn_use_multimer: bool = False
    mpnn_rm_aa: str = "C"
    mpnn_sampling_temp: float = 0.1
    # Paths
    rfdiffusion_path: str = "/mnt/q/RFdiffusion"  # RFdiffusion repo path
    rfdiffusion_env: str = ""  # Conda env path (e.g., /home/user/.local/share/mamba/envs/rfdiffusion)
    colabdesign_path: str = "/mnt/q/ColabDesign"  # ColabDesign repo path


@dataclass
class OutputSettings:
    """Settings for output and saving."""

    output_dir: Path = Path("outputs")
    output_filename: str = ""  # defaults to {pdb_id}_MIS.pdb


@dataclass
class BrowserSettings:
    """Settings for 3D viewer browser launching."""

    browser: str = ""  # Empty = auto-detect. Options: chrome, edge, firefox, brave, wslview, xdg-open, or full path


@dataclass
class PipelineConfig:
    """Top-level configuration holding all stage settings."""

    pdb: PDBSettings = field(default_factory=PDBSettings)
    mis: MISSettings = field(default_factory=MISSettings)
    rfdiffusion: RFdiffusionSettings = field(default_factory=RFdiffusionSettings)
    output: OutputSettings = field(default_factory=OutputSettings)
    browser: BrowserSettings = field(default_factory=BrowserSettings)

    # Working directory for the project
    work_dir: Path = Path(".")
    batch_mode: bool = False
    verbose: bool = False
    no_browser: bool = False
    config_path: Optional[Path] = None  # Path to JSON/YAML config file
    reuse_downloaded: bool = False  # Allow reuse of previously downloaded PDBs

    # Shared state populated during pipeline execution
    mis_resseqs: list[str] = field(default_factory=list)
    mis_num_sections: int = 0
    mis_optimized_sequences: list = field(default_factory=list)
    mis_final_sequences: list[str] = field(default_factory=list)

    # Results from RFdiffusion runs
    design_results: list[dict] = field(default_factory=list)
    best_design_pdb: Optional[Path] = None
    best_design_info: Optional[dict] = field(default=None)
