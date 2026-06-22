"""Shared test fixtures for MIS Design tests."""

from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pytest
import yaml

from mis_design.core.config import MISSettings, PipelineConfig, RFdiffusionSettings


@pytest.fixture
def sample_config_dict() -> dict:
    """Return a sample configuration dictionary for testing."""
    return {
        "mis": {
            "distance_from_interacting_chain": 12,
            "gap_amino_acids": 15,
            "aminoacids_to_merge": 3,
            "min_sequence_length": 6,
        },
        "rfdiffusion": {
            "iterations": 50,
            "num_designs": 8,
            "offset_range": 20,
        },
    }


@pytest.fixture
def yaml_config_file(tmp_path: Path, sample_config_dict: dict) -> Path:
    """Create and return a temporary YAML config file."""
    cfg_path = tmp_path / "config.yaml"
    with open(cfg_path, "w") as f:
        yaml.dump(sample_config_dict, f)
    return cfg_path


@pytest.fixture
def json_config_file(tmp_path: Path, sample_config_dict: dict) -> Path:
    """Create and return a temporary JSON config file."""
    cfg_path = tmp_path / "config.json"
    with open(cfg_path, "w") as f:
        json.dump(sample_config_dict, f)
    return cfg_path


@pytest.fixture
def mis_settings() -> MISSettings:
    """Return default MIS settings."""
    return MISSettings()


@pytest.fixture
def rf_settings() -> RFdiffusionSettings:
    """Return default RFdiffusion settings."""
    return RFdiffusionSettings()
