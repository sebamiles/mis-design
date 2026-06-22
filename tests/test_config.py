"""Tests for configuration dataclasses and config file loading."""

from __future__ import annotations

import json
from pathlib import Path

import yaml

from mis_design.core.config import (
    MISSettings,
    PipelineConfig,
    RFdiffusionSettings,
)


class TestMISSettings:
    """Verify MIS default values match the implementation plan."""

    def test_default_distance(self):
        assert MISSettings().distance_from_interacting_chain == 18

    def test_default_gap(self):
        assert MISSettings().gap_amino_acids == 22

    def test_default_merge(self):
        assert MISSettings().aminoacids_to_merge == 5

    def test_default_min_length(self):
        assert MISSettings().min_sequence_length == 8

    def test_default_extend_threshold(self):
        assert MISSettings().extend_threshold == 22

    def test_default_trim_threshold(self):
        assert MISSettings().trim_threshold == 20


class TestRFdiffusionSettings:
    """Verify RFdiffusion defaults match the updated plan."""

    def test_default_iterations(self):
        assert RFdiffusionSettings().iterations == 25

    def test_default_num_designs(self):
        assert RFdiffusionSettings().num_designs == 4

    def test_default_offset_range(self):
        assert RFdiffusionSettings().offset_range == 12


class TestPipelineConfig:
    """Verify PipelineConfig defaults."""

    def test_batch_mode_default(self):
        assert PipelineConfig().batch_mode is False

    def test_verbose_default(self):
        assert PipelineConfig().verbose is False

    def test_no_browser_default(self):
        assert PipelineConfig().no_browser is False

    def test_reuse_downloaded_default(self):
        assert PipelineConfig().reuse_downloaded is False

    def test_config_path_default(self):
        assert PipelineConfig().config_path is None


class TestYamlConfigLoading:
    """Verify YAML config overrides dataclass defaults."""

    def test_yaml_overrides_mis_settings(self, yaml_config_file: Path):
        config = PipelineConfig(work_dir=Path("."))
        with open(yaml_config_file) as f:
            cfg_data = yaml.safe_load(f)
        for section, data in cfg_data.items():
            subconf = getattr(config, section)
            for k, v in data.items():
                setattr(subconf, k, v)
        assert config.mis.distance_from_interacting_chain == 12
        assert config.mis.gap_amino_acids == 15
        assert config.mis.aminoacids_to_merge == 3
        assert config.mis.min_sequence_length == 6

    def test_yaml_overrides_rfdiffusion_settings(self, yaml_config_file: Path):
        config = PipelineConfig(work_dir=Path("."))
        with open(yaml_config_file) as f:
            cfg_data = yaml.safe_load(f)
        for section, data in cfg_data.items():
            subconf = getattr(config, section)
            for k, v in data.items():
                setattr(subconf, k, v)
        assert config.rfdiffusion.iterations == 50
        assert config.rfdiffusion.num_designs == 8
        assert config.rfdiffusion.offset_range == 20

    def test_yaml_partial_override(self, tmp_path: Path):
        """Only override distance, keep other defaults."""
        partial = {"mis": {"distance_from_interacting_chain": 25}}
        cfg_path = tmp_path / "partial.yaml"
        with open(cfg_path, "w") as f:
            yaml.dump(partial, f)
        config = PipelineConfig(work_dir=Path("."))
        with open(cfg_path) as f:
            cfg_data = yaml.safe_load(f)
        for section, data in cfg_data.items():
            subconf = getattr(config, section)
            for k, v in data.items():
                setattr(subconf, k, v)
        assert config.mis.distance_from_interacting_chain == 25
        # Non-overridden fields should keep defaults
        assert config.mis.gap_amino_acids == 22


class TestJsonConfigLoading:
    """Verify JSON config overrides dataclass defaults."""

    def test_json_overrides_mis(self, json_config_file: Path):
        config = PipelineConfig(work_dir=Path("."))
        with open(json_config_file) as f:
            cfg_data = json.load(f)
        for section, data in cfg_data.items():
            subconf = getattr(config, section)
            for k, v in data.items():
                setattr(subconf, k, v)
        assert config.mis.distance_from_interacting_chain == 12
