"""Tests for CLI argument parsing and sub-command routing."""

from __future__ import annotations

from pathlib import Path

from mis_design.cli import _build_parser, _build_config


class TestArgparseSubCommands:
    """Verify sub-command argument parsing via argparse."""

    def test_no_args_returns_none_command(self):
        """No sub-command should result in command=None (interactive mode)."""
        parser = _build_parser()
        args = parser.parse_args([])
        assert args.command is None

    def test_download_subcommand(self):
        """`mis-design download 7OH0` should parse correctly."""
        parser = _build_parser()
        args = parser.parse_args(["download", "7OH0"])
        assert args.command == "download"
        assert args.pdb_id == "7OH0"
        assert args.reuse is False

    def test_download_with_reuse(self):
        """`mis-design download 7OH0 --reuse` should set reuse flag."""
        parser = _build_parser()
        args = parser.parse_args(["download", "7OH0", "--reuse"])
        assert args.command == "download"
        assert args.reuse is True

    def test_mis_subcommand(self):
        """`mis-design mis --pdb test.pdb --chain A` should parse."""
        parser = _build_parser()
        args = parser.parse_args(["mis", "--pdb", "test.pdb", "--chain", "A"])
        assert args.command == "mis"
        assert args.pdb == "test.pdb"
        assert args.chain == "A"
        assert args.distance == 18  # default
        assert args.gap == 22  # default

    def test_mis_with_custom_options(self):
        """All MIS options should be parsed correctly."""
        parser = _build_parser()
        args = parser.parse_args([
            "mis", "--pdb", "7OH0.pdb", "--chain", "B",
            "--distance", "15", "--gap", "10", "--merge", "2", "--min-len", "5",
        ])
        assert args.pdb == "7OH0.pdb"
        assert args.chain == "B"
        assert args.distance == 15
        assert args.gap == 10
        assert args.merge == 2
        assert args.min_len == 5

    def test_design_subcommand(self):
        """`mis-design design --pdb test.pdb --chain A --mis-ranges "1-10,20-30"`."""
        parser = _build_parser()
        args = parser.parse_args([
            "design", "--pdb", "test.pdb", "--chain", "A",
            "--mis-ranges", "1127-1177,1197-1237",
        ])
        assert args.command == "design"
        assert args.mis_ranges == "1127-1177,1197-1237"
        assert args.iterations == 25
        assert args.designs == 4
        assert args.offset_range == 12

    def test_design_custom_params(self):
        parser = _build_parser()
        args = parser.parse_args([
            "design", "--pdb", "test.pdb", "--chain", "A",
            "--mis-ranges", "1-50", "--iterations", "50",
            "--designs", "2", "--offset-range", "8",
        ])
        assert args.iterations == 50
        assert args.designs == 2
        assert args.offset_range == 8

    def test_viz_subcommand(self):
        parser = _build_parser()
        args = parser.parse_args(["viz", "--pdb", "test.pdb"])
        assert args.command == "viz"
        assert args.pdb == "test.pdb"
        assert args.chain == "A"  # default
        assert args.no_browser is False

    def test_viz_no_browser(self):
        parser = _build_parser()
        args = parser.parse_args(["viz", "--pdb", "test.pdb", "--no-browser"])
        assert args.no_browser is True

    def test_run_subcommand(self):
        parser = _build_parser()
        args = parser.parse_args(["run", "--pdb-id", "7OH0", "--chain", "A"])
        assert args.command == "run"
        assert args.pdb_id == "7OH0"
        assert args.chain == "A"
        assert args.reuse is False
        assert args.no_browser is False

    def test_run_with_reuse_and_no_browser(self):
        parser = _build_parser()
        args = parser.parse_args([
            "run", "--pdb-id", "7OH0", "--chain", "A",
            "--reuse", "--no-browser",
        ])
        assert args.reuse is True
        assert args.no_browser is True


class TestGlobalFlags:
    """Verify global flags work in interactive mode."""

    def test_verbose_global_flag(self):
        parser = _build_parser()
        args = parser.parse_args(["--verbose"])
        assert args.verbose is True

    def test_batch_global_flag(self):
        parser = _build_parser()
        args = parser.parse_args(["--batch"])
        assert args.batch is True

    def test_work_dir_global_flag(self):
        parser = _build_parser()
        args = parser.parse_args(["--work-dir", "/custom/path"])
        assert args.work_dir == "/custom/path"

    def test_config_global_flag(self):
        parser = _build_parser()
        args = parser.parse_args(["--config", "myconfig.yaml"])
        assert args.config == "myconfig.yaml"

    def test_browser_global_flag(self):
        parser = _build_parser()
        args = parser.parse_args(["--browser", "firefox"])
        assert args.browser == "firefox"


class TestBuildConfig:
    """Verify _build_config produces correct PipelineConfig."""

    def test_verbose_wired(self):
        """Verbose flag should propagate to config.verbose."""
        parser = _build_parser()
        args = parser.parse_args(["--verbose"])
        config = _build_config(args)
        assert config.verbose is True

    def test_batch_wired(self):
        args = _build_parser().parse_args(["--batch"])
        config = _build_config(args)
        assert config.batch_mode is True

    def test_reuse_pdb_wired(self):
        args = _build_parser().parse_args(["--reuse-pdb"])
        config = _build_config(args)
        assert config.reuse_downloaded is True

    def test_no_browser_wired(self):
        args = _build_parser().parse_args(["--no-browser"])
        config = _build_config(args)
        assert config.no_browser is True

    def test_work_dir_resolved(self):
        args = _build_parser().parse_args(["--work-dir", "."])
        config = _build_config(args)
        assert config.work_dir.is_absolute()
