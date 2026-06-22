"""Interactive CLI for MIS Design pipeline."""

from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path
from typing import Optional

from rich.console import Console
from rich.table import Table
from rich.prompt import Prompt
from rich import print as rprint

from mis_design.core.config import PipelineConfig
from mis_design.core.pdb_fetch import download_pdb, detect_chains, get_pdb_content
from mis_design.core.mis_finder import run_mis_pipeline
from mis_design.core.close_mis import run_close_mis_sequential, get_best_design
from mis_design.core.viz import save_viewer_html, build_simple_pdb_viewer, build_ngl_viewer_html
from mis_design.core.browser import open_in_browser, get_available_browsers, is_wsl


console = Console()


def banner(title: str, step: int, total: int) -> None:
    rprint(f"\n[bold cyan]{'='*60}[/bold cyan]")
    rprint(f"[bold white]{title}[/bold white]  [dim]Step {step}/{total}[/dim]")
    rprint(f"[bold cyan]{'='*60}[/bold cyan]\n")


def error(msg: str) -> None:
    rprint(f"[red]Error: {msg}[/red]")


def success(msg: str) -> None:
    rprint(f"[green]{msg}[/green]")


def menu(title: str, choices: list[str]) -> str:
    rprint(f"[bold]{title}[/bold]")
    for c in choices:
        # Escape opening bracket so Rich doesn't strip [g] [n] etc.
        escaped = c.replace("[", "\\[")
        rprint(f"  {escaped}")
    rprint()
    choice = Prompt.ask("  Choice").strip().lower()
    nav_map = {"n": "n", "b": "b", "q": "q", "g": "g", "f": "f", "s": "s"}
    if choice in nav_map:
        return nav_map[choice]
    return choice


# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Interactive CLI
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

class InteractiveCLI:
    """Interactive CLI for MIS Design."""

    def __init__(self, config: PipelineConfig):
        self.config = config
        self.pdb_file: Optional[Path] = None
        self.chains: list[str] = []
        self.mis_result: dict = {}
        self.results: list[dict] = []
        self.best_design: Optional[dict] = None
        self._viz_html: Optional[Path] = None
        self.interacting_chains: list[str] = []
        self._auto_advance: bool = False
        self.loop_regions: list[dict] = []
        self.mis_tracks: dict = {}

    def run(self) -> None:
        rprint("[bold magenta]\n  MIS Design - Minimal Interface Sequence Design[/bold magenta]")
        rprint("[dim]  Keys:  n=next  b=back  g=settings  q=quit\n[/dim]")
        step = 1
        while True:
            try:
                if step == 1:
                    step = self._step1_pdb_input()
                elif step == 2:
                    step = self._step2_mis_selection()
                elif step == 3:
                    step = self._step3_rfdiffusion()
                elif step == 4:
                    step = self._step4_save_finish()
                else:
                    break
            except KeyboardInterrupt:
                rprint("\n[yellow]Interrupted.[/yellow]")
                break
            except EOFError:
                break
        rprint("\n[bold]Goodbye![/bold]\n")

    # â”€â”€ helpers â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€

    def _pdb_path(self) -> Optional[Path]:
        return self.config.pdb.full_pdb_path or self.config.pdb.pdb_file_path

    # â”€â”€ settings â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€

    def _settings_prompt(self, title: str, settings: list[tuple[str, str]]) -> None:
        rprint(f"\n[bold]=== {title} ===[/bold]")
        for i, (k, v) in enumerate(settings, 1):
            rprint(f"  [{i}] [yellow]{k}[/yellow]: {v}")
        rprint("  \u005bb] Back")
        choice = Prompt.ask("  Setting to change (number or 'b')").strip().lower()
        if choice == "b":
            return
        try:
            idx = int(choice) - 1
            if 0 <= idx < len(settings):
                key = settings[idx][0]
                new_val = Prompt.ask(f"  New value for [yellow]{key}[/yellow]", default=str(settings[idx][1])).strip()
                self._set_any_setting(key, new_val)
        except ValueError:
            pass

    def _set_any_setting(self, key: str, value: str) -> None:
        m = self.config.mis
        r = self.config.rfdiffusion
        o = self.config.output
        try:
            if key == "distance_threshold":
                m.distance_from_interacting_chain = int(value)
            elif key == "gap_aa":
                m.gap_amino_acids = int(value)
            elif key == "merge_aa":
                m.aminoacids_to_merge = int(value)
            elif key == "min_len":
                m.min_sequence_length = int(value)
            elif key == "use_custom_contigs":
                m.use_custom_contigs = value.lower() in ("true", "yes", "1")
            elif key == "custom_contigs":
                m.custom_contigs = value
            elif key == "minimize_distance":
                m.minimize_distance = value.lower() in ("true", "yes", "1")
            elif key == "iterations":
                r.iterations = int(value)
            elif key == "num_designs":
                r.num_designs = int(value)
            elif key == "offset_range":
                r.offset_range = int(value)
            elif key == "mpnn_num_seqs":
                r.mpnn_num_seqs = int(value)
            elif key == "mpnn_recycles":
                r.mpnn_num_recycles = int(value)
            elif key == "mpnn_temp":
                r.mpnn_sampling_temp = float(value)
            elif key == "mpnn_rm_aa":
                r.mpnn_rm_aa = value
            elif key == "mpnn_initial_guess":
                r.mpnn_initial_guess = value.lower() in ("true", "yes", "1")
            elif key == "mpnn_use_multimer":
                r.mpnn_use_multimer = value.lower() in ("true", "yes", "1")
            elif key == "browser":
                self.config.browser.browser = value
            elif key == "work_dir":
                self.config.work_dir = Path(value)
            elif key == "output_dir":
                o.output_dir = Path(value)
            elif key == "rfdiffusion_path":
                r.rfdiffusion_path = value
            elif key == "rfdiffusion_env":
                r.rfdiffusion_env = value
            elif key == "colabdesign_path":
                r.colabdesign_path = value
            else:
                error(f"Unknown setting: {key}")
                return
        except (ValueError, TypeError) as e:
            error(f"Invalid value '{value}' for {key}: {e}")
            return
        success(f"Updated [yellow]{key}[/yellow]")

    def _show_general_settings(self) -> None:
        available = get_available_browsers()
        self._settings_prompt("General Settings", [
            ("work_dir", str(self.config.work_dir)),
            ("output_dir", str(self.config.output.output_dir)),
            ("browser", self.config.browser.browser or f"(auto) [{', '.join(available)}]"),
            ("rfdiffusion_path", self.config.rfdiffusion.rfdiffusion_path),
            ("rfdiffusion_env", self.config.rfdiffusion.rfdiffusion_env or "(auto-detect)"),
            ("colabdesign_path", self.config.rfdiffusion.colabdesign_path),
        ])

    def _show_mis_settings(self) -> None:
        m = self.config.mis
        self._settings_prompt("MIS Settings", [
            ("distance_threshold", m.distance_from_interacting_chain),
            ("gap_aa", m.gap_amino_acids),
            ("merge_aa", m.aminoacids_to_merge),
            ("min_len", m.min_sequence_length),
            ("minimize_distance", m.minimize_distance),
            ("use_custom_contigs", m.use_custom_contigs),
            ("custom_contigs", m.custom_contigs or "(none)"),
        ])

    def _show_rf_settings(self) -> None:
        r = self.config.rfdiffusion
        self._settings_prompt("RFdiffusion Settings", [
            ("iterations", r.iterations),
            ("num_designs", r.num_designs),
            ("offset_range", r.offset_range),
            ("mpnn_num_seqs", r.mpnn_num_seqs),
            ("mpnn_recycles", r.mpnn_num_recycles),
            ("mpnn_temp", r.mpnn_sampling_temp),
            ("mpnn_rm_aa", r.mpnn_rm_aa),
            ("mpnn_initial_guess", r.mpnn_initial_guess),
            ("mpnn_use_multimer", r.mpnn_use_multimer),
        ])

    # â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â• STEP 1: PDB INPUT â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

    def _step1_pdb_input(self) -> int:
        banner("PDB Input", 1, 4)
        self._show_pdb_status()
        while True:
            choice = menu("Select action:", [
                "[1] Download PDB by ID",
                "[2] Upload PDB file",
                "[3] Select chain(s)",
                "[4] Open 3D viewer",
                "[5] Reuse PDB",
                "[6] Open previous design",
                "[g] General settings",
                "[n] Next     [q] Quit",
            ])
            if choice == "1":
                self._download_pdb()
            elif choice == "2":
                self._upload_pdb()
            elif choice == "3":
                self._select_chains()
            elif choice == "4":
                self._open_3d_viewer("pdb")
            elif choice == "5":
                self._reuse_pdb()
            elif choice == "6":
                result = self._open_previous_design()
                if result is not None:
                    return result
            elif choice == "g":
                self._show_general_settings()
            elif choice == "n":
                if not self.pdb_file:
                    error("No PDB loaded.")
                    continue
                if not self.config.pdb.chain_id:
                    error("No primary chain selected. Use [3] to select.")
                    continue
                if not self.interacting_chains:
                    error("Need at least 2 chains for MIS. Use [3] to select.")
                    continue
                return 2
            elif choice == "q":
                return -1

    def _show_pdb_status(self) -> None:
        if self.pdb_file:
            rprint(f"  [green]Loaded:[/green] {self.pdb_file.name}")
            rprint(f"  [green]Chains:[/green] {', '.join(self.chains)}")
            rprint(f"  [green]Primary:[/green] {self.config.pdb.chain_id or 'none'}   [green]Interacting:[/green] {', '.join(self.interacting_chains) or 'none'}")
        else:
            rprint("  [yellow]No PDB loaded.[/yellow]")

    def _download_pdb(self) -> None:
        pdb_id = Prompt.ask("  PDB ID (e.g. 9FJO)").strip().upper()
        if not pdb_id:
            return
        try:
            rprint(f"\n[cyan]Downloading {pdb_id}...[/cyan]")
            project_dir = self.config.work_dir / pdb_id
            pdb_file, fmt = download_pdb(pdb_id, project_dir)
            self.pdb_file = pdb_file
            self.config.pdb.pdb_id = pdb_id
            self.config.pdb.full_pdb_path = pdb_file
            self.config.pdb.pdb_file_path = pdb_file
            self.config.pdb.project_name = pdb_id
            success(f"Downloaded {pdb_id} (format: {fmt})")
            self.chains = detect_chains(pdb_file)
            rprint(f"  Chains: {', '.join(self.chains)}")
            self._prompt_chain_selection()
        except Exception as e:
            error(f"Download failed: {e}")

    def _reuse_pdb(self) -> None:
        """List previously downloaded/uploaded PDBs and let the user pick one."""
        # Scan work_dir for subdirectories containing .pdb files
        candidates = []
        for d in sorted(self.config.work_dir.iterdir()):
            if d.is_dir():
                pdbs = list(d.glob("*.pdb"))
                if pdbs:
                    candidates.append((d.name, pdbs[0]))
        if not candidates:
            error("No previously downloaded PDBs found.")
            rprint(f"  [dim]Work dir: {self.config.work_dir}[/dim]")
            return
        rprint("\n[bold]Previously downloaded/uploaded PDBs:[/bold]")
        for i, (name, path) in enumerate(candidates, 1):
            rprint(f"  [{i}] [yellow]{name}[/yellow]  ({path.name})")
        rprint("  \u005bc] Cancel")
        choice = Prompt.ask("  Select").strip().lower()
        if choice == "c":
            return
        try:
            idx = int(choice) - 1
            if 0 <= idx < len(candidates):
                name, pdb_file = candidates[idx]
                self.pdb_file = pdb_file
                self.config.pdb.pdb_id = name
                self.config.pdb.full_pdb_path = pdb_file
                self.config.pdb.pdb_file_path = pdb_file
                self.config.pdb.project_name = name
                success(f"Reusing {name}")
                self.chains = detect_chains(pdb_file)
                rprint(f"  Chains: {', '.join(self.chains)}")
                self._prompt_chain_selection()
        except (ValueError, IndexError):
            pass

    def _open_previous_design(self) -> Optional[int]:
        """Scan output dir for previous designs and jump to step 4."""
        import pandas as pd
        out_dir = self.config.output.output_dir
        if not out_dir.exists():
            error("No output directory found.")
            return None

        # Find all design folders (containing mpnn_results.csv)
        designs = []
        for folder in sorted(out_dir.iterdir()):
            if folder.is_dir():
                csv_path = folder / "mpnn_results.csv"
                if csv_path.exists():
                    # Parse protein name (prefix before first gap/offset)
                    name_parts = folder.name.split("-")
                    protein = name_parts[0] if name_parts else folder.name
                    try:
                        df = pd.read_csv(csv_path)
                        if "plddt" in df.columns:
                            best_row = df.loc[df["plddt"].idxmax()]
                            designs.append({
                                "protein": protein,
                                "folder": folder.name,
                                "plddt": float(best_row["plddt"]),
                                "design": int(best_row.get("design", 0)),
                                "n": int(best_row.get("n", 0)),
                                "seq": str(best_row.get("seq", "")),
                                "path": str(folder),
                            })
                    except Exception:
                        pass

        if not designs:
            error("No previous designs found.")
            rprint(f"  [dim]Searched: {out_dir}[/dim]")
            return None

        # Group by protein
        from collections import defaultdict
        by_protein = defaultdict(list)
        for d in designs:
            by_protein[d["protein"]].append(d)

        rprint("\n[bold cyan]Previous designs:[/bold cyan]")
        proteins = sorted(by_protein.keys())
        for i, prot in enumerate(proteins, 1):
            best = max(by_protein[prot], key=lambda d: d["plddt"])
            count = len(by_protein[prot])
            rprint(f"  [{i}] [yellow]{prot}[/yellow]  ({count} folders)  best pLDDT={best['plddt']:.3f}")

        rprint("  \u005bc] Cancel")
        choice = Prompt.ask("  Select protein").strip().lower()
        if choice == "c":
            return None
        try:
            idx = int(choice) - 1
            if 0 <= idx < len(proteins):
                prot = proteins[idx]
                # Load this protein's PDB
                proj_dir = self.config.work_dir / prot
                pdb_files = list(proj_dir.glob("*.pdb"))
                if pdb_files:
                    self.pdb_file = pdb_files[0]
                    self.config.pdb.pdb_id = prot
                    self.config.pdb.full_pdb_path = pdb_files[0]
                    self.config.pdb.pdb_file_path = pdb_files[0]
                    self.config.pdb.project_name = prot
                    self.chains = detect_chains(pdb_files[0])
                    self.config.pdb.chain_id = self.chains[0] if self.chains else "A"
                    self.config.pdb.selected_chains = self.chains
                    success(f"Loaded {prot}")

                # Find the absolute best design across all folders
                prot_designs = by_protein[prot]
                best_d = max(prot_designs, key=lambda d: d["plddt"])
                # Find PDB files in this folder
                folder_path = out_dir / best_d["folder"]
                pdb_in_folder = list(folder_path.glob("*.pdb"))
                best_pdb = str(pdb_in_folder[0]) if pdb_in_folder else ""

                self.results = [best_d]
                self.best_design = {
                    "plddt": best_d["plddt"],
                    "path": best_d["folder"],
                    "design": best_d["design"],
                    "n": best_d["n"],
                    "sequence": best_d["seq"],
                    "pdb_path": best_pdb,
                }
                self.config.best_design_info = self.best_design

                # Load design metadata for colored viewer (if available)
                import json as _json
                meta_path = folder_path / "design_meta.json"
                if meta_path.exists():
                    try:
                        meta = _json.loads(meta_path.read_text(encoding="utf-8"))
                        self.config.mis_optimized_sequences = meta.get("mis_sequences", [])
                        self.config.mis_num_sections = len(self.config.mis_optimized_sequences)
                        self.config.pdb.chain_id = meta.get("chain_id", self.config.pdb.chain_id)
                        self.loop_regions = meta.get("loop_regions", [])
                    except Exception:
                        pass
                self._build_final_viz()

                success(f"Loaded design for {prot}: pLDDT={best_d['plddt']:.3f}")
                return 4  # jump to step 4
        except (ValueError, IndexError):
            pass
        return None

    def _upload_pdb(self) -> None:
        path_str = Prompt.ask("  File path").strip()
        if not path_str:
            return
        pdb_file = Path(path_str)
        if not pdb_file.exists():
            error(f"File not found: {pdb_file}")
            return
        try:
            self.pdb_file = pdb_file
            pdb_id = pdb_file.stem
            self.config.pdb.pdb_id = pdb_id
            self.config.pdb.full_pdb_path = pdb_file
            self.config.pdb.pdb_file_path = pdb_file
            self.config.pdb.project_name = pdb_id
            project_dir = self.config.work_dir / pdb_id
            project_dir.mkdir(parents=True, exist_ok=True)
            dest = project_dir / pdb_file.name
            if dest != pdb_file:
                shutil.copy(pdb_file, dest)
                self.pdb_file = dest
                self.config.pdb.full_pdb_path = dest
                self.config.pdb.pdb_file_path = dest
            success(f"Loaded {pdb_file.name}")
            self.chains = detect_chains(pdb_file)
            rprint(f"  Chains: {', '.join(self.chains)}")
            self._prompt_chain_selection()
        except Exception as e:
            error(f"Failed to load: {e}")

    def _prompt_chain_selection(self) -> None:
        if not self.chains:
            return
        rprint(f"\n[bold]Available chains: {', '.join(self.chains)}[/bold]")
        rprint("\n[bold cyan]Primary chain (where MIS is found):[/bold cyan]")
        if len(self.chains) == 1:
            primary = self.chains[0]
            rprint(f"  Only chain available: {primary}")
        else:
            primary = Prompt.ask("  Primary chain", default=self.chains[0]).strip().upper()
            if primary not in self.chains:
                primary = self.chains[0]
        self.config.pdb.chain_id = primary
        rprint("\n[bold cyan]Interacting chains (distance partner):[/bold cyan]")
        other_chains = [c for c in self.chains if c != primary]
        if other_chains:
            default_interacting = ' '.join(other_chains)
            choice = Prompt.ask("  Interacting chains", default=default_interacting).strip()
            if choice:
                interacting = [c.strip().upper() for c in choice.replace(",", " ").split()
                               if c.strip().upper() in self.chains and c.strip().upper() != primary]
                self.interacting_chains = interacting or other_chains
            else:
                self.interacting_chains = other_chains
        else:
            rprint("  [yellow]Need at least 2 chains for MIS detection.[/yellow]")
            self.interacting_chains = []
        self.config.pdb.selected_chains = [primary] + self.interacting_chains
        success(f"Primary: {primary} | Interacting: {', '.join(self.interacting_chains)}")

    def _select_chains(self) -> None:
        if not self.chains:
            error("No PDB loaded.")
            return
        self._prompt_chain_selection()

    def _open_3d_viewer(self, mode: str = "pdb") -> None:
        pdb_file = self._pdb_path()
        if not pdb_file or not pdb_file.exists():
            error("No PDB loaded.")
            return
        pdb_content = get_pdb_content(pdb_file)
        viz_dir = self.config.work_dir / self.config.pdb.pdb_id / "viz"
        viz_dir.mkdir(parents=True, exist_ok=True)

        if mode == "design" and (self.loop_regions or self.best_design):
            # Always build the design viewer from scratch (don't rely on _viz_html)
            self._build_final_viz()
            viz_path = self._viz_html if (self._viz_html and self._viz_html.exists()) else viz_dir / "pdb_viewer.html"
            if not viz_path.exists():
                html = build_simple_pdb_viewer(pdb_content, chain_id=self.config.pdb.chain_id)
                viz_path.write_text(html)
        elif mode == "mis" and self.mis_tracks:
            # Open the combined dual-viewer
            viz_path = viz_dir / "mis_tracks.html"
            if not viz_path.exists():
                self._build_combined_viz()
        elif mode == "mis" and self.mis_result:
            sequences = self.mis_result["optimized_sequences"]
            if sequences and not isinstance(sequences[0], tuple):
                sequences = [(s[0], s[-1]) for s in sequences]
            viz_path = viz_dir / "mis_viewer.html"
            save_viewer_html(viz_path, pdb_content, self.config.pdb.chain_id, sequences,
                             show_distances=True, distances=self.mis_result.get("inter_segment_distances", []))
        else:
            viz_path = viz_dir / "pdb_viewer.html"
            html = build_simple_pdb_viewer(pdb_content, chain_id=self.config.pdb.chain_id)
            viz_path.write_text(html)
        browser_name = self.config.browser.browser
        if open_in_browser(viz_path, browser=browser_name):
            success("3D viewer opened in browser")
        else:
            rprint("\n[cyan]Open this file in your browser:[/cyan]")
            rprint(f"  [bold cyan]{viz_path}[/bold cyan]\n")

    # â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â• STEP 2: MIS SELECTION â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

    def _step2_mis_selection(self) -> int:
        if self._auto_advance:
            self._auto_advance = False
            return 3
        banner("MIS Selection", 2, 4)
        self._show_track_status()

        while True:
            if self.mis_tracks:
                choices = [
                    "[1] Select Sequential",
                    "[2] Select Reordered",
                    "[3] Open 3D viewer (both tracks)",
                    "[4] Run analysis again",
                    "[s] MIS settings",
                    "[g] General settings",
                    "[b] Back to PDB Input",
                    "[q] Quit",
                ]
            else:
                choices = [
                    "[1] Run MIS analysis",
                    "[4] Use custom contigs",
                    "[s] MIS settings",
                    "[g] General settings",
                    "[b] Back to PDB Input",
                    "[q] Quit",
                ]
            choice = menu("Select action:", choices)

            if choice == "1":
                if self.mis_tracks:
                    # Confirm before committing
                    t = self.mis_tracks["sequential"]
                    rprint(f"\n[cyan]Sequential:[/cyan] {', '.join(t['final_sequences'])}")
                    rprint(f"  Score={t['total_distance']:.2f}  (sum={t['sum_distance']:.2f}  max={t['max_distance']:.2f})")
                    confirm = Prompt.ask("[bold]Proceed to RFdiffusion with this track?[/bold] [bold]y[/bold]/n", default="y").strip().lower()
                    if confirm in ("y", "yes", ""):
                        return self._select_track("sequential")
                else:
                    self._run_mis_analysis()
            elif choice == "2" and self.mis_tracks:
                t = self.mis_tracks["reordered"]
                rprint(f"\n[cyan]Reordered:[/cyan] {', '.join(t['final_sequences'])}")
                rprint(f"  Score={t['total_distance']:.2f}  (sum={t['sum_distance']:.2f}  max={t['max_distance']:.2f})")
                confirm = Prompt.ask("[bold]Proceed to RFdiffusion with this track?[/bold] [bold]y[/bold]/n", default="y").strip().lower()
                if confirm in ("y", "yes", ""):
                    return self._select_track("reordered")
            elif choice == "3" and self.mis_tracks:
                self._open_3d_viewer("mis")
            elif choice == "4":
                self._run_mis_analysis()
            elif choice in ("s", "m"):
                self._show_mis_settings()
            elif choice == "g":
                self._show_general_settings()
            elif choice == "b":
                return 1
            elif choice == "q":
                return -1

    def _show_track_status(self) -> None:
        if self.mis_tracks:
            for name in ("sequential", "reordered"):
                t = self.mis_tracks[name]
                rprint(f"  [bold]{name.title()}:[/bold] {', '.join(t['final_sequences'])}")
                rprint(f"    Score={t['total_distance']:.2f}  (sum={t['sum_distance']:.2f}  max={t['max_distance']:.2f})")
                for d in t["inter_segment_distances"]:
                    rprint(f"    {d['from']} -> {d['to']}: [yellow]{d['distance']:.2f} A[/yellow]")
            if self.mis_result:
                sel = "reordered" if self.mis_result is self.mis_tracks.get("reordered") else "sequential"
                rprint(f"  [green]Selected: {sel}[/green]")
        else:
            rprint("  [yellow]Not analyzed yet. Run MIS analysis or use custom contigs.[/yellow]")
        if not self.mis_tracks:
            m = self.config.mis
            rprint(f"  [dim]distance={m.distance_from_interacting_chain}A  gap={m.gap_amino_acids}aa  merge={m.aminoacids_to_merge}  min_len={m.min_sequence_length}[/dim]")

    def _select_track(self, name: str) -> None:
        """Select a track and advance to step 3."""
        t = self.mis_tracks[name]
        self.mis_result = t
        self.config.mis_num_sections = t["num_sections"]
        self.config.mis_optimized_sequences = t["optimized_sequences"]
        self.config.mis_final_sequences = t["final_sequences"]
        success(f"Selected {name}: {', '.join(t['final_sequences'])} (score={t['total_distance']:.2f})")
        return 3

    def _build_track_viz(self, name: str) -> None:
        """Build 3D viewer for a specific track."""
        pdb_file = self._pdb_path()
        if not pdb_file:
            return
        pdb_content = get_pdb_content(pdb_file)
        t = self.mis_tracks[name]
        seqs = t["optimized_sequences"]
        if seqs and not isinstance(seqs[0], tuple):
            seqs = [(s[0], s[-1]) for s in seqs]
        viz_dir = self.config.work_dir / self.config.pdb.pdb_id / "viz"
        viz_dir.mkdir(parents=True, exist_ok=True)
        viz_path = viz_dir / f"mis_{name}.html"
        html = build_ngl_viewer_html(
            pdb_content, chain_id=self.config.pdb.chain_id,
            mis_sequences=seqs, title=f"MIS {name.title()}")
        viz_path.write_text(html, encoding="utf-8")

    def _build_combined_viz(self) -> None:
        """Build a single HTML page with both tracks side by side."""
        pdb_file = self._pdb_path()
        if not pdb_file or not self.mis_tracks:
            return
        pdb_content = get_pdb_content(pdb_file)
        viz_dir = self.config.work_dir / self.config.pdb.pdb_id / "viz"
        viz_dir.mkdir(parents=True, exist_ok=True)
        viz_path = viz_dir / "mis_tracks.html"

        # Prepare data for each track
        tracks_data = {}
        for name in ("sequential", "reordered"):
            t = self.mis_tracks[name]
            seqs = t["optimized_sequences"]
            if seqs and not isinstance(seqs[0], tuple):
                seqs = [(s[0], s[-1]) for s in seqs]
            tracks_data[name] = {
                "seqs": seqs,
                "score": t["total_distance"],
                "sum": t["sum_distance"],
                "max": t["max_distance"],
                "label": name.title(),
            }

        html = self._build_dual_viewer_html(pdb_content, tracks_data)
        viz_path.write_text(html, encoding="utf-8")
        self._viz_html = viz_path

    def _build_dual_viewer_html(self, pdb_content: str,
                                tracks: dict) -> str:
        """Build HTML with two 3Dmol.js viewers side by side."""
        import json as _json
        pdb_json = _json.dumps(pdb_content)
        title = f"MIS Tracks — {self.config.pdb.pdb_id}"

        # Build JS for each track
        viewers_js = ""
        for name, tdata in tracks.items():
            seqs_json = _json.dumps(tdata["seqs"])
            colors = _json.dumps(["red", "lime", "blue", "yellow", "magenta", "cyan"])
            viewers_js += f"""
(function() {{
  var el = document.getElementById("viewer-{name}");
  var v = $3Dmol.createViewer(el, {{backgroundColor:"0x1a1a2e"}});
  v.addModel({pdb_json}, "pdb");
  var seqs = {seqs_json};
  var colors = {colors};
  v.setStyle({{chain:"{self.config.pdb.chain_id}"}}, {{cartoon:{{color:"white"}}}});
  for (var i=0; i<seqs.length; i++) {{
    var s=seqs[i][0], e=seqs[i][1];
    var col=colors[i%colors.length];
    var res=[]; for(var r=s;r<=e;r++) res.push(r);
    v.addStyle({{chain:"{self.config.pdb.chain_id}",resi:res}}, {{cartoon:{{color:col}}}});
    v.addStyle({{chain:"{self.config.pdb.chain_id}",resi:s}}, {{cartoon:{{color:"skyblue"}}}});
    v.addStyle({{chain:"{self.config.pdb.chain_id}",resi:e}}, {{cartoon:{{color:"black"}}}});
  }}
  v.zoomTo();
  v.render();
  // Store for controls
  window['v_{name}'] = v;
  window['v_{name}_state'] = {{spinning: false}};
}})();
"""

        html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<script src="https://3dmol.org/build/3Dmol.js"></script>
<style>
* {{ margin:0; padding:0; box-sizing:border-box; }}
body {{ font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif; background:#1a1a2e; color:#eee; overflow:hidden; }}
#header {{ position:absolute; top:0; left:0; width:100%; z-index:100; background:rgba(0,0,0,0.85); padding:10px 20px; border-bottom:1px solid #333; display:flex; align-items:center; gap:20px; font-size:13px; }}
#header h3 {{ margin:0; font-size:14px; color:#4fc3f7; }}
#header span {{ color:#888; }}
.container {{ display:flex; width:100vw; height:100vh; }}
.half {{ width:50vw; height:100vh; position:relative; }}
.half .label {{ position:absolute; top:60px; left:50%; transform:translateX(-50%); z-index:50; background:rgba(0,0,0,0.7); padding:4px 14px; border-radius:4px; font-size:12px; color:#4fc3f7; pointer-events:none; }}
.half .score {{ position:absolute; bottom:40px; left:50%; transform:translateX(-50%); z-index:50; background:rgba(0,0,0,0.7); padding:4px 14px; border-radius:4px; font-size:11px; color:#888; pointer-events:none; }}
.viewer {{ width:100%; height:100%; }}
#ctrl {{ position:absolute; bottom:10px; right:10px; z-index:100; background:rgba(0,0,0,0.85); border-radius:8px; padding:10px; display:flex; gap:6px; }}
.btn {{ padding:4px 10px; background:#2196f3; color:#fff; border:none; border-radius:3px; cursor:pointer; font-size:12px; }}
.btn:hover {{ background:#1976d2; }}
</style>
</head>
<body>
<div id="header"><h3>MIS Tracks</h3><span>White = chain | Colored segments + skyblue start + black end</span></div>
<div class="container">
  <div class="half">
    <div class="label">{tracks['sequential']['label']} (score={tracks['sequential']['score']:.2f})</div>
    <div id="viewer-sequential" class="viewer"></div>
    <div class="score">sum={tracks['sequential']['sum']:.2f} max={tracks['sequential']['max']:.2f}</div>
  </div>
  <div class="half">
    <div class="label">{tracks['reordered']['label']} (score={tracks['reordered']['score']:.2f})</div>
    <div id="viewer-reordered" class="viewer"></div>
    <div class="score">sum={tracks['reordered']['sum']:.2f} max={tracks['reordered']['max']:.2f}</div>
  </div>
</div>
<div id="ctrl">
  <button class="btn" onclick="spinBoth()">Spin</button>
  <button class="btn" onclick="resetBoth()">Reset</button>
</div>
<script>
{viewers_js}
function spinBoth() {{
  for (var name of ["sequential","reordered"]) {{
    var v = window['v_'+name];
    var s = window['v_'+name+'_state'];
    s.spinning = !s.spinning;
    v.spin(s.spinning);
  }}
}}
function resetBoth() {{
  location.reload();
}}
</script>
</body>
</html>"""
        return html

    def _use_custom_contigs(self) -> None:
        """Prompt for custom contigs and use them instead of MIS analysis."""
        rprint("\n[bold cyan]Custom Contigs[/bold cyan]")
        rprint("[dim]Enter residue ranges separated by commas or spaces, e.g.: 69-79, 107-119, 158-180[/dim]")
        contigs = Prompt.ask("  Custom contigs").strip()
        if not contigs:
            return
        # Validate format
        import re
        parts = [p.strip() for p in contigs.replace(",", " ").split() if p.strip()]
        for p in parts:
            if not re.match(r"^\d+\s*-\s*\d+$", p):
                error(f"Invalid range: '{p}'. Expected format: start-end (e.g. 69-79)")
                return
            s, e = p.replace(" ", "").split("-")
            if int(e) <= int(s):
                error(f"Reversed range: '{p}'. Start must be less than end.")
                return
        self.config.mis.use_custom_contigs = True
        self.config.mis.custom_contigs = contigs
        self._run_mis_analysis()

    def _run_mis_analysis(self) -> None:
        pdb_file = self._pdb_path()
        if not pdb_file:
            error("No PDB loaded.")
            return
        rprint(f"\n[cyan]Running MIS analysis on {pdb_file.stem}, chain {self.config.pdb.chain_id}...[/cyan]")

        self.mis_tracks = {}

        # Run both tracks: sequential and reordered
        for minimize in (False, True):
            label = "sequential" if not minimize else "reordered"
            rprint(f"  [dim]Track: {label}...[/dim]")
            try:
                result = run_mis_pipeline(
                    pdb_file=str(pdb_file), chain_id=self.config.pdb.chain_id,
                    use_custom_contigs=self.config.mis.use_custom_contigs,
                    custom_contigs=self.config.mis.custom_contigs,
                    distance_from_interacting_chain=self.config.mis.distance_from_interacting_chain,
                    gap_amino_acids=self.config.mis.gap_amino_acids,
                    aminoacids_to_merge=self.config.mis.aminoacids_to_merge,
                    min_sequence_length=self.config.mis.min_sequence_length,
                    minimize_distance=minimize)
                self.mis_tracks[label] = result
            except Exception as e:
                error(f"{label} track failed: {e}")

        if not self.mis_tracks:
            return

        success(f"MIS analysis complete: {self.mis_tracks['sequential']['num_sections']} segments")

        # Show comparison
        table = Table(title="MIS Tracks Comparison")
        table.add_column("Track", style="bold")
        table.add_column("Segments")
        table.add_column("Score")
        table.add_column("Sum")
        table.add_column("Max")
        for name in ("sequential", "reordered"):
            t = self.mis_tracks[name]
            table.add_row(
                name.title(),
                ", ".join(t["final_sequences"]),
                f"{t['total_distance']:.2f}",
                f"{t['sum_distance']:.2f}",
                f"{t['max_distance']:.2f}",
            )
        console.print(table)

        # Show distances for each track
        for name in ("sequential", "reordered"):
            t = self.mis_tracks[name]
            rprint(f"  [bold]{name.title()}[/bold] distances:")
            for d in t["inter_segment_distances"]:
                rprint(f"    {d['from']} -> {d['to']}: [yellow]{d['distance']:.2f} A[/yellow]")

        # Build combined viewer with both tracks side by side
        self._build_combined_viz()

        rprint("\n[cyan]Use [1] or [2] to pick a track and proceed to design. [3] to view both side by side.[/cyan]")

    # â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â• STEP 3: RFDIFFUSION â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

    def _step3_rfdiffusion(self) -> int:
        # Auto-advance to step 4 after RFdiffusion completes
        if self._auto_advance:
            self._auto_advance = False
            return 4
        banner("RFdiffusion - Loop Generation", 3, 4)
        self._show_rf_status()
        while True:
            choice = menu("Select action:", [
                "[1] Run Test (25 iter)",
                "[2] Run RFdiffusion",
                "[3] Show results",
                "[4] Open 3D viewer",
                "[s] Diffusion settings",
                "[g] General settings",
                "[n] Next   [b] Back   [q] Quit",
            ])
            if choice == "1":
                self._run_rfdiffusion(iterations=25)
                if self._auto_advance:
                    self._auto_advance = False
                    return 4
            elif choice == "2":
                iters = self.config.rfdiffusion.iterations
                rprint(f"\n[cyan]Full run: {iters} iterations, {self.config.rfdiffusion.offset_range} offsets[/cyan]")
                confirm = Prompt.ask("[bold]Continue?[/bold] [bold]y[/bold]/n", default="y").strip().lower()
                if confirm not in ("y", "yes", ""):
                    continue
                self._run_rfdiffusion(iterations=iters)
                if self._auto_advance:
                    self._auto_advance = False
                    return 4
            elif choice == "3":
                self._show_rf_results()
            elif choice == "4":
                self._open_3d_viewer("design")
            elif choice in ("s", "d"):
                self._show_rf_settings()
            elif choice == "g":
                self._show_general_settings()
            elif choice == "n":
                if not self.results:
                    error("Run RFdiffusion first.")
                    continue
                return 4
            elif choice == "b":
                return 2
            elif choice == "q":
                return -1

    def _show_rf_status(self) -> None:
        if self.results:
            rprint(f"  [green]Designs:[/green] {len(self.results)} offsets completed")
            if self.best_design:
                rprint(f"  [green]Best pLDDT:[/green] {self.best_design['plddt']:.3f}")
        else:
            rprint("  [yellow]Not run yet.[/yellow]")
        rprint(f"  [dim]iterations={self.config.rfdiffusion.iterations}  designs={self.config.rfdiffusion.num_designs}  offset_range={self.config.rfdiffusion.offset_range}[/dim]")

    def _run_rfdiffusion(self, iterations: Optional[int] = None) -> None:
        pdb_file = self._pdb_path()
        if not pdb_file:
            error("No PDB loaded.")
            return
        if not self.mis_result:
            error("Run MIS analysis first.")
            return
        if iterations is None:
            iterations = self.config.rfdiffusion.iterations

        is_test = iterations <= 50
        label = "Test" if is_test else "Full"
        rprint(f"\n[cyan]Running RFdiffusion ({label})...[/cyan]")
        rprint(f"  offsets={self.config.rfdiffusion.offset_range}  iterations={iterations}  designs/offset={self.config.rfdiffusion.num_designs}")
        opt_seqs = self.config.mis_optimized_sequences
        if opt_seqs and not isinstance(opt_seqs[0], list):
            opt_seqs = [list(s) if isinstance(s, tuple) else [s] for s in opt_seqs]

        try:
            # Sequential closure for both test and full runs
            self.results, self.loop_regions = run_close_mis_sequential(
                pdb_file=pdb_file, chain_id=self.config.pdb.chain_id,
                optimized_sequences=opt_seqs, final_sequences=self.config.mis_final_sequences,
                num_sections=self.config.mis_num_sections,
                rfdiffusion_path=self.config.rfdiffusion.rfdiffusion_path,
                rfdiffusion_env=self.config.rfdiffusion.rfdiffusion_env,
                colabdesign_path=self.config.rfdiffusion.colabdesign_path,
                output_dir=self.config.output.output_dir,
                iterations=iterations,
                num_designs=self.config.rfdiffusion.num_designs,
                visual=self.config.rfdiffusion.visual,
                offset_range=self.config.rfdiffusion.offset_range,
                mpnn_num_seqs=self.config.rfdiffusion.mpnn_num_seqs,
                mpnn_num_recycles=self.config.rfdiffusion.mpnn_num_recycles,
                mpnn_rm_aa=self.config.rfdiffusion.mpnn_rm_aa,
                mpnn_sampling_temp=self.config.rfdiffusion.mpnn_sampling_temp,
                mpnn_initial_guess=self.config.rfdiffusion.mpnn_initial_guess,
                mpnn_use_multimer=self.config.rfdiffusion.mpnn_use_multimer,
                progress_callback=self._rf_progress,
                quiet=not self.config.verbose)

            self.config.design_results = self.results
            self.best_design = get_best_design(self.results, self.config.output.output_dir)
            if self.best_design:
                self.config.best_design_info = self.best_design
                # Build visualization of final design
                self._build_final_viz()
            success(f"RFdiffusion ({label}) complete: {len(self.results)} designs")
            # Auto-advance to step 4
            self._auto_advance = True
        except Exception as e:
            error(f"RFdiffusion failed: {e}")
            import traceback
            traceback.print_exc()

    def _build_final_viz(self) -> None:
        """Build final 3Dmol viewer showing MIS segments + designed loops."""
        if not self.best_design:
            self._build_design_viz()
            return
        # Get the best design PDB
        source = self.best_design.get("pdb_path", "") if self.best_design else ""
        if not source or not Path(source).exists():
            self._build_design_viz()
            return

        pdb_content = get_pdb_content(Path(source))
        viz_dir = self.config.work_dir / self.config.pdb.pdb_id / "viz"
        viz_dir.mkdir(parents=True, exist_ok=True)

        # Build loop regions for viewer
        loop_positions = []
        if hasattr(self, 'loop_regions') and self.loop_regions:
            for lr in self.loop_regions:
                loop_positions.append((lr["start"], lr["end"]))

        # Pass both MIS and loop regions to the viewer
        mis_seqs = self.config.mis_optimized_sequences
        if mis_seqs and not isinstance(mis_seqs[0], tuple):
            mis_seqs = [(s[0], s[-1]) for s in mis_seqs]

        self._viz_html = viz_dir / "rfdiffusion_complete.html"
        html = build_ngl_viewer_html(
            pdb_content, chain_id=self.config.pdb.chain_id,
            mis_sequences=mis_seqs,
            loop_sequences=loop_positions if loop_positions else None,
            title=f"MIS Design â€” {self.config.pdb.pdb_id} (complete)")
        self._viz_html.write_text(html, encoding="utf-8")

        # Save design metadata for reloading colored segments + loops later
        import json as _json
        meta = {
            "chain_id": self.config.pdb.chain_id,
            "mis_sequences": [[s[0], s[-1]] for s in (self.config.mis_optimized_sequences or [])],
            "loop_regions": [{"start": lr["start"], "end": lr["end"]} for lr in self.loop_regions],
        }
        meta_path = Path(source).parent / "design_meta.json"
        if meta_path.parent.exists():
            meta_path.write_text(_json.dumps(meta, indent=2), encoding="utf-8")

    def _rf_progress(self, stage: str, message: str, data: dict | None = None) -> None:
        if stage in ("offset_start", "offset_complete"):
            offset = data.get("offset", "?") if data else "?"
            rprint(f"  [dim]Offset {offset}: {message}[/dim]")

    def _show_rf_results(self) -> None:
        if not self.results:
            error("No results.")
            return

        # Show each gap's result
        for i, r in enumerate(self.results):
            label = f"Gap {i+1}/{len(self.results)}"
            rprint(f"\n[bold]{label}[/bold]  offset={r.get('offset','?')}  pLDDT={r.get('plddt',0):.3f}")
            rprint(f"  Path: {r.get('path','?')}")
            if r.get("contig"):
                rprint(f"  Contig: {r['contig']}")

        # Show loop regions detail
        if self.loop_regions:
            rprint("\n[bold yellow]Designed loops:[/bold yellow]")
            for i, lr in enumerate(self.loop_regions):
                length = lr.get("length", "?")
                rprint(f"  Loop {i+1}: residues {lr['start']}-{lr['end']}  length={length}aa")

        # Best design summary  
        if self.best_design:
            rprint("\n[bold green]Best design:[/bold green]")
            rprint(f"  pLDDT: {self.best_design['plddt']:.3f}")
            rprint(f"  Design: {self.best_design.get('design','?')}  N={self.best_design.get('n','?')}")
            seq = self.best_design.get("sequence", "")
            if seq:
                rprint(f"  Sequence ({len(seq)} aa): {seq}")

    def _build_design_viz(self) -> None:
        if not self.best_design:
            return
        pdb_path = self.best_design.get("pdb_path", "")
        if not pdb_path or not Path(pdb_path).exists():
            return
        pdb_content = get_pdb_content(Path(pdb_path))
        viz_dir = self.config.work_dir / self.config.pdb.pdb_id / "viz"
        viz_dir.mkdir(parents=True, exist_ok=True)
        self._viz_html = viz_dir / "rfdiffusion_best.html"
        html = build_simple_pdb_viewer(pdb_content, chain_id=self.config.pdb.chain_id)
        self._viz_html.write_text(html)

    # â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â• STEP 4: SAVE & FINISH â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

    def _step4_save_finish(self) -> int:
        banner("Save & Finish", 4, 4)
        self._show_save_status()
        while True:
            choice = menu("Select action:", [
                "[1] Show summary",
                "[2] Select design",
                "[3] Open 3D viewer",
                "[4] Save PDB",
                "[g] General settings",
                "[f] Finish   [b] Back   [q] Quit",
            ])
            if choice == "1":
                self._show_summary()
            elif choice == "2":
                self._select_design()
            elif choice == "3":
                self._open_3d_viewer("design")
            elif choice == "4":
                self._save_pdb()
            elif choice == "g":
                self._show_general_settings()
            elif choice == "f":
                rprint("\n[bold green]MIS Design complete![/bold green]")
                return -1
            elif choice == "b":
                return 3
            elif choice == "q":
                return -1

    def _show_save_status(self) -> None:
        if self.best_design:
            rprint(f"  [green]Best:[/green] pLDDT={self.best_design['plddt']:.3f}  ({self.best_design.get('path', '?')})")
        elif self.results:
            rprint(f"  [green]Designs:[/green] {len(self.results)} offsets")
        else:
            rprint("  [yellow]No designs.[/yellow]")

    def _show_summary(self) -> None:
        rprint("\n[bold]=== Pipeline Summary ===[/bold]")
        rprint(f"  PDB: {self.config.pdb.pdb_id}")
        rprint(f"  Chains: {', '.join(self.config.pdb.selected_chains) if self.config.pdb.selected_chains else self.config.pdb.chain_id}")
        rprint(f"  Primary: {self.config.pdb.chain_id}")
        rprint(f"  MIS segments: {self.config.mis_num_sections}")
        if self.config.mis_final_sequences:
            rprint(f"  Ranges: {', '.join(self.config.mis_final_sequences)}")
        rprint(f"  RFdiffusion runs: {len(self.results)}")
        if self.loop_regions:
            for i, lr in enumerate(self.loop_regions):
                rprint(f"  Loop {i+1}: {lr.get('length','?')} aa  offset={lr.get('offset','?')}")
        if self.best_design:
            rprint(f"  Best pLDDT: [bold green]{self.best_design['plddt']:.3f}[/bold green]")
            if self.best_design.get("sequence"):
                seq = self.best_design["sequence"]
                rprint(f"  Sequence ({len(seq)} aa): {seq}")

    def _select_design(self) -> None:
        if not self.results:
            error("No designs.")
            return
        # Sort all individual designs by pLDDT descending
        all_designs = []
        for r in self.results:
            # Each result is one gap's best — find its CSV for individual design scores
            p = r.get("plddt", 0)
            all_designs.append({
                "plddt": p,
                "gap": r.get("offset", "?"),
                "path": r.get("path", "?"),
            })

        # If we have per-offset CSV files, read individual designs
        for r in self.results:
            csv_dir = self.config.output.output_dir / r["path"]
            csv_file = csv_dir / "mpnn_results.csv"
            if csv_file.exists():
                import pandas as pd
                try:
                    df = pd.read_csv(csv_file)
                    if "plddt" in df.columns:
                        # Replace single entry with all from CSV
                        all_designs = [d for d in all_designs if d["path"] != r["path"]]
                        for _, row in df.iterrows():
                            all_designs.append({
                                "plddt": float(row["plddt"]),
                                "gap": f"{r.get('offset','?')}.{int(row.get('n',0))}",
                                "path": r["path"],
                                "design": int(row.get("design", 0)),
                                "n": int(row.get("n", 0)),
                                "seq": str(row.get("seq", "")),
                            })
                except Exception:
                    pass

        # Sort by pLDDT descending
        all_designs.sort(key=lambda d: d["plddt"], reverse=True)

        # Auto-select best if not already selected
        if not self.best_design and all_designs:
            best = all_designs[0]
            # Find the actual PDB path
            best_pdb = ""
            csv_dir = self.config.output.output_dir / best["path"]
            for f in csv_dir.glob("*.pdb"):
                best_pdb = str(f)
                break
            self.best_design = {
                "plddt": best["plddt"],
                "path": best["path"],
                "design": best.get("design", 0),
                "n": best.get("n", 0),
                "sequence": best.get("seq", ""),
                "pdb_path": best_pdb,
            }
            self.config.best_design_info = self.best_design
            self._build_design_viz()
            success(f"Auto-selected best: pLDDT={best['plddt']:.3f}")

        # Show top 5
        top = all_designs[:5]
        rprint(f"\n[bold]Top {len(top)} designs:[/bold]")
        from rich.table import Table as RTable
        table = RTable()
        table.add_column("Rank", justify="right")
        table.add_column("pLDDT", justify="right")
        table.add_column("Gap")
        table.add_column("Path")
        table.add_column("Seq (first 20)")
        for i, d in enumerate(top):
            marker = " *" if self.best_design and d["plddt"] == self.best_design.get("plddt") else ""
            seq_short = d.get("seq", "")[:20]
            table.add_row(
                f"{i+1}{marker}",
                f"{d['plddt']:.3f}",
                str(d.get("gap", "?")),
                d.get("path", "?"),
                seq_short,
            )
        console.print(table)

        rprint("  \u005bc] Cancel  \u005bnumber] Select by rank")
        choice = Prompt.ask("  Select").strip().lower()
        if choice == "c":
            return
        try:
            idx = int(choice) - 1
            if 0 <= idx < len(top):
                d = top[idx]
                best_pdb = ""
                csv_dir = self.config.output.output_dir / d["path"]
                for f in csv_dir.glob("*.pdb"):
                    best_pdb = str(f)
                    break
                self.best_design = {
                    "plddt": d["plddt"],
                    "path": d["path"],
                    "design": d.get("design", 0),
                    "n": d.get("n", 0),
                    "sequence": d.get("seq", ""),
                    "pdb_path": best_pdb,
                }
                self.config.best_design_info = self.best_design
                self._build_design_viz()
                success(f"Selected rank {idx+1}: pLDDT={d['plddt']:.3f}")
        except ValueError:
            pass

    def _save_pdb(self) -> None:
        if not self.best_design:
            error("No design selected.")
            return
        # Try to find the PDB file from best_design
        source = self.best_design.get("pdb_path", "")
        if not source or not Path(source).exists():
            # Search for any PDB in the design output folder
            out_dir_base = self.config.output.output_dir
            path_key = self.best_design.get("path", "")
            if path_key:
                candidates = sorted(out_dir_base.glob(f"{path_key}/*.pdb"))
                if not candidates:
                    candidates = sorted(out_dir_base.glob(f"{path_key}/**/*.pdb"))
                if candidates:
                    source = str(candidates[0])
        if not source or not Path(source).exists():
            error("Source PDB not found.")
            return
        out_dir_str = Prompt.ask("  Output directory", default=str(self.config.work_dir / self.config.pdb.pdb_id)).strip()
        filename = Prompt.ask("  Filename", default=f"{self.config.pdb.pdb_id}_MIS.pdb").strip()
        if not filename.endswith(".pdb"):
            filename += ".pdb"
        out_dir = Path(out_dir_str)
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / filename
        try:
            shutil.copy(source, out_path)
            success(f"Saved: {out_path}")
        except Exception as e:
            error(f"Save failed: {e}")


# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•
# Module-level functions (config, sub-commands, parser, main)
# â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•â•

def _build_config(args) -> PipelineConfig:
    """Build a PipelineConfig from parsed CLI arguments."""
    config = PipelineConfig(work_dir=Path(args.work_dir).absolute())
    if args.config:
        cfg_path = Path(args.config)
        if cfg_path.suffix.lower() == ".json":
            import json
            with open(cfg_path, "r") as f:
                cfg_data = json.load(f)
        else:
            import yaml
            with open(cfg_path, "r") as f:
                cfg_data = yaml.safe_load(f)
        for section, data in cfg_data.items():
            if hasattr(config, section):
                subconf = getattr(config, section)
                for k, v in data.items():
                    setattr(subconf, k, v)
    if args.output_dir:
        config.output.output_dir = Path(args.output_dir).absolute()
    else:
        config.output.output_dir = config.work_dir / "outputs"
    config.rfdiffusion.rfdiffusion_path = args.rfdiffusion_path
    config.rfdiffusion.colabdesign_path = args.colabdesign_path
    config.browser.browser = args.browser
    config.batch_mode = getattr(args, "batch", False) or getattr(args, "interactive_batch", False)
    config.reuse_downloaded = getattr(args, "reuse_pdb", False)
    config.verbose = getattr(args, "verbose", False)
    config.no_browser = getattr(args, "no_browser", False)
    if args.rfdiffusion_env:
        config.rfdiffusion.rfdiffusion_env = args.rfdiffusion_env
    else:
        home = os.path.expanduser("~")
        for candidate in [f"{home}/.local/share/mamba/envs/rfdiffusion", f"{home}/miniconda3/envs/rfdiffusion", f"{home}/anaconda3/envs/rfdiffusion"]:
            if (Path(candidate) / "bin" / "python").exists():
                config.rfdiffusion.rfdiffusion_env = candidate
                break
    config.work_dir.mkdir(parents=True, exist_ok=True)
    config.output.output_dir.mkdir(parents=True, exist_ok=True)
    if not config.browser.browser:
        available = get_available_browsers()
        if is_wsl():
            for preferred in ['wslview', 'chrome', 'edge', 'firefox', 'brave']:
                if preferred in available:
                    config.browser.browser = preferred
                    break
        else:
            if 'xdg-open' in available:
                config.browser.browser = 'xdg-open'
            elif available:
                config.browser.browser = available[0]
        if config.browser.browser and config.verbose:
            rprint(f"[dim]  Auto-detected browser: {config.browser.browser}[/dim]")
    return config


def _cmd_download(args, config: PipelineConfig) -> None:
    """Handle `mis-design download <pdb-id> [--reuse]`."""
    config.reuse_downloaded = args.reuse
    cli = InteractiveCLI(config=config)
    rprint(f"\n[cyan]Downloading {args.pdb_id}...[/cyan]")
    try:
        project_dir = config.work_dir / args.pdb_id
        pdb_file, fmt = download_pdb(args.pdb_id, project_dir)
        cli.pdb_file = pdb_file
        cli.config.pdb.pdb_id = args.pdb_id
        cli.config.pdb.full_pdb_path = pdb_file
        cli.config.pdb.pdb_file_path = pdb_file
        cli.config.pdb.project_name = args.pdb_id
        success(f"Downloaded {args.pdb_id} (format: {fmt})")
        cli.chains = detect_chains(pdb_file)
        rprint(f"  Chains detected: {', '.join(cli.chains)}")
    except Exception as e:
        error(f"Download failed: {e}")


def _cmd_mis(args, config: PipelineConfig) -> None:
    """Handle `mis-design mis --pdb <path> --chain <id> [options]`."""
    from mis_design.core.mis_finder import run_mis_pipeline
    pdb_file = Path(args.pdb)
    if not pdb_file.exists():
        error(f"PDB file not found: {pdb_file}")
        return
    config.pdb.pdb_id = pdb_file.stem
    config.pdb.chain_id = args.chain
    config.pdb.full_pdb_path = pdb_file
    config.pdb.pdb_file_path = pdb_file
    config.mis.distance_from_interacting_chain = args.distance
    config.mis.gap_amino_acids = args.gap
    config.mis.aminoacids_to_merge = args.merge
    config.mis.min_sequence_length = args.min_len
    rprint(f"\n[cyan]Running MIS analysis on {pdb_file.stem}, chain {args.chain}...[/cyan]")
    try:
        result = run_mis_pipeline(pdb_file=str(pdb_file), chain_id=args.chain,
                                  distance_from_interacting_chain=args.distance,
                                  gap_amino_acids=args.gap, aminoacids_to_merge=args.merge,
                                  min_sequence_length=args.min_len,
                                  minimize_distance=config.mis.minimize_distance)
        config.mis_num_sections = result["num_sections"]
        config.mis_optimized_sequences = result["optimized_sequences"]
        config.mis_final_sequences = result["final_sequences"]
        success(f"MIS analysis: {result['num_sections']} segments found")
        for i, (seq, final) in enumerate(zip(result.get("resseqs", []), result.get("final_sequences", []))):
            rprint(f"  [{i+1}] {seq}  ->  {final}")
    except Exception as e:
        error(f"MIS analysis failed: {e}")


def _cmd_design(args, config: PipelineConfig) -> None:
    """Handle `mis-design design --pdb <path> --chain <id> --mis-ranges <ranges> [options]`."""
    from mis_design.core.close_mis import run_close_mis, get_best_design
    pdb_file = Path(args.pdb)
    if not pdb_file.exists():
        error(f"PDB file not found: {pdb_file}")
        return
    config.pdb.pdb_id = pdb_file.stem
    config.pdb.chain_id = args.chain
    config.pdb.full_pdb_path = pdb_file
    config.pdb.pdb_file_path = pdb_file
    config.rfdiffusion.iterations = args.iterations
    config.rfdiffusion.num_designs = args.designs
    config.rfdiffusion.offset_range = args.offset_range

    ranges = [r.strip() for r in args.mis_ranges.split(",")]
    optimized_sequences = []
    final_sequences = []
    for r in ranges:
        parts = r.split("-")
        start, end = int(parts[0]), int(parts[1])
        optimized_sequences.append([start, end])
        final_sequences.append(r)
    config.mis_final_sequences = final_sequences
    config.mis_num_sections = len(optimized_sequences)

    rprint(f"\n[cyan]Running RFdiffusion on {pdb_file.stem}, chain {args.chain}...[/cyan]")
    try:
        results = run_close_mis(
            pdb_file=pdb_file, chain_id=args.chain,
            optimized_sequences=optimized_sequences, final_sequences=final_sequences,
            num_sections=len(optimized_sequences),
            rfdiffusion_path=config.rfdiffusion.rfdiffusion_path,
            rfdiffusion_env=config.rfdiffusion.rfdiffusion_env,
            colabdesign_path=config.rfdiffusion.colabdesign_path,
            output_dir=config.output.output_dir,
            iterations=args.iterations, num_designs=args.designs,
            offset_range=args.offset_range, quiet=not config.verbose)
        config.design_results = results
        best = get_best_design(results, config.output.output_dir)
        if best:
            config.best_design_info = best
            success(f"Best: pLDDT={best['plddt']:.3f}")
        success(f"RFdiffusion complete: {len(results)} offsets")
    except Exception as e:
        error(f"RFdiffusion failed: {e}")
        import traceback
        traceback.print_exc()


def _cmd_viz(args, config: PipelineConfig) -> None:
    """Handle `mis-design viz --pdb <path> [--no-browser]`."""
    pdb_file = Path(args.pdb)
    if not pdb_file.exists():
        error(f"PDB file not found: {pdb_file}")
        return
    from mis_design.core.pdb_fetch import get_pdb_content
    from mis_design.core.viz import build_simple_pdb_viewer
    pdb_content = get_pdb_content(pdb_file)
    viz_dir = config.work_dir / pdb_file.stem / "viz"
    viz_dir.mkdir(parents=True, exist_ok=True)
    viz_path = viz_dir / "viewer.html"
    html = build_simple_pdb_viewer(pdb_content, chain_id=args.chain)
    viz_path.write_text(html)
    success(f"Viewer saved: {viz_path}")
    if not args.no_browser:
        if open_in_browser(viz_path, browser=config.browser.browser):
            success("3D viewer opened in browser")
        else:
            rprint(f"\n[cyan]Open: {viz_path}[/cyan]\n")


def _cmd_run(args, config: PipelineConfig) -> None:
    """Handle `mis-design run --pdb-id <id> --chain <A> [options]` â€” full pipeline."""
    config.reuse_downloaded = args.reuse
    config.no_browser = args.no_browser
    rprint(f"\n[bold cyan]Step 1/4: PDB Input â€” {args.pdb_id}[/bold cyan]")
    project_dir = config.work_dir / args.pdb_id
    pdb_file, fmt = download_pdb(args.pdb_id, project_dir)
    config.pdb.pdb_id = args.pdb_id
    config.pdb.full_pdb_path = pdb_file
    config.pdb.pdb_file_path = pdb_file
    config.pdb.project_name = args.pdb_id
    config.pdb.chain_id = args.chain
    success(f"Downloaded {args.pdb_id} (format: {fmt})")
    chains = detect_chains(pdb_file)
    config.pdb.selected_chains = [args.chain] + [c for c in chains if c != args.chain]
    rprint(f"  Chains: {', '.join(chains)}")
    from mis_design.core.mis_finder import run_mis_pipeline
    rprint("\n[bold cyan]Step 2/4: MIS Selection[/bold cyan]")
    result = run_mis_pipeline(pdb_file=str(pdb_file), chain_id=args.chain,
                              distance_from_interacting_chain=config.mis.distance_from_interacting_chain,
                              gap_amino_acids=config.mis.gap_amino_acids,
                              aminoacids_to_merge=config.mis.aminoacids_to_merge,
                              min_sequence_length=config.mis.min_sequence_length,
                              minimize_distance=config.mis.minimize_distance)
    config.mis_num_sections = result["num_sections"]
    config.mis_optimized_sequences = result["optimized_sequences"]
    config.mis_final_sequences = result["final_sequences"]
    success(f"MIS analysis: {result['num_sections']} segments")
    from mis_design.core.close_mis import run_close_mis, get_best_design
    rprint("\n[bold cyan]Step 3/4: RFdiffusion[/bold cyan]")
    design_results = run_close_mis(pdb_file=pdb_file, chain_id=args.chain,
                                   optimized_sequences=result["optimized_sequences"],
                                   final_sequences=result["final_sequences"],
                                   num_sections=result["num_sections"],
                                   rfdiffusion_path=config.rfdiffusion.rfdiffusion_path,
                                   rfdiffusion_env=config.rfdiffusion.rfdiffusion_env,
                                   colabdesign_path=config.rfdiffusion.colabdesign_path,
                                   output_dir=config.output.output_dir,
                                   iterations=config.rfdiffusion.iterations,
                                   num_designs=config.rfdiffusion.num_designs,
                                   offset_range=config.rfdiffusion.offset_range,
                                   quiet=not config.verbose)
    config.design_results = design_results
    best = get_best_design(design_results, config.output.output_dir)
    if best:
        config.best_design_info = best
        success(f"RFdiffusion complete â€” best pLDDT: {best['plddt']:.3f}")
    else:
        success(f"RFdiffusion complete: {len(design_results)} offsets")
    if not args.no_browser and best:
        from mis_design.core.pdb_fetch import get_pdb_content
        from mis_design.core.viz import build_simple_pdb_viewer
        rprint("\n[bold cyan]Step 4/4: Visualization[/bold cyan]")
        best_pdb = Path(best["pdb_path"]) if "pdb_path" in best else Path(f"{config.output.output_dir}/{best['path']}_0.pdb")
        if best_pdb.exists():
            pdb_content = get_pdb_content(best_pdb)
            viz_dir = project_dir / "viz"
            viz_dir.mkdir(parents=True, exist_ok=True)
            viz_path = viz_dir / "rfdiffusion_best.html"
            viz_path.write_text(build_simple_pdb_viewer(pdb_content, chain_id=args.chain))
            if not args.no_browser:
                open_in_browser(viz_path, browser=config.browser.browser)
            success(f"Viewer: {viz_path}")
    rprint("\n[bold green]Pipeline complete![/bold green]")


def _build_parser() -> argparse.ArgumentParser:
    """Build the argument parser with sub-commands."""
    parser = argparse.ArgumentParser(description="MIS Design - Minimal Interface Sequence Design")
    parser.add_argument("--work-dir", type=str, default=".", help="Working directory")
    parser.add_argument("--output-dir", type=str, default=None, help="Output directory")
    parser.add_argument("--config", type=str, default=None, help="Path to JSON/YAML config")
    parser.add_argument("--batch", action="store_true", help="Run in non-interactive batch mode")
    parser.add_argument("--verbose", action="store_true", help="Enable detailed logging")
    parser.add_argument("--reuse-pdb", action="store_true", help="Reuse previously downloaded PDBs")
    parser.add_argument("--no-browser", action="store_true", help="Do not open browser automatically")
    parser.add_argument("--rfdiffusion-path", type=str, default="/mnt/q/RFdiffusion")
    parser.add_argument("--rfdiffusion-env", type=str, default="")
    parser.add_argument("--colabdesign-path", type=str, default="/mnt/q/ColabDesign")
    parser.add_argument("--browser", type=str, default="", help="Browser: chrome, edge, firefox, brave, or full path")
    subparsers = parser.add_subparsers(dest="command", title="commands")
    p_dl = subparsers.add_parser("download", help="Download a PDB file from RCSB")
    p_dl.add_argument("pdb_id", help="PDB identifier (e.g. 7OH0)")
    p_dl.add_argument("--reuse", action="store_true", help="Reuse previously downloaded PDB if available")
    p_mis = subparsers.add_parser("mis", help="Run MIS selection on a PDB chain")
    p_mis.add_argument("--pdb", required=True, help="PDB file path")
    p_mis.add_argument("--chain", required=True, help="Primary chain ID")
    p_mis.add_argument("--distance", type=int, default=18, help="Distance threshold (A)")
    p_mis.add_argument("--gap", type=int, default=22, help="Gap amino acids")
    p_mis.add_argument("--merge", type=int, default=1, help="Merge residues")
    p_mis.add_argument("--min-len", type=int, default=8, help="Min sequence length")
    p_design = subparsers.add_parser("design", help="Run RFdiffusion loop generation")
    p_design.add_argument("--pdb", required=True, help="PDB file path")
    p_design.add_argument("--chain", required=True, help="Primary chain ID")
    p_design.add_argument("--mis-ranges", required=True, help="Comma-separated ranges, e.g. '1127-1177,1197-1237'")
    p_design.add_argument("--iterations", type=int, default=25, help="RFdiffusion iterations")
    p_design.add_argument("--designs", type=int, default=4, help="Designs per offset")
    p_design.add_argument("--offset-range", type=int, default=12, help="Offset range")
    p_viz = subparsers.add_parser("viz", help="Generate and optionally open HTML 3D viewer")
    p_viz.add_argument("--pdb", required=True, help="PDB file path")
    p_viz.add_argument("--chain", default="A", help="Chain ID")
    p_viz.add_argument("--no-browser", action="store_true", help="Do not open browser")
    p_run = subparsers.add_parser("run", help="Run the full MIS design pipeline end-to-end")
    p_run.add_argument("--pdb-id", required=True, help="PDB identifier (e.g. 7OH0)")
    p_run.add_argument("--chain", required=True, help="Primary chain ID")
    p_run.add_argument("--reuse", action="store_true", help="Reuse existing downloaded PDB")
    p_run.add_argument("--no-browser", action="store_true", help="Do not open browser")
    return parser


def main():
    """Main entry point for the mis-design CLI."""
    parser = _build_parser()
    args = parser.parse_args()
    if args.command is None:
        config = _build_config(args)
        InteractiveCLI(config=config).run()
        return
    config = _build_config(args)
    dispatch = {"download": _cmd_download, "mis": _cmd_mis, "design": _cmd_design, "viz": _cmd_viz, "run": _cmd_run}
    handler = dispatch.get(args.command)
    if handler:
        handler(args, config)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
