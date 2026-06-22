# MIS Design

Automated identification and design of Minimal Interface Sequences (MIS) for
protein binder engineering with RFdiffusion.

Given a target PDB structure and a chain of interest, the pipeline
(1) detects interface residues contacting other chains,
(2) groups them into contiguous segments,
(3) optimizes segment boundaries to minimize inter-segment distances,
(4) generates connecting protein loops with RFdiffusion, and
(5) scores designs by pLDDT using ProteinMPNN and AlphaFold2.

An interactive command-line interface guides the user through each step with
per-stage settings, two-track MIS evaluation (sequential versus
distance-minimized ordering), and a 3Dmol.js viewer for immediate visual
inspection.

## Installation

```bash
git clone https://github.com/your-org/mis-design.git
cd mis-design
pip install -e .
```

Or use the setup scripts:

```bash
# Linux / WSL2
bash setup.sh

# Windows
setup.bat
```

### External dependencies

MIS Design orchestrates the following tools as subprocesses.  Each must be
installed separately and their paths provided in the configuration.

| Tool | Version | Purpose |
|------|---------|---------|
| [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) | latest | Backbone generation for loop closure |
| [ColabDesign](https://github.com/sokrypton/ColabDesign) | latest | ProteinMPNN + AlphaFold2 scoring |
| AlphaFold2 params | — | Required by ColabDesign for pLDDT scoring |

## Quick start

```bash
mis-design
```

This launches the interactive CLI.  The four-step pipeline is:

1. **PDB Input** — download from RCSB, upload a local file, or reuse a
   previously downloaded structure.  Select the primary chain (where MIS are
   found) and interacting chains.

2. **MIS Selection** — the automatic detector identifies interface
   residues within 18 A of other chains, groups them into segments (max gap
   22 residues, min length 8), and presents two ordering strategies
   (sequential by residue number and distance-minimized).  Both tracks
   undergo boundary optimization and the user selects one to proceed.

3. **RFdiffusion Design** — loops connecting the MIS segments are
   generated sequentially, starting with the closest gap.  Each gap is
   independently optimized over 12 loop-length offsets.  A test mode
   (25 iterations) provides rapid feedback; full runs use 200 iterations.
   ProteinMPNN redesigns loop sequences and AlphaFold2 scores them by
   pLDDT.

4. **Save & Finish** — view a summary, browse the top 5 ranked designs,
   inspect the scaffold in 3D (with MIS segments coloured and designed
   loops shown in orange), and save the best PDB.

### Batch mode

Each step can also be invoked non-interactively:

```bash
mis-design download 7OH0
mis-design mis --pdb 7OH0.pdb --chain A
mis-design design --pdb 7OH0.pdb --chain A --mis-ranges "1127-1177,1197-1237,1266-1315"
mis-design viz --pdb design.pdb --no-browser
mis-design run --pdb-id 7OH0 --chain A
```

## Configuration

Defaults can be overridden with a YAML or JSON file:

```yaml
# config.yaml
mis:
  distance_from_interacting_chain: 15
  gap_amino_acids: 7
  min_sequence_length: 6
  aminoacids_to_merge: 5
rfdiffusion:
  iterations: 50
  num_designs: 8
  offset_range: 20
```

```bash
mis-design --config config.yaml
```

### Default parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `distance_from_interacting_chain` | 18 A | Threshold for interface residue detection |
| `gap_amino_acids` | 22 | Maximum gap between consecutive interface residues in a segment |
| `min_sequence_length` | 8 | Minimum residues per detected segment |
| `aminoacids_to_merge` | 5 | Residues the optimizer may add or remove per junction per iteration |
| `iterations` | 25 (test) / 200 (full) | RFdiffusion denoising steps |
| `num_designs` | 4 | Designs per offset |
| `offset_range` | 12 | Number of loop-length variants evaluated |

### API usage

The pipeline can also be used programmatically:

```python
from mis_design.core.mis_finder import run_mis_pipeline
from mis_design.core.close_mis import run_close_mis_sequential

# Detect interface segments
result = run_mis_pipeline(
    "7OH0.pdb",
    chain_id="A",
    distance_from_interacting_chain=18,
    gap_amino_acids=22,
    min_sequence_length=8,
    aminoacids_to_merge=5,
    minimize_distance=True,
)

# Design connecting loops
designs, loops = run_close_mis_sequential(
    pdb_file=Path("7OH0.pdb"),
    chain_id="A",
    optimized_sequences=result["optimized_sequences"],
    final_sequences=result["final_sequences"],
    num_sections=result["num_sections"],
    rfdiffusion_path="/mnt/q/RFdiffusion",
    iterations=200,
    num_designs=4,
    offset_range=12,
)
```

## Dependencies

- Python >= 3.9
- Biopython
- NumPy, SciPy, Pandas
- PyYAML
- Rich (terminal UI)
- tqdm (progress bars)
- 3Dmol.js (served via CDN for 3D visualization)

## Citation

If you use MIS Design in your work, please cite the repository.  A manuscript
is in preparation.

## License

MIT — see [LICENSE](LICENSE).
