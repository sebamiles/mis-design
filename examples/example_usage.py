"""Example usage of the MIS Design pipeline API."""

from pathlib import Path
from mis_design.core.mis_finder import run_mis_pipeline
from mis_design.core.close_mis import run_close_mis_sequential
from mis_design.core.pdb_fetch import download_pdb
from mis_design.core.viz import build_ngl_viewer_html


def main():
    pdb_id = "7OH0"
    chain_id = "A"

    # 1. Download PDB
    print(f"Downloading {pdb_id}...")
    project_dir = Path(".") / pdb_id
    project_dir.mkdir(exist_ok=True)
    pdb_file, fmt = download_pdb(pdb_id, project_dir)
    print(f"  Downloaded (format: {fmt})")

    # 2. Run MIS detection (sequential order)
    print("Running MIS detection...")
    result = run_mis_pipeline(
        str(pdb_file),
        chain_id=chain_id,
        distance_from_interacting_chain=18,
        gap_amino_acids=22,
        aminoacids_to_merge=5,
        min_sequence_length=8,
        minimize_distance=True,
    )
    print(f"  Segments: {result['final_sequences']}")

    # 3. Generate 3D viewer of MIS segments
    print("Generating MIS viewer...")
    pdb_content = pdb_file.read_text()
    seqs = [(s[0], s[-1]) for s in result["optimized_sequences"]]
    html = build_ngl_viewer_html(
        pdb_content,
        chain_id=chain_id,
        mis_sequences=seqs,
        title=f"MIS Analysis — {pdb_id}",
    )
    (project_dir / "mis_viewer.html").write_text(html, encoding="utf-8")
    print("  Saved mis_viewer.html")

    # 4. (Optional) Run RFdiffusion sequential closure
    # designs, loops = run_close_mis_sequential(
    #     pdb_file=pdb_file,
    #     chain_id=chain_id,
    #     optimized_sequences=result["optimized_sequences"],
    #     final_sequences=result["final_sequences"],
    #     num_sections=result["num_sections"],
    #     rfdiffusion_path="/mnt/q/RFdiffusion",
    #     iterations=25,
    #     num_designs=4,
    #     offset_range=12,
    # )


if __name__ == "__main__":
    main()
