#!/usr/bin/env python3
"""01 - Prepare DepMap data.

Harmonizes the four core DepMap files (gene effect, model metadata, mutations,
and optional expression/CNV/common-essential files) into analysis-ready
inventories. No full matrices are copied; only small summary tables are
written.

Usage:
    python scripts/01_prepare_depmap_data.py --input-dir <depmap_dir> --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", required=True, help="Directory containing DepMap CSV files")
    ap.add_argument("--output-dir", default="results", help="Output directory (default: results)")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    files = {
        "gene_effect": depmap_io.locate_file(in_dir, ["CRISPRGeneEffect.csv", "CRISPRGeneDependency.csv"]),
        "model": depmap_io.locate_file(in_dir, ["Model.csv", "model_info.csv"]),
        "mutations": depmap_io.locate_file(in_dir, ["OmicsSomaticMutations.csv", "mutations.csv"]),
        "expression": depmap_io.locate_file(in_dir, ["OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv"]),
        "copy_number": depmap_io.locate_file(in_dir, ["OmicsCNGeneMC_WES.csv"]),
        "common_essential": depmap_io.locate_file(in_dir, ["CRISPRInferredCommonEssentials.csv"]),
    }
    missing = [k for k, v in files.items() if v is None]
    if missing:
        print("WARNING: missing files:", ", ".join(missing))

    summary_rows = []
    n_models = n_genes = None
    if files["model"]:
        meta = depmap_io.load_model_metadata(files["model"])
        n_models = len(meta)
        meta.to_csv(out_dir / "harmonized_model_metadata.tsv", sep="\t", index=False)
    if files["gene_effect"]:
        header = depmap_io.read_header(files["gene_effect"])
        n_genes = len(header) - 1
    for key, path in files.items():
        if path:
            summary_rows.append(
                {
                    "dataset": key,
                    "local_file": path.name,
                    "size_bytes": path.stat().st_size,
                    "present": "yes",
                }
            )
        else:
            summary_rows.append({"dataset": key, "local_file": "", "size_bytes": "", "present": "no"})
    depmap_io.write_tsv(out_dir / "depmap_data_inventory.tsv", summary_rows)

    print(f"models: {n_models}, dependency genes: {n_genes}")
    print(f"inventory written to {out_dir / 'depmap_data_inventory.tsv'}")


if __name__ == "__main__":
    main()
