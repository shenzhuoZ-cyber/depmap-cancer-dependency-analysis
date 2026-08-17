#!/usr/bin/env python3
"""02 - Define genotype cohorts.

Builds mutation anchors (known hotspots, LOF, functional damaging candidates)
with the five-layer strict filter and assigns ARID1A loss/WT/ambiguous/missing
status when requested.

Usage:
    python scripts/02_define_genotype_cohorts.py --input-dir <depmap_dir> --output-dir results
    python scripts/02_define_genotype_cohorts.py --input-dir <depmap_dir> --output-dir results --status-gene ARID1A
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import cohort, depmap_io  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output-dir", default="results")
    ap.add_argument("--status-gene", default="", help="Optionally assign loss/WT status for one gene (e.g., ARID1A)")
    ap.add_argument("--chunksize", type=int, default=200_000)
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    mut_path = depmap_io.locate_file(in_dir, ["OmicsSomaticMutations.csv", "mutations.csv"])
    if mut_path is None:
        raise SystemExit("No mutation file found in input-dir")

    id_col = "ModelID" if "ModelID" in depmap_io.read_header(mut_path) else depmap_io.find_id_column(depmap_io.read_header(mut_path))
    gene_col = next((c for c in ["HugoSymbol", "gene", "Gene"] if c in depmap_io.read_header(mut_path)), "gene")
    chunks = pd.read_csv(mut_path, chunksize=args.chunksize, low_memory=False)
    filtered = []
    for chunk in chunks:
        chunk = chunk.rename(columns={gene_col: "gene"})
        if id_col not in chunk.columns:
            chunk = chunk.rename(columns={chunk.columns[0]: id_col})
        chunk = chunk.rename(columns={id_col: "sample_id"})
        f = cohort.five_layer_filter(chunk)
        f = f[f["pass_all_five_layers"]]
        filtered.append(cohort.build_anchor_features(f))
    if not filtered:
        raise SystemExit("No variants passed the five-layer filter")
    anchors = pd.concat(filtered, ignore_index=True)
    anchors.to_csv(out_dir / "mutation_anchor_table_strict.tsv", sep="\t", index=False)

    counts = (
        anchors.groupby("anchor_feature")["sample_id"]
        .nunique()
        .rename("n_mutated")
        .sort_values(ascending=False)
        .reset_index()
    )
    counts.to_csv(out_dir / "anchor_feature_counts.tsv", sep="\t", index=False)

    cohort_rows = []
    if args.status_gene:
        model_path = depmap_io.locate_file(in_dir, ["Model.csv"])
        model_ids = None
        if model_path:
            model_ids = depmap_io.load_model_metadata(model_path)["cell_line_id"].tolist()
        full = pd.read_csv(mut_path, usecols=[id_col, gene_col], low_memory=False)
        status = cohort.assign_arid1a_status(full.rename(columns={id_col: "ModelID"}), model_ids=model_ids, gene=args.status_gene)
        status.to_csv(out_dir / f"{args.status_gene}_status_table.tsv", sep="\t", index=False)
        for group, n in status["ARID1A_status"].value_counts().items():
            cohort_rows.append({"cohort": f"{args.status_gene} status", "group": group, "n": int(n)})

    for _, r in counts.head(20).iterrows():
        cohort_rows.append({"cohort": "anchor features", "group": r["anchor_feature"], "n": int(r["n_mutated"])})
    depmap_io.write_tsv(out_dir / "cohort_definition_summary.tsv", cohort_rows)
    print(f"strict anchor variants: {len(anchors)}; anchor features: {counts.shape[0]}")


if __name__ == "__main__":
    main()
