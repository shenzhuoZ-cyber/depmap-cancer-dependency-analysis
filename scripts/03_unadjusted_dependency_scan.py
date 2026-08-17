#!/usr/bin/env python3
"""03 - Unadjusted dependency scan (MUT vs WT).

For each tested anchor feature and each dependency gene, computes Welch t,
Mann-Whitney U, Cohen's d, and the dependency shift. Anchors with fewer than
--min-mut models are skipped. Use --max-anchors / --genes for lightweight runs.

Usage:
    python scripts/03_unadjusted_dependency_scan.py --input-dir <depmap_dir> --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io, statistics  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output-dir", default="results")
    ap.add_argument("--anchors", default="results/anchor_feature_counts.tsv", help="Anchor counts from script 02")
    ap.add_argument("--min-mut", type=int, default=5)
    ap.add_argument("--max-anchors", type=int, default=0, help="0 = all tested anchors")
    ap.add_argument("--genes", default="", help="Optional comma-separated gene subset")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    effect_path = depmap_io.locate_file(in_dir, ["CRISPRGeneEffect.csv", "CRISPRGeneDependency.csv"])
    if effect_path is None:
        raise SystemExit("No gene-effect matrix found")
    header = depmap_io.read_header(effect_path)
    genes = [g for g in (args.genes.split(",") if args.genes else []) if g]
    if not genes:
        genes = [depmap_io.normalize_gene_column(c) for c in header[1:]]

    anchors = pd.read_csv(Path(args.anchors), sep="\t")
    tested = anchors[anchors["n_mutated"] >= args.min_mut]
    if args.max_anchors:
        tested = tested.head(args.max_anchors)
    print(f"testing {len(tested)} anchors x {len(genes)} genes")

    effect = depmap_io.load_gene_effect(effect_path, genes)
    anchor_matrix = pd.read_csv(in_dir / "mutation_anchor_table_strict.tsv", sep="\t", usecols=["sample_id", "anchor_feature"])
    anchor_matrix = anchor_matrix[anchor_matrix["anchor_feature"].isin(tested["anchor_feature"])]
    model_ids = effect["cell_line_id"].tolist()

    rows = []
    for feature in tested["anchor_feature"]:
        mut_ids = set(anchor_matrix.loc[anchor_matrix["anchor_feature"] == feature, "sample_id"])
        wt_ids = [m for m in model_ids if m not in mut_ids]
        for gene in genes:
            mut = effect.loc[effect["cell_line_id"].isin(mut_ids), gene]
            wt = effect.loc[effect["cell_line_id"].isin(wt_ids), gene]
            row = statistics.welch_and_mannwhitney(mut, wt)
            row.update({"anchor_feature": feature, "dependency_gene": gene})
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(out_dir / "unadjusted_dependency_scan.tsv", sep="\t", index=False)
    print(f"wrote {len(out)} rows to {out_dir / 'unadjusted_dependency_scan.tsv'}")


if __name__ == "__main__":
    main()
