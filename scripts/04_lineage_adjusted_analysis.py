#!/usr/bin/env python3
"""04 - Lineage-adjusted analysis.

Fits dependency ~ genotype + lineage (HC3 robust SE) per gene and computes
lineage-stratified consistency. Designed for a binary genotype (e.g., ARID1A
loss vs WT) but accepts any genotype column.

Usage:
    python scripts/04_lineage_adjusted_analysis.py --input-dir <depmap_dir> --output-dir results \
        --status results/ARID1A_status_table.tsv --status-gene ARID1A --genes ARID1B,BRD2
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
    ap.add_argument("--status", required=True, help="Status table (cell_line_id, ARID1A_status or status)")
    ap.add_argument("--status-gene", default="ARID1A")
    ap.add_argument("--genes", default="", help="Comma-separated gene subset (default: all found)")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    status = pd.read_csv(Path(args.status), sep="\t")
    status = status.rename(columns={status.columns[0]: "cell_line_id"})
    status_col = next(c for c in ["ARID1A_status", "status"] if c in status.columns)
    status = status[status[status_col].isin(["loss", "WT"])].copy()
    status["genotype"] = (status[status_col] == "loss").astype(int)

    meta_path = depmap_io.locate_file(in_dir, ["Model.csv"])
    meta = depmap_io.load_model_metadata(meta_path) if meta_path else pd.DataFrame(columns=["cell_line_id", "lineage"])
    effect_path = depmap_io.locate_file(in_dir, ["CRISPRGeneEffect.csv", "CRISPRGeneDependency.csv"])
    if effect_path is None:
        raise SystemExit("No gene-effect matrix found")
    header = depmap_io.read_header(effect_path)
    genes = [g for g in (args.genes.split(",") if args.genes else []) if g]
    if not genes:
        genes = [depmap_io.normalize_gene_column(c) for c in header[1:]]
    effect = depmap_io.load_gene_effect(effect_path, genes)

    data = status.merge(meta, on="cell_line_id", how="left").merge(effect, on="cell_line_id", how="inner")
    data["lineage"] = data.get("lineage", pd.Series("", index=data.index)).fillna("missing_lineage")
    rows = []
    for gene in genes:
        row = statistics.lineage_adjusted_ols(data, "genotype", "lineage", gene)
        row["gene"] = gene
        rows.append(row)
    out = pd.DataFrame(rows)
    out["lineage_adjusted_fdr"] = statistics.bh_fdr(out.get("lineage_adjusted_p"))
    out.to_csv(out_dir / "lineage_adjusted_results.tsv", sep="\t", index=False)

    consistency = data.groupby("gene").apply(
        lambda g: pd.Series(statistics.lineage_consistency(g, "genotype", "lineage", g.columns[-1]))
    ).reset_index()
    consistency.to_csv(out_dir / "lineage_consistency_summary.tsv", sep="\t", index=False)
    print(f"wrote lineage-adjusted results for {len(out)} genes; cohort n = {len(data)}")


if __name__ == "__main__":
    main()
