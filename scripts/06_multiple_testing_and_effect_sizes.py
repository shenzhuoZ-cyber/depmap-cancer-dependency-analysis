#!/usr/bin/env python3
"""06 - Multiple-testing correction and effect sizes.

Applies BH-FDR within each stage to unadjusted, Mann-Whitney, and
lineage-adjusted p-values, and assembles effect sizes with sign conventions.

Usage:
    python scripts/06_multiple_testing_and_effect_sizes.py --input-dir <depmap_dir> --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import statistics  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", default="results", help="Directory with scan outputs (default: results)")
    ap.add_argument("--output-dir", default="results")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    unadj = in_dir / "unadjusted_dependency_scan.tsv"
    if unadj.exists():
        df = pd.read_csv(unadj, sep="\t")
        df["welch_fdr"] = statistics.bh_fdr(df.get("welch_p"))
        df["mannwhitney_fdr"] = statistics.bh_fdr(df.get("mannwhitney_p"))
        df = df.sort_values(["welch_p"], na_position="last")
        df.to_csv(out_dir / "multiple_testing_and_effect_sizes.tsv", sep="\t", index=False)
        print(f"FDR applied to {len(df)} comparisons")

    adj = in_dir / "lineage_adjusted_results.tsv"
    if adj.exists():
        df = pd.read_csv(adj, sep="\t")
        df["lineage_adjusted_fdr"] = statistics.bh_fdr(df.get("lineage_adjusted_p"))
        df.to_csv(out_dir / "lineage_adjusted_results_fdr.tsv", sep="\t", index=False)
        print(f"lineage-adjusted FDR applied to {len(df)} genes")


if __name__ == "__main__":
    main()
