#!/usr/bin/env python3
"""08 - Candidate prioritization.

Applies the pan-essential penalty and the authoritative ARID1A tier rules to a
statistics table.

Usage:
    python scripts/08_candidate_prioritization.py --input results/lineage_adjusted_results_fdr.tsv --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io, prioritization  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, help="Statistics table with dependency_delta, welch_fdr, lineage_adjusted_*")
    ap.add_argument("--output-dir", default="results")
    ap.add_argument("--common-essential", default="", help="Optional common-essential gene list file")
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(Path(args.input), sep="\t")
    if args.common_essential:
        ce = pd.read_csv(args.common_essential)
        gene_col = next(c for c in ["gene", "Gene", "symbol"] if c in ce.columns)
        df["is_common_essential"] = df["gene"].isin(set(ce[gene_col]))
    else:
        df["is_common_essential"] = False
    if "dependency_shift_score" not in df.columns:
        df["dependency_shift_score"] = df.get("dependency_delta", 0).abs()
    df["penalized_score"] = prioritization.pan_essential_penalized_score(df["dependency_shift_score"], df["is_common_essential"])
    tiered = prioritization.assign_arid1a_tiers(df)
    tiered.to_csv(out_dir / "candidate_prioritization.tsv", sep="\t", index=False)
    print(tiered["final_priority"].value_counts().to_string())


if __name__ == "__main__":
    main()
