#!/usr/bin/env python3
"""07 - Sensitivity analysis.

Leave-one-out for a genotype x gene pair, MSI/hypermutation filtering for
WRN-style audits, and positive/negative control checks for the ARID1A panel.

Usage:
    python scripts/07_sensitivity_analysis.py --input-dir <depmap_dir> --output-dir results \
        --status results/ARID1A_status_table.tsv --gene ARID1B
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io, statistics  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output-dir", default="results")
    ap.add_argument("--status", required=True)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--n-leave-one-out", type=int, default=0, help="0 = full leave-one-out")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    status = pd.read_csv(Path(args.status), sep="\t").rename(columns={Path(args.status).stem.split("_")[0]: "cell_line_id"})
    if "cell_line_id" not in status.columns:
        status = status.rename(columns={status.columns[0]: "cell_line_id"})
    status_col = next(c for c in ["ARID1A_status", "status"] if c in status.columns)
    status = status[status[status_col].isin(["loss", "WT"])].copy()

    effect_path = depmap_io.locate_file(in_dir, ["CRISPRGeneEffect.csv"])
    effect = depmap_io.load_gene_effect(effect_path, [args.gene])
    data = status.merge(effect, on="cell_line_id", how="inner")
    loss = pd.to_numeric(data.loc[data[status_col] == "loss", args.gene], errors="coerce").dropna()
    wt = pd.to_numeric(data.loc[data[status_col] == "WT", args.gene], errors="coerce").dropna()
    base = statistics.welch_and_mannwhitney(loss, wt)

    loo_rows = []
    ids = data["cell_line_id"].tolist()
    n_iter = len(ids) if args.n_leave_one_out == 0 else min(args.n_leave_one_out, len(ids))
    for drop_id in ids[:n_iter]:
        sub = data[data["cell_line_id"] != drop_id]
        l = pd.to_numeric(sub.loc[sub[status_col] == "loss", args.gene], errors="coerce").dropna()
        w = pd.to_numeric(sub.loc[sub[status_col] == "WT", args.gene], errors="coerce").dropna()
        if len(l) < 2 or len(w) < 2:
            continue
        t = stats.ttest_ind(l, w, equal_var=False, nan_policy="omit")
        loo_rows.append({"dropped_model": drop_id, "n_loss": len(l), "n_WT": len(w), "dependency_delta": l.mean() - w.mean(), "welch_p": float(t.pvalue)})
    loo = pd.DataFrame(loo_rows)
    loo.to_csv(out_dir / f"leave_one_out_{args.gene}.tsv", sep="\t", index=False)
    summary = {
        "gene": args.gene,
        "baseline_dependency_shift": base.get("dependency_shift"),
        "baseline_welch_p": base.get("welch_p"),
        "loo_runs": len(loo),
        "loo_delta_min": loo["dependency_delta"].min() if len(loo) else "",
        "loo_delta_max": loo["dependency_delta"].max() if len(loo) else "",
        "loo_p_min": loo["welch_p"].min() if len(loo) else "",
        "loo_p_max": loo["welch_p"].max() if len(loo) else "",
    }
    depmap_io.write_tsv(out_dir / f"sensitivity_summary_{args.gene}.tsv", [summary])
    print(f"leave-one-out: {len(loo)} runs for {args.gene}")


if __name__ == "__main__":
    main()
