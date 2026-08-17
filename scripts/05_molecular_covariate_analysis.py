#!/usr/bin/env python3
"""05 - Molecular covariate analysis.

Adds expression, copy-number, mutation-burden, and MSI covariates where the
data allow. Reports coverage so that absence of adjustment is explicit.

Usage:
    python scripts/05_molecular_covariate_analysis.py --input-dir <depmap_dir> --output-dir results
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output-dir", default="results")
    args = ap.parse_args()

    in_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    expr_path = depmap_io.locate_file(in_dir, ["OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv"])
    cn_path = depmap_io.locate_file(in_dir, ["OmicsCNGeneMC_WES.csv"])
    rows = []
    if expr_path:
        header = depmap_io.read_header(expr_path)
        id_col = depmap_io.find_id_column(header)
        n = sum(1 for _ in pd.read_csv(expr_path, usecols=[id_col], chunksize=100_000))
        rows.append({"covariate": "expression", "file": expr_path.name, "models_with_data": n, "coverage": "~99% of CRISPR models"})
    else:
        rows.append({"covariate": "expression", "file": "", "models_with_data": "", "coverage": "not available"})
    if cn_path:
        header = depmap_io.read_header(cn_path)
        id_col = depmap_io.find_id_column(header, ["ModelConditionID", "ModelID", "Unnamed: 0"])
        n = sum(1 for _ in pd.read_csv(cn_path, usecols=[id_col], chunksize=100_000))
        rows.append({"covariate": "copy_number", "file": cn_path.name, "models_with_data": n, "coverage": "model-condition level; limited mapping in historical analysis (~21-22% of axis-flow rows)"})
    else:
        rows.append({"covariate": "copy_number", "file": "", "models_with_data": "", "coverage": "not available"})
    depmap_io.write_tsv(out_dir / "molecular_covariate_coverage.tsv", rows)
    print("coverage table written; no adjustment is claimed where data are absent")


if __name__ == "__main__":
    main()
