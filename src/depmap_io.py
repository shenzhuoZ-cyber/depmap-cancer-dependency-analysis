"""Portable input/output helpers for DepMap-style matrices."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Iterable

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def locate_file(input_dir: Path, candidates: Iterable[str]) -> Path | None:
    """Find the first existing file among candidate names in input_dir."""
    for name in candidates:
        p = input_dir / name
        if p.exists():
            return p
    return None


def resolve_input_dir(input_dir: str | Path | None) -> Path:
    if input_dir is None:
        return PROJECT_ROOT
    return Path(input_dir)


def normalize_gene_column(name: str) -> str:
    """Normalize a DepMap-style '<SYMBOL> (<ENTREZ>)' column to the symbol."""
    name = str(name).strip()
    m = re.match(r"^(.+?)\s*\(\d+\)$", name)
    if m:
        return m.group(1).strip().upper()
    return name.upper()


def find_id_column(columns: list[str], candidates: Iterable[str] | None = None) -> str:
    cands = list(candidates or ["ModelID", "DepMap_ID", "DepmapId", "DepMapID", "cell_line_id", "Unnamed: 0"])
    for c in cands:
        if c in columns:
            return c
    return columns[0]


def read_header(path: Path) -> list[str]:
    return list(pd.read_csv(path, nrows=0).columns)


def load_gene_effect(path: Path, requested_genes: Iterable[str] | None = None) -> pd.DataFrame:
    """Load a CRISPR gene-effect matrix; returns a DataFrame keyed by cell_line_id."""
    header = read_header(path)
    id_col = find_id_column(header)
    if requested_genes is None:
        usecols = header
    else:
        wanted = set(requested_genes)
        norm = {normalize_gene_column(c): c for c in header}
        usecols = [id_col] + [norm[g] for g in wanted if g in norm]
    df = pd.read_csv(path, usecols=usecols, low_memory=False)
    df = df.rename(columns={id_col: "cell_line_id"})
    df["cell_line_id"] = df["cell_line_id"].astype(str).str.strip()
    df.columns = [
        normalize_gene_column(c) if c != "cell_line_id" else c
        for c in df.columns
    ]
    return df


def load_model_metadata(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    id_col = find_id_column(df.columns.tolist(), ["ModelID", "DepMap_ID", "DepmapId"])
    lineage_col = next((c for c in ["OncotreeLineage", "lineage", "OncotreePrimaryDisease"] if c in df.columns), None)
    disease_col = next((c for c in ["OncotreePrimaryDisease", "PrimaryDisease"] if c in df.columns), None)
    out = pd.DataFrame({id_col: df[id_col].astype(str).str.strip()}).rename(columns={id_col: "cell_line_id"})
    if lineage_col:
        out["lineage"] = df[lineage_col].astype(str).replace("nan", "")
    if disease_col:
        out["primary_disease"] = df[disease_col].astype(str).replace("nan", "")
    return out


def write_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    cols = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if v is None else v) for k, v in r.items()})
