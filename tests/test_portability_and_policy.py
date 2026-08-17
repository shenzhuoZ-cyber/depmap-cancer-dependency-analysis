"""Repository-level policy tests: portability, size, security, consistency."""

from __future__ import annotations

import csv
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

TEXT_SUFFIXES = {".py", ".md", ".tsv", ".csv", ".yaml", ".yml", ".txt", ".cff"}
TEXT_NAMES = {"LICENSE", "requirements.txt", ".gitignore"}


def public_files():
    for p in ROOT.rglob("*"):
        if p.is_file() and ".git" not in p.parts and "__pycache__" not in p.parts:
            if p.suffix.lower() in TEXT_SUFFIXES or p.name in TEXT_NAMES:
                yield p


def test_no_machine_specific_paths_anywhere() -> None:
    bs = chr(92)
    sl = chr(47)
    drive = re.escape("[A-Za-z]:" + bs)
    users = re.escape(bs + "Users" + bs)
    home = re.escape(bs + "home" + bs)
    home_slash = re.escape(sl + "home" + sl)
    pat = re.compile(drive + "|" + users + "|" + home + "|" + home_slash)
    for p in public_files():
        text = p.read_text(encoding="utf-8", errors="replace")
        for i, line in enumerate(text.splitlines(), 1):
            assert not pat.search(line), f"machine path in {p.relative_to(ROOT)} line {i}: {line}"


def test_no_large_files() -> None:
    for p in ROOT.rglob("*"):
        if p.is_file() and p.stat().st_size > 1_000_000:
            raise AssertionError(f"large file retained: {p.relative_to(ROOT)} ({p.stat().st_size} bytes)")


def test_no_credentials() -> None:
    pats = [
        re.compile(r"sk-[A-Za-z0-9]{16,}"),
        re.compile(r"AKIA[0-9A-Z]{16}"),
        re.compile(r"BEGIN (RSA |OPENSSH |EC )?PRIVATE KEY"),
        re.compile(r"(password|passwd|api[_-]?key|secret)\s*[:=]\s*\S+", re.I),
    ]
    for p in public_files():
        text = p.read_text(encoding="utf-8", errors="replace")
        for pat in pats:
            assert not pat.search(text), f"credential pattern in {p.relative_to(ROOT)}"


def test_required_result_tables_exist_and_have_headers() -> None:
    required = {
        "results/cohort_definition_summary.tsv": ["cohort", "group", "n"],
        "results/key_statistics.tsv": ["metric", "value", "unit", "description", "source_stage"],
        "results/representative_dependencies.tsv": ["genotype", "dependency_gene", "fdr", "status"],
        "results/candidate_summary.tsv": ["framework", "tier", "n_genes"],
        "results/robustness_summary.tsv": ["signal", "conclusion"],
        "results/result_provenance.tsv": ["result_id", "reported_value", "unit", "source_file"],
    }
    for rel, headers in required.items():
        p = ROOT / rel
        assert p.exists(), f"missing {rel}"
        with p.open(encoding="utf-8") as fh:
            row = next(csv.DictReader(fh, delimiter="\t"))
        for h in headers:
            assert h in row, f"{rel} missing column {h}"


def test_result_provenance_covers_key_statistics() -> None:
    ks = list(csv.DictReader((ROOT / "results/key_statistics.tsv").open(encoding="utf-8"), delimiter="\t"))
    prov = list(csv.DictReader((ROOT / "results/result_provenance.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert len(prov) >= len(ks)
    prov_values = {r["reported_value"] for r in prov}
    for r in ks:
        assert r["value"] in prov_values or any(r["value"] in pv for pv in prov_values), f"no provenance for {r['metric']}={r['value']}"


def test_figures_referenced_exist() -> None:
    figures = {p.name for p in (ROOT / "figures").glob("*.png")}
    for p in [ROOT / "README.md", *sorted((ROOT / "docs").glob("*.md"))]:
        text = p.read_text(encoding="utf-8")
        for m in re.finditer(r"figures/([\w\-\.]+\.png)", text):
            assert m.group(1) in figures, f"{p.name} references missing figure {m.group(1)}"


def test_readme_numbers_traceable() -> None:
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    checks = [
        "1.17e-09", "6.56e-29", "-0.2494", "12/12", "0/4,851", "195,787",
        "1.0553", "0.2661", "0.3239", "13", "431",
    ]
    tables = []
    for rel in ["results/key_statistics.tsv", "results/representative_dependencies.tsv", "results/robustness_summary.tsv", "results/candidate_summary.tsv"]:
        tables.append((ROOT / rel).read_text(encoding="utf-8"))
    blob = readme + "\n" + "\n".join(tables)
    for c in checks:
        assert c in blob, f"README number {c} not found in README or result tables"


def test_scripts_parse() -> None:
    import ast
    for p in sorted((ROOT / "scripts").glob("*.py")):
        ast.parse(p.read_text(encoding="utf-8"), filename=str(p))


def test_analysis_frameworks_document_exists() -> None:
    p = ROOT / "docs" / "analysis_frameworks.md"
    assert p.exists()
    text = p.read_text(encoding="utf-8")
    for heading in ["A. General genotype-associated dependency framework", "B. Focused ARID1A-loss case study", "C. Independent, historical, or superseded frameworks"]:
        assert heading in text


def test_result_class_labels_present() -> None:
    import csv
    for rel in ["results/representative_dependencies.tsv", "results/robustness_summary.tsv"]:
        with (ROOT / rel).open(encoding="utf-8") as fh:
            row = next(csv.DictReader(fh, delimiter="\t"))
        assert "result_class" in row, f"{rel} missing result_class column"
        assert row["result_class"] in {
            "PRIMARY", "SENSITIVITY", "POSITIVE_CONTROL", "NEGATIVE_CONTROL",
            "CASE_STUDY", "INDEPENDENT_VALIDATION", "HISTORICAL_SUPERSEDED",
        }
    with (ROOT / "results/robustness_summary.tsv").open(encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert "coverage_notes" in row


def test_no_absolute_paths_in_audit_tables() -> None:
    bs = chr(92)
    pat = re.compile("[A-Za-z]:" + re.escape(bs))
    for rel in ["audit/full_file_inventory.tsv", "audit/source_project_discovery.tsv", "audit/source_to_public_mapping.tsv"]:
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert not pat.search(text), f"machine path remaining in {rel}"
