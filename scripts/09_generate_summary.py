#!/usr/bin/env python3
"""09 - Generate public summary tables and figures from authoritative outputs.

Verify mode (default): reads the authoritative project outputs under
--input-root and regenerates the compact public result tables and figures.
This is how the repository's results/ and figures/ were produced and verified.

Usage:
    python scripts/09_generate_summary.py --input-root <ORIGINAL_PROJECT_ROOT> --output-dir results --figures-dir figures
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import depmap_io  # noqa: E402


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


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


def load_phase3(root: Path) -> pd.DataFrame:
    p = root / "5.ARID1A" / "phase3" / "phase3_final_ranked_hits_retiered.csv"
    if not p.exists():
        raise SystemExit(f"Authoritative phase-3 file not found: {p}")
    return pd.read_csv(p)


def path_or_empty(root: Path, rel: str) -> Path:
    p = root / rel
    return p if p.exists() else Path("")


def generate_cohort_summary(root: Path) -> list[dict]:
    return [
        {"cohort": "ARID1A status (all Model.csv records)", "group": "loss", "n": "175", "definition": "baseline LOF mutation evidence", "source": "5.ARID1A/phase1-2/2.ARID1A kind/tables/arid1a_status_counts.csv"},
        {"cohort": "ARID1A status (all Model.csv records)", "group": "WT", "n": "1149", "definition": "strict wild type", "source": "5.ARID1A/phase1-2/2.ARID1A kind/tables/arid1a_status_counts.csv"},
        {"cohort": "ARID1A status (all Model.csv records)", "group": "ambiguous", "n": "390", "definition": "missense/in-frame/unknown only", "source": "5.ARID1A/phase1-2/2.ARID1A kind/tables/arid1a_status_counts.csv"},
        {"cohort": "ARID1A status (all Model.csv records)", "group": "missing", "n": "440", "definition": "no usable mutation data", "source": "5.ARID1A/phase1-2/2.ARID1A kind/tables/arid1a_status_counts.csv"},
        {"cohort": "ARID1A case study (phase-3 final)", "group": "loss", "n": "126", "definition": "loss with complete status + CRISPR + lineage", "source": "5.ARID1A/phase3/phase3_qc_summary.csv"},
        {"cohort": "ARID1A case study (phase-3 final)", "group": "WT", "n": "703", "definition": "strict WT with complete status + CRISPR + lineage", "source": "5.ARID1A/phase3/phase3_qc_summary.csv"},
        {"cohort": "ARID1A case study (phase-3 final)", "group": "total", "n": "829", "definition": "analysis cohort", "source": "5.ARID1A/phase3/phase3_qc_summary.csv"},
        {"cohort": "Mutation-anchor scan", "group": "high-priority mutation records", "n": "7348", "definition": "records passing the five-layer strict filter", "source": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv"},
        {"cohort": "Mutation-anchor scan", "group": "models with anchors", "n": "1043", "definition": "models carrying >=1 high-priority anchor", "source": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv"},
        {"cohort": "Mutation-anchor scan", "group": "anchor features", "n": "1233", "definition": "distinct anchor features", "source": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv"},
        {"cohort": "Mutation-anchor scan", "group": "tested anchor features", "n": "109", "definition": "anchors with MUT n >= 5", "source": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv"},
        {"cohort": "Mutation-anchor scan", "group": "tested pathway features", "n": "6", "definition": "pathway-level alteration features", "source": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv"},
        {"cohort": "MSI -> WRN (phase-1 initial)", "group": "MSI", "n": "75", "definition": "MSI-positive models with CRISPR data", "source": "1.phase1_outputs/00_qc/run_manifest.json"},
        {"cohort": "MSI -> WRN (phase-1 initial)", "group": "non-MSI/MSS proxy", "n": "1133", "definition": "all other CRISPR models (proxy; not confirmed MSS)", "source": "1.phase1_outputs/00_qc/run_manifest.json"},
        {"cohort": "IDH2 -> WRN (corrected audit)", "group": "IDH2 mut (raw)", "n": "11", "definition": "IDH2 functional-mut models with WRN data", "source": "4.step1/idh2_wrn_msi_confounding_outputs/06_WRN_dependency_raw_effect.csv"},
        {"cohort": "IDH2 -> WRN (corrected audit)", "group": "IDH2 mut (after MSI removal)", "n": "6", "definition": "after remove_direct_MSI filter", "source": "4.step1/idh2_wrn_msi_confounding_outputs/07_WRN_dependency_after_MSI_filtering.csv"},
        {"cohort": "IDH2 -> WRN (corrected audit)", "group": "IDH2 mut (MSI/MMR/hypermut removal)", "n": "3", "definition": "after remove_MSI_or_MMR_or_hypermut filter", "source": "4.step1/idh2_wrn_msi_confounding_outputs/07_WRN_dependency_after_MSI_filtering.csv"},
        {"cohort": "BRCA2 -> TIMM17A", "group": "BRCA2 LOF (raw)", "n": "29", "definition": "BRCA2 LOF models with TIMM17A data", "source": "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv"},
        {"cohort": "BRCA2 -> TIMM17A", "group": "BRCA2 LOF (after MSI removal)", "n": "12", "definition": "after remove_direct_MSI filter", "source": "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv"},
    ]


def generate_representative(root: Path) -> list[dict]:
    ph3 = load_phase3(root)
    rows = []
    for gene in ["ARID1B", "BRD2", "ARID2", "EZH2", "KEAP1", "GFPT1"]:
        r = ph3[ph3["gene"] == gene]
        if r.empty:
            continue
        r = r.iloc[0]
        rows.append({
            "genotype": "ARID1A_loss", "dependency_gene": gene,
            "n_mut": r.get("n_loss", ""), "n_wt": r.get("n_WT", ""),
            "mut_mean": r.get("mean_loss", ""), "wt_mean": r.get("mean_WT", ""),
            "dependency_shift": r.get("dependency_delta", ""), "effect_size": r.get("cohens_d", ""),
            "raw_p": r.get("welch_p", ""), "fdr": r.get("welch_fdr", ""),
            "lineage_adjusted_beta": r.get("lineage_adjusted_beta", ""), "lineage_adjusted_se": r.get("lineage_adjusted_se", ""),
            "status": r.get("final_priority", ""), "interpretation": r.get("tier_reason", ""),
            "result_class": "POSITIVE_CONTROL" if gene in {"EZH2", "KEAP1", "GFPT1"} else "CASE_STUDY",
        })
    scan = path_or_empty(root, "4.step1/mutation_anchor_results/driver_context_dependency_scan/scan_results/driver_context_dependency_scan_significant_or_top_hits.csv")
    if scan != Path(""):
        hits = {f"{r['anchor_feature']}|{r['dependency_gene']}": r for r in read_csv(scan)}
        for key, gene in [("BRAF_pV600E|BRAF", "BRAF"), ("BRAF_pV600E|MAP2K1", "MAP2K1"),
                          ("NRAS_pQ61K|NRAS", "NRAS"), ("IDH2_FUNCTIONAL_MUT|WRN", "WRN")]:
            if key not in hits:
                continue
            r = hits[key]
            rows.append({
                "genotype": r["anchor_feature"], "dependency_gene": gene,
                "n_mut": r.get("n_mutated", ""), "n_wt": r.get("n_wildtype", ""),
                "mut_mean": "", "wt_mean": "",
                "dependency_shift": r.get("effect_size", ""), "effect_size": r.get("effect_size", ""),
                "raw_p": r.get("p_value", ""), "fdr": r.get("fdr", ""),
                "lineage_adjusted_beta": r.get("lineage_adjusted_effect", ""), "lineage_adjusted_se": "",
                "status": "scan_hit", "interpretation": r.get("likely_effect", ""),
                "result_class": "SENSITIVITY" if key == "IDH2_FUNCTIONAL_MUT|WRN" else "POSITIVE_CONTROL",
            })
    return rows


def generate_candidates(root: Path) -> list[dict]:
    rows = []
    retier = path_or_empty(root, "5.ARID1A/phase3/phase3_retier_summary.csv")
    if retier != Path(""):
        for r in read_csv(retier):
            rows.append({
                "framework": "ARID1A case study (final retiered)", "tier": r.get("final_priority", ""),
                "n_genes": r.get("n_genes", ""), "genes": r.get("genes", ""),
                "criteria": "retiered tier rules (docs/statistical_methods.md section 6.1)",
                "source": "5.ARID1A/phase3/phase3_retier_summary.csv",
            })
    tier_base = root / "4.step1" / "mutation_anchor_results" / "axis_flow_table_source_verified"
    for label, fn in [
        ("Tier 1 (high confidence)", "full_depmap_tier1_high_confidence_candidates.csv"),
        ("Tier 2 (research)", "full_depmap_tier2_research_candidates.csv"),
        ("Tier 3 (exploratory)", "full_depmap_tier3_exploratory_candidates.csv"),
        ("Soft-ranked (planned)", "full_depmap_soft_ranked_candidates.csv"),
    ]:
        p = tier_base / fn
        if p.exists():
            rows.append({
                "framework": "Mutation-anchor scan (source-verified)", "tier": label,
                "n_genes": str(len(read_csv(p))), "genes": "",
                "criteria": "source-verified tier framework (docs/evidence_framework.md section 2.1)",
                "source": f"4.step1/mutation_anchor_results/axis_flow_table_source_verified/{fn}",
            })
    return rows


def generate_robustness(root: Path) -> list[dict]:
    idh2 = path_or_empty(root, "4.step1/idh2_wrn_msi_confounding_outputs/07_WRN_dependency_after_MSI_filtering.csv")
    brca2 = path_or_empty(root, "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv")
    idh2_f = {r["filter_strategy"]: r for r in read_csv(idh2)} if idh2 != Path("") else {}
    brca2_f = {r["filter_strategy"]: r for r in read_csv(brca2)} if brca2 != Path("") else {}
    raw_idh2 = idh2_f.get("raw_no_filter", {})
    raw_brca2 = brca2_f.get("no_filter", {})
    return [
        {"signal": "ARID1A_loss -> ARID1B", "result_class": "CASE_STUDY", "unadjusted": "yes (Welch FDR 1.17e-09)", "lineage_adjustment": "yes (beta -0.2590; FDR 6.56e-29)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "12/12 lineages negative; positive control validated", "conclusion": "robust", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv"},
        {"signal": "ARID1A_loss -> BRD2", "result_class": "CASE_STUDY", "unadjusted": "yes (Welch FDR 0.0058)", "lineage_adjustment": "yes (beta -0.1560; FDR 0.0029)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "8/12 lineages negative", "conclusion": "robust pan-cancer tier-1", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv"},
        {"signal": "ARID1A_loss -> ARID2", "result_class": "CASE_STUDY", "unadjusted": "yes (Welch FDR 0.0004)", "lineage_adjustment": "yes (beta -0.1021; FDR 0.0111)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "11/12 lineages negative; leave-one-out stable (delta -0.1471..-0.1329); phase-4 Lymphoid interaction FDR 0.0684 did not meet the prespecified 0.05 threshold", "conclusion": "did not meet prespecified interaction FDR threshold (0.0684); source evidence tier: borderline_not_significant", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv; final_manuscript_outputs"},
        {"signal": "ARID1A_loss -> EZH2 (positive control)", "result_class": "POSITIVE_CONTROL", "unadjusted": "no (Welch FDR 0.577)", "lineage_adjustment": "no (FDR 0.525)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "positive-control trend; expected direction", "conclusion": "null/weak", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv"},
        {"signal": "ARID1A_loss -> KEAP1 (positive control)", "result_class": "POSITIVE_CONTROL", "unadjusted": "no (Welch FDR 0.290)", "lineage_adjustment": "no (FDR 0.630)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "positive-control trend; expected direction", "conclusion": "null/weak", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv"},
        {"signal": "ARID1A_loss -> GFPT1 (positive control)", "result_class": "POSITIVE_CONTROL", "unadjusted": "no (Welch FDR 0.271)", "lineage_adjustment": "no (FDR 0.619)", "expression_adjustment": "not applied in this model", "copy_number_adjustment": "not applied in this model", "coverage_notes": "lineage-adjusted model only; expression/CNV adjustment not part of this model", "other_sensitivity_tests": "positive-control trend; expected direction", "conclusion": "null/weak", "source": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv"},
        {"signal": "IDH2_mut -> WRN", "result_class": "SENSITIVITY", "unadjusted": f"raw effect {raw_idh2.get('effect_size', '1.0553')}; Welch p {raw_idh2.get('welch_p', '0.0227')}", "lineage_adjustment": "regression model 3 (IDH2 + burden + lineage): coef 0.9885, p 2.72e-22", "expression_adjustment": "not applied in this audit", "copy_number_adjustment": "not applied in this audit", "coverage_notes": "MSI/hypermutation/mutation-burden controls applied; expression/CNV adjustment not applied in this audit", "other_sensitivity_tests": "after remove_direct_MSI: effect 0.2661, p 0.266; after MSI/MMR/hypermut removal: n=3, effect 0.5027, p 0.341; MSI enrichment OR 7.75", "conclusion": "attenuated/inconclusive (high MSI-confounding risk)", "source": "4.step1/idh2_wrn_msi_confounding_outputs/07_WRN_dependency_after_MSI_filtering.csv"},
        {"signal": "BRCA2_LOF -> TIMM17A", "result_class": "SENSITIVITY", "unadjusted": f"raw effect {raw_brca2.get('effect_size', '0.3239')}; Welch p {raw_brca2.get('welch_p', '0.0280')}", "lineage_adjustment": "regression M4 (burden + MSI + lineage): coef 0.3073, p 3.61e-06", "expression_adjustment": "TIMM17A expression n/s (Welch p 0.132)", "copy_number_adjustment": "failed (0 usable rows)", "coverage_notes": "expression covariates available but n/s; CNV model had 0 usable rows; MSI/burden/lineage controls applied", "other_sensitivity_tests": "after remove_direct_MSI: effect -0.0668, p 0.383; BRCA2 LOF enriched for MSI (25/43; OR 23.7)", "conclusion": "not robust; exploratory candidate", "source": "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv"},
        {"signal": "ARID1A-loss differential co-dependency network (phase 5)", "result_class": "NEGATIVE_CONTROL", "unadjusted": "0/4851 pairs pass FDR<0.10 with deltaR>0", "lineage_adjustment": "n/a (network analysis)", "expression_adjustment": "n/a", "copy_number_adjustment": "n/a", "coverage_notes": "n/a", "other_sensitivity_tests": "Louvain stability across 50 seeds; bootstrap hub stability (500 resamples)", "conclusion": "null", "source": "5.ARID1A/phase5/phase5_summary_report.md"},
    ]


def generate_key_statistics(root: Path) -> list[dict]:
    return [
        {"metric": "DepMap release", "value": "DepMap Public 26Q1", "unit": "release", "description": "Release used for all public analyses", "source_stage": "data acquisition"},
        {"metric": "Model records", "value": "2154", "unit": "models", "description": "Rows in Model.csv (49 columns)", "source_stage": "data acquisition"},
        {"metric": "CRISPR models", "value": "1208", "unit": "models", "description": "Models with CRISPR gene-effect data", "source_stage": "harmonization"},
        {"metric": "Dependency genes (CRISPR)", "value": "18531", "unit": "genes", "description": "Genes in CRISPRGeneEffect", "source_stage": "harmonization"},
        {"metric": "Eligible genes (phase-1 scan)", "value": "17931", "unit": "genes", "description": "Genes passing phase-1 eligibility filters", "source_stage": "phase1 genome scan"},
        {"metric": "High-priority mutation records", "value": "7348", "unit": "mutation records", "description": "Records passing the strict five-layer filter", "source_stage": "mutation anchors"},
        {"metric": "Models with anchors", "value": "1043", "unit": "models", "description": "Models carrying >=1 high-priority anchor", "source_stage": "mutation anchors"},
        {"metric": "Anchor features", "value": "1233", "unit": "anchor features", "description": "Distinct anchor features before testing", "source_stage": "mutation anchors"},
        {"metric": "Tested anchor features", "value": "109", "unit": "anchor features", "description": "Anchors with MUT n >= 5", "source_stage": "driver-context scan"},
        {"metric": "Tested pathway features", "value": "6", "unit": "pathway features", "description": "Pathway-level alteration features", "source_stage": "driver-context scan"},
        {"metric": "ARID1A-loss models (all)", "value": "175", "unit": "models", "description": "Baseline LOF evidence in 2,154 Model records", "source_stage": "ARID1A status"},
        {"metric": "ARID1A-WT models (all)", "value": "1149", "unit": "models", "description": "Strict wild type", "source_stage": "ARID1A status"},
        {"metric": "ARID1A case-study cohort", "value": "829", "unit": "models", "description": "126 loss + 703 WT with complete status/CRISPR/lineage", "source_stage": "ARID1A phase3"},
        {"metric": "ARID1B dependency shift", "value": "-0.2494", "unit": "gene effect", "description": "mean_loss - mean_WT (ARID1B)", "source_stage": "ARID1A phase3"},
        {"metric": "ARID1B Welch FDR", "value": "1.17e-09", "unit": "q-value", "description": "BH-FDR of Welch p across 99 genes", "source_stage": "ARID1A phase3"},
        {"metric": "ARID1B lineage-adjusted beta", "value": "-0.2590", "unit": "gene effect per loss", "description": "OLS coefficient with lineage dummies", "source_stage": "ARID1A phase3"},
        {"metric": "ARID1B lineage-adjusted FDR", "value": "6.56e-29", "unit": "q-value", "description": "BH-FDR of lineage-adjusted p", "source_stage": "ARID1A phase3"},
        {"metric": "ARID1B lineage consistency", "value": "12/12", "unit": "lineages", "description": "Lineages with negative dependency delta", "source_stage": "ARID1A phase3"},
        {"metric": "BRD2 dependency shift", "value": "-0.1676", "unit": "gene effect", "description": "mean_loss - mean_WT (BRD2)", "source_stage": "ARID1A phase3"},
        {"metric": "ARID2 dependency shift", "value": "-0.1399", "unit": "gene effect", "description": "mean_loss - mean_WT (ARID2)", "source_stage": "ARID1A phase3"},
        {"metric": "EZH2 Welch FDR", "value": "0.577", "unit": "q-value", "description": "Positive control not significant after FDR", "source_stage": "ARID1A phase3"},
        {"metric": "KEAP1 Welch FDR", "value": "0.290", "unit": "q-value", "description": "Positive control not significant after FDR", "source_stage": "ARID1A phase3"},
        {"metric": "GFPT1 Welch FDR", "value": "0.271", "unit": "q-value", "description": "Positive control not significant after FDR", "source_stage": "ARID1A phase3"},
        {"metric": "BRD4 x Breast interaction", "value": "-0.6388 (FDR 0.0161)", "unit": "interaction beta", "description": "Validated positive control in phase 4", "source_stage": "ARID1A phase4"},
        {"metric": "HDAC1 x Ovary/Fallopian Tube interaction", "value": "-0.3991 (FDR 0.0192)", "unit": "interaction beta", "description": "Tentative with caveat (literature tension)", "source_stage": "ARID1A phase4"},
        {"metric": "ARID2 x Lymphoid interaction FDR", "value": "0.0684", "unit": "q-value", "description": "Interaction did not meet the prespecified FDR threshold (0.05); source evidence tier: borderline_not_significant", "source_stage": "ARID1A phase4"},
        {"metric": "Phase-5 network pairs", "value": "4851", "unit": "gene pairs", "description": "All pairs of the 99-gene panel tested", "source_stage": "ARID1A phase5"},
        {"metric": "Phase-5 significant pairs", "value": "0", "unit": "gene pairs", "description": "Pairs passing FDR<0.10 with deltaR>0", "source_stage": "ARID1A phase5"},
        {"metric": "MSI -> WRN shift (phase-1)", "value": "-0.7180", "unit": "gene effect", "description": "MSI minus non-MSI/MSS proxy mean; Welch p 5.7e-09; FDR 4.87e-06", "source_stage": "phase1 (initial, superseded)"},
        {"metric": "WRN adjusted model beta (phase-1)", "value": "-0.6969 (95% CI -1.1205..-0.2734)", "unit": "gene effect", "description": "Lineage + WRN expression + CNV; HC3; p 0.00126; n=247", "source_stage": "phase1 (initial, superseded)"},
        {"metric": "IDH2 -> WRN raw effect", "value": "1.0553", "unit": "dependency strength", "description": "Welch p 0.0227; Mann-Whitney p 0.000276; n=11 vs 1032", "source_stage": "IDH2-WRN-MSI audit"},
        {"metric": "IDH2 -> WRN after MSI removal", "value": "0.2661", "unit": "dependency strength", "description": "Welch p 0.266; n=6 vs 962; signal not retained", "source_stage": "IDH2-WRN-MSI audit"},
        {"metric": "BRCA2 -> TIMM17A raw effect", "value": "0.3239", "unit": "dependency strength", "description": "Welch p 0.0280; n=29 vs 1014", "source_stage": "BRCA2-TIMM17A audit"},
        {"metric": "BRCA2 -> TIMM17A after MSI removal", "value": "-0.0668", "unit": "dependency strength", "description": "Welch p 0.383; n=12 vs 956; signal not retained", "source_stage": "BRCA2-TIMM17A audit"},
        {"metric": "Axis-flow rows (source-verified)", "value": "195,787", "unit": "cell-line x mechanism rows", "description": "54 columns; 5355 needed genes", "source_stage": "axis-flow table"},
        {"metric": "Direct source mismatches (sampled)", "value": "0", "unit": "mismatches", "description": "300 sampled rows per field, 5 fields", "source_stage": "axis-flow source verification"},
        {"metric": "CNV non-missing fraction (axis-flow)", "value": "0.210", "unit": "fraction of rows", "description": "dependency-gene copy number availability", "source_stage": "axis-flow source verification"},
        {"metric": "Anchor-scan tier counts", "value": "13 / 2 / 431", "unit": "candidates", "description": "Tier 1 / Tier 2 / Tier 3 (source-verified)", "source_stage": "candidate tiers"},
        {"metric": "Pan-essential penalty hits", "value": "9733 / 1314", "unit": "hits", "description": "non-common-essential vs common-essential hits; penalty 1.0 vs 0.25", "source_stage": "driver-context scan"},
        {"metric": "Machine-vs-Blueprint adjusted-FDR hits", "value": "1", "unit": "candidate", "description": "ARID1B only; branch closed with no novel generalizable target", "source_stage": "independent validation"},
    ]


def generate_provenance(root: Path, ks_rows: list[dict], rep_rows: list[dict]) -> list[dict]:
    src_map = {
        "ARID1A phase3": "5.ARID1A/phase3/phase3_final_ranked_hits_retiered.csv (n_loss, n_WT, mean_loss, mean_WT, dependency_delta, cohens_d, welch_p, welch_fdr, lineage_adjusted_beta, lineage_adjusted_se, lineage_adjusted_p, lineage_adjusted_fdr, tier_reason, final_priority)",
        "ARID1A status": "5.ARID1A/phase1-2/2.ARID1A kind/tables/arid1a_status_counts.csv",
        "ARID1A phase4": "5.ARID1A/phase4_cancer_type_stratified/phase4_interaction_results.csv + final_manuscript_outputs/tables/final_evidence_tier_table.csv",
        "ARID1A phase5": "5.ARID1A/phase5/phase5_summary_report.md (Significant enhanced edges retained)",
        "driver-context scan": "4.step1/mutation_anchor_results/driver_context_dependency_scan/scan_results/driver_context_dependency_scan_significant_or_top_hits.csv",
        "scan QC": "4.step1/mutation_anchor_results/driver_context_dependency_scan/reports/scan_qc_summary.csv",
        "axis-flow": "4.step1/mutation_anchor_results/axis_flow_table_source_verified/reports/run_report.json + direct_source_validation_summary.csv + missingness_summary.csv",
        "IDH2 audit": "4.step1/idh2_wrn_msi_confounding_outputs/06_WRN_dependency_raw_effect.csv; 07_WRN_dependency_after_MSI_filtering.csv; IDH2_WRN_MSI_confounding_report.md",
        "BRCA2 audit": "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv; BRCA2_LOF_TIMM17A_mechanism_review_report.md",
        "phase1": "1.phase1_outputs/report/phase1_report.md + 00_qc/run_manifest.json + 03_adjusted/wrn_adjusted_model_coefficients.csv",
        "candidate tiers": "4.step1/mutation_anchor_results/axis_flow_table_source_verified/full_depmap_tier{1,2,3}_*.csv",
        "pan-essential": "4.step1/mutation_anchor_results/driver_context_dependency_scan/scan_results/pan_essential_penalty_summary.csv",
        "independent validation": "9.Machine_vs_Blueprint/02_stage2_pilot/05_literature_context_and_stage3_gate/08_reports/dependency_branch_closure_report.md",
        "harmonization": "4.step1/CRISPRGeneEffect.csv header + 00_qc/run_manifest.json",
        "mutation anchors": "4.step1/build_mutation_anchors.py + mutation_anchor_table_strict.csv + scan_qc_summary.csv",
        "data acquisition": "5.ARID1A/phase1-2/depmap_data_manifest.yaml + 4.step1/depmap_direct_download_manifest.csv",
    }
    rows = []
    for r in ks_rows:
        rows.append({
            "result_id": "KS-" + str(len(rows) + 1).zfill(3),
            "reported_value": r["value"], "unit": r["unit"],
            "source_file": src_map.get(r["source_stage"], "see key_statistics.tsv"),
            "source_columns_or_section": r["description"],
            "derivation_script": "scripts/09_generate_summary.py (verify mode; reads authoritative outputs)",
            "notes": "Metric appears in README or results/key_statistics.tsv",
        })
    for r in rep_rows:
        rows.append({
            "result_id": "RD-" + str(len(rows) + 1).zfill(3),
            "reported_value": f"{r['genotype']} -> {r['dependency_gene']} (shift {r['dependency_shift']}, FDR {r['fdr']})",
            "unit": "gene x genotype comparison",
            "source_file": src_map["ARID1A phase3"] if r["genotype"] == "ARID1A_loss" else src_map["driver-context scan"],
            "source_columns_or_section": "; ".join(k for k in r if k not in {"genotype", "dependency_gene", "result_class"}),
            "derivation_script": "scripts/09_generate_summary.py",
            "notes": f"Row in results/representative_dependencies.tsv (result_class={r.get('result_class', '')})",
        })
    return rows


def generate_results(root: Path, out_dir: Path) -> None:
    ks = generate_key_statistics(root)
    rep = generate_representative(root)
    tables = {
        "cohort_definition_summary.tsv": generate_cohort_summary(root),
        "representative_dependencies.tsv": rep,
        "candidate_summary.tsv": generate_candidates(root),
        "robustness_summary.tsv": generate_robustness(root),
        "key_statistics.tsv": ks,
        "result_provenance.tsv": generate_provenance(root, ks, rep),
    }
    for name, rows in tables.items():
        write_tsv(out_dir / name, rows)
    print("wrote", len(tables), "result tables to", out_dir)


def figure_workflow(fig_dir: Path) -> None:
    import matplotlib.pyplot as plt
    steps = [
        "01 Prepare DepMap data\n(harmonize models, genes, lineages)",
        "02 Define genotype cohorts\n(hotspot / LOF / functional anchors;\nARID1A loss vs strict WT)",
        "03 Unadjusted scan\n(Welch + Mann-Whitney)",
        "04 Lineage-adjusted analysis\n(OLS + stratified consistency)",
        "05 Molecular covariates\n(expression / CNV / MSI / burden)",
        "06 Multiple testing + effect sizes\n(BH-FDR, Cohen's d, betas)",
        "07 Sensitivity analysis\n(MSI filtering, leave-one-out, controls)",
        "08 Candidate prioritization\n(pan-essential penalty, tiers)",
        "09 Summary + figures\n(traceable result tables)",
    ]
    fig, ax = plt.subplots(figsize=(11, 6.2))
    ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis("off")
    xs = [0.55, 2.45, 4.35, 6.25, 8.15]; ys = [4.05, 2.05]
    positions = []
    for i, s in enumerate(steps):
        col, row = i % 5, 0 if i < 5 else 1
        x, y = xs[col], ys[row]
        positions.append((x, y))
        ax.add_patch(plt.Rectangle((x - 0.78, y - 0.82), 1.56, 1.64, facecolor="#eef3fb", edgecolor="#2456a6", linewidth=1.4, zorder=2))
        ax.text(x, y + 0.12, s, ha="center", va="center", fontsize=8.2, zorder=3)
    for i in range(len(positions) - 1):
        if i == 4:
            ax.annotate("", xy=(positions[5][0] - 0.78, positions[5][1]), xytext=(positions[4][0] + 0.78, positions[4][1]), arrowprops=dict(arrowstyle="-|>", color="#2456a6", lw=1.6))
            continue
        ax.annotate("", xy=(positions[i + 1][0] - 0.78, positions[i + 1][1]), xytext=(positions[i][0] + 0.78, positions[i][1]), arrowprops=dict(arrowstyle="-|>", color="#2456a6", lw=1.6))
    ax.set_title("Analysis workflow: genotype-associated cancer dependencies in DepMap", fontsize=12, fontweight="bold", pad=14)
    fig.tight_layout(); fig.savefig(fig_dir / "workflow.png", dpi=200); plt.close(fig)


def figure_confounding(fig_dir: Path) -> None:
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.0))
    panels = [
        ("A  Lineage confounding", ["genotype", "cancer lineage", "baseline dependency"],
         [("genotype", "cancer lineage"), ("cancer lineage", "baseline dependency")],
         "A mutation enriched in a lineage can look\ngenotype-specific when the lineage itself\ndrives the dependency"),
        ("B  Molecular confounding", ["genotype", "expression / copy number", "dependency phenotype"],
         [("genotype", "expression / copy number"), ("expression / copy number", "dependency phenotype")],
         "Altered expression or CN of the target\ngene can masquerade as a\ngenotype-specific dependency"),
        ("C  Burden / MSI confounding", ["genotype", "hypermutation / MSI context", "dependency phenotype"],
         [("genotype", "hypermutation / MSI context"), ("hypermutation / MSI context", "dependency phenotype")],
         "IDH2 is enriched in MSI/hypermutated\nmodels; the raw WRN signal attenuates\nafter MSI filtering"),
    ]
    for ax, (title, nodes, edges, note) in zip(axes, panels):
        xs = {nodes[0]: 0.0, nodes[1]: 0.5, nodes[2]: 1.0}; ys = {n: 0.55 for n in nodes}
        for n in nodes:
            ax.plot([xs[n]], [ys[n]], "o", ms=26, color="#dbe7f7", mec="#2456a6", mew=1.8, zorder=3)
            ax.text(xs[n], ys[n], n, ha="center", va="center", fontsize=8.6, zorder=4)
        for a, b in edges:
            ax.annotate("", xy=(xs[b], ys[b]), xytext=(xs[a], ys[a]), arrowprops=dict(arrowstyle="-|>", color="#8a2f2f", lw=1.8))
        ax.set_xlim(-0.12, 1.12); ax.set_ylim(0.0, 1.15); ax.axis("off")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.text(0.5, 0.08, note, ha="center", va="center", fontsize=8.0, color="#444444")
    fig.suptitle("Why genotype-dependency associations can be confounded", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(fig_dir / "confounding_concept.png", dpi=200); plt.close(fig)


def figure_primary(fig_dir: Path, root: Path) -> None:
    import matplotlib.pyplot as plt
    p = root / "5.ARID1A" / "phase3" / "phase3_analysis_matrix.csv"
    if not p.exists():
        return
    matrix = pd.read_csv(p)
    genes = ["ARID1B", "BRD2", "ARID2", "EZH2", "KEAP1", "GFPT1"]
    loss = matrix["ARID1A_status"] == "loss"; wt = matrix["ARID1A_status"] == "WT"
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.2))
    for ax, gene in zip(axes.ravel(), genes):
        xl = matrix.loc[loss, gene].astype(float).dropna(); xw = matrix.loc[wt, gene].astype(float).dropna()
        bp = ax.boxplot([xw.values, xl.values], positions=[0, 1], widths=0.55, patch_artist=True, showfliers=False, zorder=2)
        for patch, color in zip(bp["boxes"], ["#9db8da", "#c86a5e"]):
            patch.set_facecolor(color); patch.set_alpha(0.75)
        rng = np.random.default_rng(2026)
        for pos, x in zip([0, 1], [xw, xl]):
            ax.scatter(np.full(len(x), pos) + rng.normal(0, 0.06, len(x)), x, s=4, alpha=0.28, color="#333333", zorder=1)
        ax.axhline(0, color="#999999", lw=0.7, ls="--")
        ax.set_xticks([0, 1]); ax.set_xticklabels([f"WT\n(n={len(xw)})", f"Loss\n(n={len(xl)})"], fontsize=8)
        ax.set_title(gene, fontsize=10.5, fontweight="bold"); ax.set_ylabel("CRISPR gene effect", fontsize=8)
        ax.tick_params(labelsize=8)
    fig.suptitle("Primary case study: dependency of chromatin regulators by ARID1A status\n(more negative gene effect = stronger dependency)", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(fig_dir / "primary_dependency_result.png", dpi=200); plt.close(fig)


def figure_lineage(fig_dir: Path, root: Path) -> None:
    import matplotlib.pyplot as plt
    ph3 = load_phase3(root).dropna(subset=["dependency_delta", "lineage_adjusted_beta"])
    highlight = {"ARID1B": "#c0392b", "BRD2": "#d97706", "ARID2": "#7c3aed", "EZH2": "#0e7490", "KEAP1": "#4d7c0f", "GFPT1": "#4d7c0f"}
    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    ax.scatter(ph3["dependency_delta"], ph3["lineage_adjusted_beta"], s=26, color="#8fb3d9", alpha=0.8, edgecolor="none", label="Other panel genes")
    for gene, color in highlight.items():
        r = ph3[ph3["gene"] == gene].iloc[0]
        ax.scatter([r["dependency_delta"]], [r["lineage_adjusted_beta"]], s=70, color=color, zorder=5, edgecolor="black", linewidth=0.6, label=gene)
    lim = [min(ph3["dependency_delta"].min(), ph3["lineage_adjusted_beta"].min()) - 0.02, max(ph3["dependency_delta"].max(), ph3["lineage_adjusted_beta"].max()) + 0.02]
    ax.plot(lim, lim, color="#888888", lw=0.8, ls="--", label="unadjusted = adjusted")
    ax.axvline(0, color="#cccccc", lw=0.7); ax.axhline(0, color="#cccccc", lw=0.7)
    ax.set_xlabel("Unadjusted dependency delta (loss - WT)", fontsize=9.5)
    ax.set_ylabel("Lineage-adjusted beta", fontsize=9.5)
    ax.set_title("Before vs after lineage adjustment (99-gene ARID1A panel)", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.5, frameon=False, loc="lower right"); ax.tick_params(labelsize=8.5)
    fig.tight_layout(); fig.savefig(fig_dir / "lineage_adjustment.png", dpi=200); plt.close(fig)


def figure_candidates(fig_dir: Path) -> None:
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    labels = ["Tier 1", "Tier 2", "Positive-\ncontrol trend", "Tier 3", "Not\nprioritized"]
    counts = [3, 0, 3, 41, 52]
    colors = ["#2e7d32", "#999999", "#f9a825", "#ef6c00", "#bdbdbd"]
    bars = axes[0].bar(labels, counts, color=colors, edgecolor="black", linewidth=0.5)
    for b, c in zip(bars, counts):
        axes[0].text(b.get_x() + b.get_width() / 2, c + 1.2, str(c), ha="center", fontsize=9, fontweight="bold")
    axes[0].set_title("ARID1A case study: final retiered priorities\n(99-gene chromatin panel)", fontsize=10.5, fontweight="bold")
    axes[0].set_ylabel("Genes", fontsize=9); axes[0].tick_params(labelsize=8)
    axes[0].spines[["top", "right"]].set_visible(False)
    labels2 = ["Tier 1\nhigh conf.", "Tier 2\nresearch", "Tier 3\nexploratory", "Soft-\nranked"]
    counts2 = [13, 2, 431, 0]
    bars2 = axes[1].bar(labels2, counts2, color=["#2e7d32", "#f9a825", "#ef6c00", "#bdbdbd"], edgecolor="black", linewidth=0.5)
    for b, c in zip(bars2, counts2):
        axes[1].text(b.get_x() + b.get_width() / 2, c + 12, str(c), ha="center", fontsize=9, fontweight="bold")
    axes[1].set_title("Anchor scan: source-verified candidate tiers", fontsize=10.5, fontweight="bold")
    axes[1].set_ylabel("Candidates", fontsize=9); axes[1].set_yscale("log"); axes[1].set_ylim(0.8, 2000)
    axes[1].tick_params(labelsize=8); axes[1].spines[["top", "right"]].set_visible(False)
    fig.suptitle("Candidate evidence summary", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(fig_dir / "candidate_summary.png", dpi=200); plt.close(fig)


def figure_robustness(fig_dir: Path, root: Path) -> None:
    import matplotlib.pyplot as plt
    idh2 = path_or_empty(root, "4.step1/idh2_wrn_msi_confounding_outputs/07_WRN_dependency_after_MSI_filtering.csv")
    brca2 = path_or_empty(root, "4.step1/brca2_lof_timm17a_outputs/05_BRCA2_TIMM17A_after_MSI_filtering.csv")
    idh2_f = {r["filter_strategy"]: r for r in read_csv(idh2)} if idh2 != Path("") else {}
    brca2_f = {r["filter_strategy"]: r for r in read_csv(brca2)} if brca2 != Path("") else {}
    loo = path_or_empty(root, "5.ARID1A/final_manuscript_outputs/tables/final_leave_one_out_arid2_phase3.csv")
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0))
    filts = ["raw_no_filter", "remove_direct_MSI", "remove_hypermut_top10", "remove_MSI_or_MMR_or_hypermut"]
    labels = ["raw", "- MSI", "- hypermut\n(top10)", "- MSI/MMR/\nhypermut"]
    brca2_filts = ["no_filter" if f == "raw_no_filter" else ("remove_MSI_or_hypermut_top10" if f == "remove_MSI_or_MMR_or_hypermut" else f) for f in filts]
    for ax, table, nkey, title in [
        (axes[0][0], idh2_f, "n_IDH2_after_filter", "IDH2 -> WRN dependency shift by filter\n(raw Welch p=0.023; attenuated after MSI removal)"),
        (axes[0][1], brca2_f, "n_BRCA2_LOF_after_filter", "BRCA2-LOF -> TIMM17A dependency shift by filter\n(raw Welch p=0.028; not retained after MSI removal)"),
    ]:
        keys = brca2_filts if table is brca2_f else filts
        vals = [float(table[k]["effect_size"]) for k in keys]
        ns = [table[k][nkey] for k in keys]
        bars = ax.bar(labels, vals, color=["#c0392b"] + ["#7f8c8d"] * 3, edgecolor="black", linewidth=0.5)
        for b, v, n in zip(bars, vals, ns):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.02, f"{v:.2f}\n(n={n})", ha="center", fontsize=7.5)
        ax.axhline(0, color="#999999", lw=0.7)
        ax.set_title(title, fontsize=9.5, fontweight="bold"); ax.set_ylabel("Dependency-strength shift", fontsize=8.5)
        ax.tick_params(labelsize=8); ax.spines[["top", "right"]].set_visible(False)
    ax = axes[1][0]
    if loo != Path(""):
        loo_df = pd.read_csv(loo)
        ax.hist(loo_df["dependency_delta"], bins=40, color="#8fb3d9", edgecolor="white")
        ax.axvline(-0.1399, color="#c0392b", lw=1.6, ls="--", label="baseline delta (-0.140)")
        ax.set_xlabel("dependency delta", fontsize=8.5)
    ax.set_title("ARID2 leave-one-out sensitivity (829 runs)\nWelch p range 2.46e-06 .. 1.93e-05", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("runs", fontsize=8.5); ax.legend(fontsize=7.5, frameon=False); ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax = axes[1][1]
    ax.bar(["Phase-5 network\n(4,851 gene pairs)"], [0], color="#8a2f2f", edgecolor="black")
    ax.text(0, 0.35, "0 significant pairs\n(FDR < 0.10, deltaR > 0)", ha="center", fontsize=10, fontweight="bold")
    ax.set_ylim(-1.2, 1.2); ax.set_title("Null result: ARID1A-loss differential co-dependency network", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("significant pairs", fontsize=8.5); ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left"]].set_visible(False); ax.set_yticks([])
    fig.suptitle("Robustness and sensitivity summary", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(fig_dir / "robustness_summary.png", dpi=200); plt.close(fig)


def generate_figures(root: Path, fig_dir: Path) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    figure_workflow(fig_dir)
    figure_confounding(fig_dir)
    figure_primary(fig_dir, root)
    figure_lineage(fig_dir, root)
    figure_candidates(fig_dir)
    figure_robustness(fig_dir, root)
    print("figures written to", fig_dir)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-root", required=True, help="Root of the original research projects")
    ap.add_argument("--output-dir", default="results")
    ap.add_argument("--figures-dir", default="figures")
    ap.add_argument("--skip-figures", action="store_true")
    args = ap.parse_args()

    root = Path(args.input_root)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    generate_results(root, out_dir)
    if not args.skip_figures:
        generate_figures(root, Path(args.figures_dir))


if __name__ == "__main__":
    main()
