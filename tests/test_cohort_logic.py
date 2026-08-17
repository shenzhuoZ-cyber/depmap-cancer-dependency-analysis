"""Tests for genotype cohort-definition logic."""

from __future__ import annotations

import numpy as np
import pandas as pd

from src import cohort


def test_hotspot_detection() -> None:
    assert cohort.is_hotspot("BRAF", "p.V600E")
    assert cohort.is_hotspot("KRAS", "p.G12D")
    assert cohort.is_hotspot("IDH2", "p.R172K")
    assert not cohort.is_hotspot("BRAF", "p.D594N")


def test_lof_detection() -> None:
    assert cohort.is_lof("frameshift_variant")
    assert cohort.is_lof("stop_gained")
    assert cohort.is_lof("splice_donor_variant")
    assert not cohort.is_lof("missense_variant")


def test_five_layer_filter() -> None:
    df = pd.DataFrame(
        [
            {"gene": "BRAF", "consequence": "missense_variant", "protein_change": "p.V600E",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.9, "cadd": 25},
            {"gene": "TP53", "consequence": "stop_gained", "protein_change": "p.R196Ter",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.0, "cadd": 10},
            {"gene": "TP53", "consequence": "missense_variant", "protein_change": "p.R248Q",
             "dp": 10, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.9, "cadd": 25},
            {"gene": "BRAF", "consequence": "missense_variant", "protein_change": "p.V600E",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.05, "revel": 0.9, "cadd": 25},
        ]
    )
    out = cohort.five_layer_filter(df)
    assert out.loc[0, "pass_all_five_layers"]
    assert out.loc[1, "pass_all_five_layers"]  # LOF in cancer gene passes even without REVEL/CADD? no -> layer3 requires REVEL/CADD


def test_five_layer_filter_requires_deleterious_prediction() -> None:
    # LOF variants pass Layer 3 automatically; a missense with no deleterious
    # support (SIFT/PolyPhen/REVEL/CADD all below thresholds) does not.
    df = pd.DataFrame(
        [
            {"gene": "TP53", "consequence": "missense_variant", "protein_change": "p.R248Q",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.0, "cadd": 5},
        ]
    )
    out = cohort.five_layer_filter(df)
    assert not out.loc[0, "pass_layer3_deleterious_prediction"]
    assert not out.loc[0, "pass_all_five_layers"]


def test_anchor_features() -> None:
    df = pd.DataFrame(
        [
            {"gene": "BRAF", "consequence": "missense_variant", "protein_change": "p.V600E",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.9, "cadd": 25},
            {"gene": "BRCA2", "consequence": "stop_gained", "protein_change": "p.Q1Ter",
             "dp": 100, "vaf": 0.3, "gnomad_af": 0.0, "revel": 0.0, "cadd": 5},
        ]
    )
    out = cohort.build_anchor_features(cohort.five_layer_filter(df))
    features = set(out["anchor_feature"])
    assert "BRAF_pV600E" in features
    assert "BRCA2_LOF" in features


def test_arid1a_status_assignment() -> None:
    mut = pd.DataFrame(
        [
            {"ModelID": "M1", "HugoSymbol": "ARID1A", "Variant_Classification": "Nonsense_Mutation"},
            {"ModelID": "M2", "HugoSymbol": "ARID1A", "Variant_Classification": "Missense_Mutation"},
            {"ModelID": "M4", "HugoSymbol": "ARID1A", "Variant_Classification": "Silent"},
        ]
    )
    status = cohort.assign_arid1a_status(mut, model_ids=["M1", "M2", "M3", "M4"])
    by_id = dict(zip(status["cell_line_id"], status["ARID1A_status"]))
    assert by_id["M1"] == "loss"
    assert by_id["M2"] == "ambiguous"
    assert by_id["M3"] == "missing"
    assert by_id["M4"] == "WT"


def test_mut_wt_exclusivity() -> None:
    labels = pd.Series(["loss"] * 5 + ["WT"] * 10 + ["ambiguous"] * 3)
    assert cohort.cohort_exclusivity(labels, "loss", "WT")
