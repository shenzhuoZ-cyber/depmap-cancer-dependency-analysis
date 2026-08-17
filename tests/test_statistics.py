"""Tests for statistics helpers."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from src import prioritization, statistics


def test_bh_fdr_range_and_monotonicity() -> None:
    rng = np.random.default_rng(42)
    p = pd.Series(rng.uniform(0, 1, 500))
    q = statistics.bh_fdr(p)
    assert q.notna().all()
    assert ((q >= 0) & (q <= 1)).all()
    order = p.argsort()
    assert (q.iloc[order].values[1:] >= q.iloc[order].values[:-1] - 1e-12).all()


def test_bh_fdr_smallest_p() -> None:
    p = pd.Series([0.0001, 0.2, 0.3, 0.4])
    q = statistics.bh_fdr(p)
    assert q.iloc[0] == 0.0004


def test_cohens_d() -> None:
    x = pd.Series([0.0, 1.0, 1.0, 2.0])
    y = pd.Series([2.0, 3.0, 3.0, 4.0])
    d = statistics.cohens_d(x, y)
    assert np.isclose(d, -2.449489742783178)


def test_welch_matches_scipy() -> None:
    x = pd.Series(np.random.default_rng(1).normal(0, 1, 40))
    y = pd.Series(np.random.default_rng(2).normal(0.3, 1, 60))
    row = statistics.welch_and_mannwhitney(x, y)
    ref = stats.ttest_ind(x, y, equal_var=False)
    assert np.isclose(row["welch_p"], ref.pvalue)
    assert np.isclose(row["dependency_shift"], x.mean() - y.mean())


def test_lineage_adjusted_ols() -> None:
    rng = np.random.default_rng(3)
    n = 120
    data = pd.DataFrame(
        {
            "genotype": np.r_[np.ones(60), np.zeros(60)],
            "lineage": np.tile(["A", "B", "C"], n // 3),
            "y": np.r_[rng.normal(-0.3, 1, 60), rng.normal(0, 1, 60)],
        }
    )
    row = statistics.lineage_adjusted_ols(data, "genotype", "lineage", "y")
    assert row["model_status"] == "ok"
    assert row["lineage_adjusted_beta"] < 0


def test_tier_assignment() -> None:
    df = pd.DataFrame(
        [
            {"gene": "G1", "dependency_delta": -0.25, "welch_fdr": 0.001,
             "lineage_adjusted_beta": -0.2, "lineage_adjusted_fdr": 0.001,
             "fraction_lineages_delta_negative": 0.9, "is_positive_control": False},
            {"gene": "G2", "dependency_delta": -0.02, "welch_fdr": 0.9,
             "lineage_adjusted_beta": -0.01, "lineage_adjusted_fdr": 0.9,
             "fraction_lineages_delta_negative": 0.5, "is_positive_control": True},
            {"gene": "G3", "dependency_delta": 0.05, "welch_fdr": 0.01,
             "lineage_adjusted_beta": 0.02, "lineage_adjusted_fdr": 0.01,
             "fraction_lineages_delta_negative": 0.2, "is_positive_control": False},
        ]
    )
    out = prioritization.assign_arid1a_tiers(df)
    tiers = dict(zip(out["gene"], out["final_priority"]))
    assert tiers["G1"] == "Tier 1"
    assert tiers["G2"] == "Positive-control trend"
    assert tiers["G3"] == "Not prioritized"


def test_pan_essential_penalty() -> None:
    score = pd.Series([1.0, 0.5])
    ce = pd.Series([True, False])
    out = prioritization.pan_essential_penalized_score(score, ce)
    assert out.iloc[0] == 0.25
    assert out.iloc[1] == 0.5
