"""Candidate prioritization: pan-essential penalty and tier rules."""

from __future__ import annotations

import pandas as pd


PAN_ESSENTIAL_PENALTY = 0.25  # multiplicative penalty for common-essential hits


def pan_essential_penalized_score(dependency_shift_score: pd.Series, is_common_essential: pd.Series) -> pd.Series:
    return dependency_shift_score.astype(float) * is_common_essential.map(
        {True: PAN_ESSENTIAL_PENALTY, False: 1.0}
    ).fillna(1.0)


def assign_arid1a_tiers(
    results: pd.DataFrame,
    delta_threshold: float = -0.10,
    fdr_threshold: float = 0.10,
    consistency_threshold: float = 0.60,
) -> pd.DataFrame:
    """Assign final priority tiers using the authoritative retiered rules."""
    out = results.copy()

    def tier_for(row: pd.Series) -> tuple[str, str]:
        delta = _num(row.get("dependency_delta"))
        welch_fdr = _num(row.get("welch_fdr"))
        beta = _num(row.get("lineage_adjusted_beta"))
        adj_fdr = _num(row.get("lineage_adjusted_fdr"))
        frac = _num(row.get("fraction_lineages_delta_negative"))
        is_pc = str(row.get("is_positive_control", "False")).lower() in {"true", "1", "yes"}
        tier1 = (
            delta <= delta_threshold
            and welch_fdr < fdr_threshold
            and beta < 0
            and adj_fdr < fdr_threshold
            and frac >= consistency_threshold
        )
        if tier1:
            reason = (
                "Tier1: dependency_delta <= -0.10, Welch FDR < 0.10, lineage-adjusted beta < 0, "
                "lineage-adjusted FDR < 0.10, and lineage consistency >= 0.60; positive control validated"
                if is_pc
                else "Tier1: dependency_delta <= -0.10, Welch FDR < 0.10, lineage-adjusted beta < 0, "
                "lineage-adjusted FDR < 0.10, and lineage consistency >= 0.60"
            )
            return "Tier 1", reason
        if delta < 0:
            if is_pc:
                return "Positive-control trend", (
                    "Positive-control trend: expected negative direction but does not pass "
                    "Welch FDR or lineage-adjusted FDR thresholds"
                )
            if _notna(welch_fdr) and _notna(adj_fdr) and (welch_fdr < fdr_threshold or adj_fdr < fdr_threshold):
                return "Tier 2", "Tier2: negative dependency_delta with nominal and/or FDR-supported evidence, but not all Tier 1 criteria are met"
            return "Tier 3", "Tier3: negative dependency_delta but statistical or lineage-adjusted support is limited"
        return "Not prioritized", "Not prioritized: no negative dependency shift"

    tier_results = out.apply(tier_for, axis=1)
    out["final_priority"] = [r[0] for r in tier_results]
    out["tier_reason"] = [r[1] for r in tier_results]
    return out


def _num(v) -> float:
    try:
        f = float(v)
        return f
    except (TypeError, ValueError):
        return float("nan")


def _notna(v) -> bool:
    try:
        return not pd.isna(float(v))
    except (TypeError, ValueError):
        return False
