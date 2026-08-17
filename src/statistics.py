"""Statistical helpers: FDR, effect sizes, tests, lineage-adjusted models."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(p_values: pd.Series) -> pd.Series:
    """Benjamini-Hochberg FDR (q-values) on a Series of p-values."""
    p = p_values.astype(float).copy()
    n = p.notna().sum()
    out = pd.Series(np.nan, index=p.index)
    if n == 0:
        return out
    valid = p.notna()
    pv = p[valid]
    order = pv.argsort()
    ranked = pv.iloc[order]
    m = len(ranked)
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out[valid] = q[np.argsort(order)]
    return out


def cohens_d(x: pd.Series, y: pd.Series) -> float:
    x = x.dropna().astype(float)
    y = y.dropna().astype(float)
    if len(x) < 2 or len(y) < 2:
        return float("nan")
    pooled_var = ((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2)
    if pooled_var <= 0 or np.isnan(pooled_var):
        return float("nan")
    return float((x.mean() - y.mean()) / np.sqrt(pooled_var))


def welch_and_mannwhitney(x: pd.Series, y: pd.Series) -> dict:
    x = x.dropna().astype(float)
    y = y.dropna().astype(float)
    row: dict = {
        "n_mut": len(x),
        "n_wt": len(y),
        "mean_mut": x.mean(),
        "mean_wt": y.mean(),
        "median_mut": x.median(),
        "median_wt": y.median(),
        "dependency_shift": x.mean() - y.mean(),
        "cohens_d": cohens_d(x, y),
    }
    if len(x) >= 2 and len(y) >= 2:
        t = stats.ttest_ind(x, y, equal_var=False, nan_policy="omit")
        row["welch_t"] = float(t.statistic)
        row["welch_p"] = float(t.pvalue)
        try:
            u = stats.mannwhitneyu(x, y, alternative="two-sided")
            row["mannwhitney_u"] = float(u.statistic)
            row["mannwhitney_p"] = float(u.pvalue)
        except ValueError:
            pass
    return row


def lineage_adjusted_ols(
    data: pd.DataFrame,
    genotype_col: str,
    lineage_col: str,
    outcome_col: str,
) -> dict:
    """OLS of outcome ~ genotype + lineage dummies; returns genotype coefficient."""
    import statsmodels.api as sm

    model_df = data[[genotype_col, lineage_col, outcome_col]].copy()
    model_df[outcome_col] = pd.to_numeric(model_df[outcome_col], errors="coerce")
    model_df = model_df.dropna()
    row: dict = {"n_model_samples": len(model_df), "model_status": "not_run"}
    if len(model_df) < 5 or model_df[genotype_col].nunique() < 2:
        row["model_status"] = "failed"
        row["model_error"] = "insufficient samples or only one genotype class"
        return row
    dummies = pd.get_dummies(model_df[lineage_col], prefix="lineage", drop_first=True, dtype=float)
    x = pd.concat([model_df[[genotype_col]].astype(float), dummies], axis=1)
    x = sm.add_constant(x, has_constant="add")
    y = model_df[outcome_col].astype(float)
    try:
        fit = sm.OLS(y, x).fit(cov_type="HC3")
    except Exception as exc:  # noqa: BLE001
        row["model_status"] = "failed"
        row["model_error"] = str(exc)
        return row
    coef_name = genotype_col
    row.update(
        {
            "lineage_adjusted_beta": float(fit.params[coef_name]),
            "lineage_adjusted_se": float(fit.bse[coef_name]),
            "lineage_adjusted_t": float(fit.tvalues[coef_name]),
            "lineage_adjusted_p": float(fit.pvalues[coef_name]),
            "lineage_adjusted_direction": "loss_more_dependent" if fit.params[coef_name] < 0 else "wt_more_dependent_or_no_signal",
            "model_status": "ok",
            "model_error": "",
        }
    )
    return row


def lineage_consistency(
    data: pd.DataFrame,
    genotype_col: str,
    lineage_col: str,
    outcome_col: str,
    min_per_group: int = 3,
) -> dict:
    """Per-lineage Welch deltas and consistency fraction (negative-direction)."""
    rows = []
    for lineage, sub in data.groupby(lineage_col):
        pos = sub[sub[genotype_col] == 1]
        neg = sub[sub[genotype_col] == 0]
        if len(pos) < min_per_group or len(neg) < min_per_group:
            continue
        x = pd.to_numeric(pos[outcome_col], errors="coerce").dropna()
        y = pd.to_numeric(neg[outcome_col], errors="coerce").dropna()
        if len(x) < min_per_group or len(y) < min_per_group:
            continue
        t = stats.ttest_ind(x, y, equal_var=False, nan_policy="omit")
        rows.append(
            {
                "lineage": lineage,
                "n_loss": len(x),
                "n_WT": len(y),
                "dependency_delta": x.mean() - y.mean(),
                "welch_p": float(t.pvalue),
            }
        )
    if not rows:
        return {"n_lineages_tested": 0}
    out = pd.DataFrame(rows)
    return {
        "n_lineages_tested": len(out),
        "n_lineages_delta_negative": int((out["dependency_delta"] < 0).sum()),
        "fraction_lineages_delta_negative": float((out["dependency_delta"] < 0).mean()),
        "min_lineage_delta": float(out["dependency_delta"].min()),
        "max_lineage_delta": float(out["dependency_delta"].max()),
        "lineages_negative": ";".join(out.loc[out["dependency_delta"] < 0, "lineage"]),
        "lineages_positive": ";".join(out.loc[out["dependency_delta"] >= 0, "lineage"]),
    }
