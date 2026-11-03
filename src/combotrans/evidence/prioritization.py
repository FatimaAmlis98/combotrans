"""Synergy-only ranking vs translational categories (infrastructure for hypothesis H4).

Ranks combinations by mean Bliss synergy (descending) and compares with the ordinal
translational category (strong=5 … unclassified=0) using Kendall's τ-b, and lists
combinations whose priority changes. This is descriptive; it says nothing about which
ranking is clinically "right".
"""

from __future__ import annotations

import pandas as pd
from scipy.stats import kendalltau

CATEGORY_ORDER = {
    "strong_preclinical_translational_evidence": 5,
    "promising_but_incomplete_evidence": 4,
    "context_dependent_evidence": 3,
    "limited_or_conflicting_evidence": 2,
    "insufficient_evidence": 1,
    "unclassified": 0,
}


def compare_rankings(rows: list[dict]) -> dict:
    """``rows``: dicts with combination_id, bliss_mean, category."""
    df = pd.DataFrame(rows)
    df = df[df["bliss_mean"].notna()].copy()
    if len(df) < 2:
        return {"n": len(df), "kendall_tau": None, "table": df.to_dict("records")}
    df["synergy_rank"] = df["bliss_mean"].rank(ascending=False, method="min").astype(int)
    df["category_score"] = df["category"].map(CATEGORY_ORDER)
    df["translational_rank"] = df["category_score"].rank(ascending=False, method="min").astype(int)
    tau = kendalltau(df["bliss_mean"], df["category_score"], variant="b")
    top_k = max(1, len(df) // 3)
    top_syn = set(df.nsmallest(top_k, "synergy_rank")["combination_id"])
    demoted = df[df["combination_id"].isin(top_syn) & (df["category_score"] <= 2)]
    return {"n": int(len(df)),
            "kendall_tau": None if pd.isna(tau.statistic) else float(tau.statistic),
            "p_value": None if pd.isna(tau.pvalue) else float(tau.pvalue),
            "top_synergy_demoted": demoted["combination_id"].tolist(),
            "table": df.sort_values("synergy_rank").to_dict("records")}
