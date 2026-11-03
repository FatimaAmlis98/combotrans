"""Comparison of synergy reference models (metric disagreement analysis).

Bliss, Loewe, HSA and ZIP encode different null hypotheses of "no interaction":

* **Bliss**: independent probabilistic action (mechanistically independent drugs).
* **Loewe**: dose equivalence (a drug combined with itself is additive).
* **HSA**: the combination is no better than the best single agent.
* **ZIP**: drugs do not shift each other's potency; combines Bliss and Loewe features.

Because the nulls differ, the scores are *not* interchangeable and are never averaged into a
single number here. This module classifies each combination cell per metric as synergistic
(> +margin), antagonistic (< -margin) or additive, and reports where metrics disagree.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
from scipy.stats import spearmanr

METRIC_ASSUMPTIONS = {
    "bliss": "Expected effect assumes probabilistically independent drug actions "
             "(E_A + E_B - E_A·E_B); uses observed monotherapy responses.",
    "loewe": "Expected effect assumes dose equivalence (sham-combination additivity); "
             "requires invertible monotherapy curves and is undefined above the lower Emax.",
    "hsa": "Expected effect is the better single agent at the same doses; least stringent; "
           "measures combination benefit rather than interaction.",
    "zip": "Expected effect assumes no potency shift between drugs; based on fitted "
           "monotherapy and directional combination curves.",
}


def classify_cells(syn: np.ndarray, margin: float) -> np.ndarray:
    out = np.full(syn.shape, "", dtype=object)
    out[syn > margin] = "synergy"
    out[syn < -margin] = "antagonism"
    out[(syn >= -margin) & (syn <= margin)] = "additive"
    out[~np.isfinite(syn)] = "undefined"
    return out


def compare_metrics(matrices: dict[str, np.ndarray], margin: float = 5.0) -> dict:
    """Per-cell agreement statistics among available metrics (combination cells only)."""
    names = [k for k, v in matrices.items() if v is not None]
    if len(names) < 2:
        return {"metrics": names, "comparable": False,
                "explanation": "Fewer than two synergy metrics available."}
    shape = matrices[names[0]].shape
    combo = np.zeros(shape, dtype=bool)
    combo[1:, 1:] = True
    labels = {n: classify_cells(matrices[n], margin) for n in names}
    conflict = np.zeros(shape, dtype=bool)
    for i, j in zip(*np.where(combo), strict=True):
        cell = {labels[n][i, j] for n in names} - {"undefined"}
        conflict[i, j] = {"synergy", "antagonism"} <= cell
    n_cells = int(combo.sum())
    corr = {}
    for a, b in combinations(names, 2):
        x, y = matrices[a][combo], matrices[b][combo]
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() >= 3 and np.std(x[ok]) > 0 and np.std(y[ok]) > 0:
            corr[f"{a}~{b}"] = float(spearmanr(x[ok], y[ok]).statistic)
        else:
            corr[f"{a}~{b}"] = None
    means = {n: float(np.nanmean(matrices[n][combo])) if np.isfinite(matrices[n][combo]).any()
             else None for n in names}
    signs = {n: ("synergy" if v is not None and v > margin else
                 "antagonism" if v is not None and v < -margin else
                 "additive" if v is not None else "undefined") for n, v in means.items()}
    distinct = set(signs.values()) - {"undefined"}
    conflict_cells = [(int(i), int(j)) for i, j in zip(*np.where(conflict), strict=True)]
    expl = []
    if {"synergy", "antagonism"} <= distinct:
        expl.append("Summary scores disagree in direction across reference models; "
                    "interpretation depends on the chosen null hypothesis.")
    elif len(distinct) > 1:
        expl.append("Summary scores differ in magnitude category (synergy vs additive).")
    if "hsa" in signs and signs["hsa"] == "synergy" and signs.get("bliss") != "synergy":
        expl.append("The combination beats the best single agent (HSA) but not the Bliss "
                    "expectation: combination benefit without evidence of interaction.")
    return {
        "metrics": names,
        "comparable": True,
        "margin": margin,
        "mean_scores": means,
        "summary_direction": signs,
        "n_combination_cells": n_cells,
        "n_conflicting_cells": int(conflict.sum()),
        "fraction_conflicting_cells": float(conflict.sum() / n_cells) if n_cells else None,
        "conflicting_cells": conflict_cells,
        "spearman_correlations": corr,
        "assumptions": {n: METRIC_ASSUMPTIONS[n] for n in names if n in METRIC_ASSUMPTIONS},
        "explanation": expl,
    }
