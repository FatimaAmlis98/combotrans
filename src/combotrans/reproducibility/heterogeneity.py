"""Heterogeneity / consistency summaries that do not require pooling."""

from __future__ import annotations

import numpy as np


def direction(effect: float | None, threshold: float) -> str:
    if effect is None or not np.isfinite(effect):
        return "undefined"
    if effect > threshold:
        return "synergy"
    if effect < -threshold:
        return "antagonism"
    return "additive"


def ci_direction(ci: tuple[float, float] | None) -> str | None:
    """'positive' if CI entirely > 0, 'negative' if entirely < 0, else 'includes_zero'."""
    if ci is None or ci[0] is None or ci[1] is None:
        return None
    if ci[0] > 0:
        return "positive"
    if ci[1] < 0:
        return "negative"
    return "includes_zero"


def consistency_summary(effects: list[float], cis: list[tuple | None], threshold: float) -> dict:
    dirs = [direction(e, threshold) for e in effects]
    defined = [d for d in dirs if d != "undefined"]
    majority = max(set(defined), key=defined.count) if defined else None
    frac = defined.count(majority) / len(defined) if defined else None
    cid = [ci_direction(c) for c in cis]
    contradictory = ("positive" in cid and "negative" in cid) or (
        "synergy" in defined and "antagonism" in defined)
    return {"directions": dirs, "majority_direction": majority, "fraction_majority": frac,
            "ci_directions": cid, "contradictory": contradictory,
            "range": (float(np.nanmin(effects)), float(np.nanmax(effects))) if effects else None}
