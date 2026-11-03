"""Sensitivity and subgroup analyses for pooled estimates."""

from __future__ import annotations

import pandas as pd

from combotrans.reproducibility.meta_analysis import random_effects


def leave_one_out(units: pd.DataFrame, effect: str = "effect", var: str = "variance",
                  label: str = "unit_id") -> list[dict]:
    rows = []
    if len(units) < 3:
        return rows
    for i in range(len(units)):
        sub = units.drop(units.index[i])
        r = random_effects(sub[effect], sub[var])
        rows.append(dict(omitted=str(units.iloc[i][label]), mu=r.mu_random, ci_low=r.ci_low,
                         ci_high=r.ci_high, i2=r.i2))
    return rows


def subgroup(units: pd.DataFrame, by: str, effect: str = "effect", var: str = "variance"
             ) -> list[dict]:
    rows = []
    for key, g in units.groupby(by):
        if len(g) >= 2:
            r = random_effects(g[effect], g[var])
            rows.append(dict(subgroup=str(key), k=len(g), mu=r.mu_random, ci_low=r.ci_low,
                             ci_high=r.ci_high, i2=r.i2))
        else:
            rows.append(dict(subgroup=str(key), k=len(g), mu=float(g[effect].iloc[0]),
                             ci_low=None, ci_high=None, i2=None))
    return rows
