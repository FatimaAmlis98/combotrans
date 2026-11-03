"""Combination-level cancer vs normal comparison on a shared dose grid.

For every combination cell tested in both models (same concentrations after rounding):

    Δ(a, b) = inhibition_cancer(a, b) - inhibition_normal(a, b)

Summaries: mean Δ over all shared combination cells and over the *cancer-effective* cells
(cancer inhibition ≥ target). The latter answers the translationally relevant question:
"where the combination works in cancer cells, how much does it affect normal cells?"
A bootstrap CI over biological replicates of both models is reported when both have ≥ 2.
"""

from __future__ import annotations

import numpy as np

from combotrans.efficacy.matrix import DoseMatrix


def shared_grid(mc: DoseMatrix, mn: DoseMatrix) -> list[tuple[int, int, int, int]]:
    """Index tuples (ic, jc, in, jn) of combination cells present in both matrices."""
    ia = {float(v): i for i, v in enumerate(mn.conc_a)}
    ib = {float(v): j for j, v in enumerate(mn.conc_b)}
    out = []
    for i, a in enumerate(mc.conc_a):
        for j, b in enumerate(mc.conc_b):
            if i == 0 or j == 0:
                continue
            ii, jj = ia.get(float(a)), ib.get(float(b))
            if ii is None or jj is None or ii == 0 or jj == 0:
                continue
            if np.isfinite(mc.mean[i, j]) and np.isfinite(mn.mean[ii, jj]):
                out.append((i, j, ii, jj))
    return out


def _delta_stats(mat_c: np.ndarray, mat_n: np.ndarray, cells, target: float) -> dict:
    d_all = np.array([mat_c[i, j] - mat_n[ii, jj] for i, j, ii, jj in cells])
    eff = [(i, j, ii, jj) for i, j, ii, jj in cells if mat_c[i, j] >= target]
    d_eff = np.array([mat_c[i, j] - mat_n[ii, jj] for i, j, ii, jj in eff])
    return {
        "n_shared_cells": len(cells),
        "mean_delta_all": float(d_all.mean()) if d_all.size else None,
        "n_cancer_effective_cells": len(eff),
        "mean_delta_effective": float(d_eff.mean()) if d_eff.size else None,
        "normal_inhibition_at_effective": [float(mat_n[ii, jj]) for _, _, ii, jj in eff],
    }


def compare_combination(mc: DoseMatrix, mn: DoseMatrix, target: float = 0.5,
                        n_resamples: int = 500, seed: int = 0) -> dict:
    cells = shared_grid(mc, mn)
    out = _delta_stats(mc.mean, mn.mean, cells, target)
    out["normal_cell_line"] = mn.cell_line
    if not cells:
        out["note"] = "No combination concentrations tested in both models."
        return out
    uc, un = mc.bio_units, mn.bio_units
    if len(uc) >= 2 and len(un) >= 2 and out["mean_delta_effective"] is not None:
        rng = np.random.default_rng(seed)
        vals = []
        for _ in range(n_resamples):
            a = mc.matrix_for_units(list(rng.choice(uc, len(uc))))
            b = mn.matrix_for_units(list(rng.choice(un, len(un))))
            v = _delta_stats(a, b, cells, target)["mean_delta_effective"]
            if v is not None:
                vals.append(v)
        if len(vals) >= 20:
            out["mean_delta_effective_ci95"] = (float(np.quantile(vals, 0.025)),
                                                float(np.quantile(vals, 0.975)))
    else:
        out["mean_delta_effective_ci95"] = None
    return out
