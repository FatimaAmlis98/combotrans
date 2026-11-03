"""Loewe additivity (dose equivalence).

For a combination of doses (a, b) the Loewe-additive expected effect y solves::

    a / C_A(y) + b / C_B(y) = 1

where C_X(y) is the concentration of drug X alone producing effect y, obtained by inverting
the fitted monotherapy 4PL model. Synergy (percentage points) = 100 * (observed - y).

Implementation
--------------
* Monotherapies are fitted with the 4PL model (bottom fixed at 0 for vehicle-normalised data).
* g(y) = a/C_A(y) + b/C_B(y) - 1 is strictly decreasing on (0, y_max) where
  y_max = min(top_A, top_B); the root is found with Brent's method.
* If g(y_max) > 0, the additive expectation exceeds the maximal effect of the less
  efficacious drug and is **undefined** under Loewe (a known limitation for drugs with
  different maximal effects). These cells are returned as NaN and counted — they are *not*
  silently replaced by another model (SynergyFinder falls back to other expectations; we
  report the limitation instead).
* If either monotherapy fit is unavailable or unacceptable (R² below threshold), Loewe is
  not computed.

Validation: the sham-combination principle (a drug combined with itself is exactly
Loewe-additive) is tested in tests/scientific_validation.

Reference: Loewe S. Arzneimittelforschung 1953;3:285-290; Greco WR et al. Pharmacol Rev
1995;47:331-385.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from combotrans.core.exceptions import CurveFitError
from combotrans.efficacy.dose_response import DoseResponseFit
from combotrans.efficacy.matrix import DoseMatrix


def loewe_expected_point(a: float, b: float, fa: DoseResponseFit, fb: DoseResponseFit) -> float:
    if a <= 0 and b <= 0:
        return 0.0
    if b <= 0:
        return float(fa.predict(a))
    if a <= 0:
        return float(fb.predict(b))
    y_hi = min(fa.top, fb.top)
    if y_hi <= 0:
        return np.nan
    eps = 1e-9 * max(1.0, y_hi)

    def g(y: float) -> float:
        ca = float(fa.inverse(y))
        cb = float(fb.inverse(y))
        return a / ca + b / cb - 1.0

    lo, hi = eps, y_hi - eps
    g_lo, g_hi = g(lo), g(hi)
    if not np.isfinite(g_lo) or not np.isfinite(g_hi):
        return np.nan
    if g_hi > 0:  # additive effect beyond max effect of weaker drug -> undefined
        return np.nan
    if g_lo < 0:  # pragma: no cover - g(0+) -> +inf for positive doses
        return 0.0
    return float(brentq(g, lo, hi, xtol=1e-12, rtol=1e-10, maxiter=500))


def loewe_matrix(
    m: DoseMatrix,
    fit_a: DoseResponseFit | None,
    fit_b: DoseResponseFit | None,
    mean: np.ndarray | None = None,
) -> tuple[np.ndarray, dict]:
    if fit_a is None or fit_b is None:
        raise CurveFitError("Loewe requires acceptable monotherapy fits for both drugs")
    mat = m.mean if mean is None else mean
    expected = np.full_like(mat, np.nan)
    for i, a in enumerate(m.conc_a):
        for j, b in enumerate(m.conc_b):
            expected[i, j] = loewe_expected_point(float(a), float(b), fit_a, fit_b)
    syn = 100.0 * (mat - expected)
    syn[0, :] = 0.0
    syn[:, 0] = 0.0
    combo = np.zeros_like(mat, dtype=bool)
    combo[1:, 1:] = True
    n_undefined = int(np.sum(combo & np.isfinite(mat) & ~np.isfinite(expected)))
    return syn, {"expected": expected, "n_undefined_cells": n_undefined}
