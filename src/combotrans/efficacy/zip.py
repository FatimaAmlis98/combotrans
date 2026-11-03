"""Zero Interaction Potency (ZIP).

Following Yadav B et al. (Comput Struct Biotechnol J 2015;13:504-513) and the SynergyFinder
implementation (Ianevski A et al. Bioinformatics 2017; Nucleic Acids Res 2020/2022):

1. Fit each monotherapy with a log-logistic model (bottom fixed at 0) → ŷ_A(a), ŷ_B(b).
2. ZIP expectation (assumes the drugs do not change each other's potency)::

       y_ZIP(a, b) = ŷ_A(a) + ŷ_B(b) - ŷ_A(a) ŷ_B(b)

3. Observed potency shift: for each fixed dose b_j > 0 fit the response of A across a > 0
   with the *lower asymptote fixed at ŷ_B(b_j)* (slope, EC50 and upper asymptote free, as
   in SynergyFinder; the original paper fixes the top at 1 — selectable with
   ``top_mode="fixed"``). Repeat for fixed a_i. The fitted combination surface is the
   average of the two directional fits.
4. δ(a, b) = 100 * (fitted surface - y_ZIP) in percentage points.

Where a directional fit fails (too few doses or non-convergence) the observed value is used
for that row/column and the number of such fallbacks is reported.

Validation: data generated exactly under the ZIP null (Bliss independence of two
log-logistic curves) give δ ≈ 0 (tests/scientific_validation/test_synergy_references.py).
Numerical results are expected to be close to, but not bit-identical with, SynergyFinder,
which uses the R ``drc`` package and different starting values.
"""

from __future__ import annotations

import numpy as np

from combotrans.core.exceptions import CurveFitError
from combotrans.efficacy.dose_response import DoseResponseFit, fit_hill
from combotrans.efficacy.matrix import DoseMatrix


def _directional_fit(conc: np.ndarray, resp: np.ndarray, lower: float, top_mode: str,
                     hill_bounds: tuple[float, float]) -> np.ndarray | None:
    ok = np.isfinite(resp)
    if ok.sum() < 3:
        return None
    lower_c = float(np.clip(lower, 0.0, 0.999))
    try:
        fit = fit_hill(conc[ok], resp[ok], fix_bottom=lower_c,
                       fix_top=1.0 if top_mode == "fixed" else None,
                       top_bounds=(lower_c, 1.5), hill_bounds=hill_bounds, max_starts=3)
    except CurveFitError:
        return None
    return fit.predict(conc)


def zip_matrix(
    m: DoseMatrix,
    fit_a: DoseResponseFit | None,
    fit_b: DoseResponseFit | None,
    mean: np.ndarray | None = None,
    top_mode: str = "free",
    hill_bounds: tuple[float, float] = (0.1, 10.0),
) -> tuple[np.ndarray, dict]:
    if fit_a is None or fit_b is None:
        raise CurveFitError("ZIP requires acceptable monotherapy fits for both drugs")
    mat = m.mean if mean is None else mean
    ya = fit_a.predict(m.conc_a)  # fitted monotherapy A at each conc_a (index 0 -> 0)
    yb = fit_b.predict(m.conc_b)
    expected = ya[:, None] + yb[None, :] - ya[:, None] * yb[None, :]

    na, nb = mat.shape
    fit_rows = np.full_like(mat, np.nan)  # A varies, B fixed
    fit_cols = np.full_like(mat, np.nan)  # B varies, A fixed
    fallbacks = 0
    for j in range(1, nb):
        pred = _directional_fit(m.conc_a[1:], mat[1:, j], yb[j], top_mode, hill_bounds)
        if pred is None:
            fallbacks += 1
            fit_rows[1:, j] = mat[1:, j]
        else:
            fit_rows[1:, j] = pred
    for i in range(1, na):
        pred = _directional_fit(m.conc_b[1:], mat[i, 1:], ya[i], top_mode, hill_bounds)
        if pred is None:
            fallbacks += 1
            fit_cols[i, 1:] = mat[i, 1:]
        else:
            fit_cols[i, 1:] = pred
    fitted = (fit_rows + fit_cols) / 2.0
    delta = 100.0 * (fitted - expected)
    delta[0, :] = 0.0
    delta[:, 0] = 0.0
    delta[~np.isfinite(mat)] = np.nan
    return delta, {"expected": expected, "fitted_surface": fitted,
                   "n_directional_fit_fallbacks": fallbacks, "top_mode": top_mode}
