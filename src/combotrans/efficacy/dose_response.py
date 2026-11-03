"""Dose-response modelling with the four-parameter log-logistic (4PL / Hill) model.

Model (inhibition scale, x > 0)::

    y(x) = bottom + (top - bottom) / (1 + (EC50 / x) ** hill)

* ``bottom``  response at zero dose (fixed to 0 for vehicle-normalised data by default)
* ``top``     maximal response (upper asymptote)
* ``EC50``    concentration giving a response halfway between bottom and top (relative EC50)
* ``hill``    slope (> 0 for inhibition increasing with dose)

The *absolute* IC50 (concentration giving 50 % inhibition) is reported separately and is
**censored** (returned as ``None`` with a direction flag) when 50 % inhibition is not reached
within the fitted asymptotes or lies outside the tested concentration range.

Fitting: non-linear least squares (``scipy.optimize.curve_fit``, Trust Region Reflective)
on log10(EC50) for numerical stability, from several starting points; the best (lowest SSE)
converged fit is kept. Diagnostics: R², RMSE, AIC, approximate standard errors from the
Jacobian-based covariance, and whether EC50 lies inside the tested range.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import OptimizeWarning, curve_fit

from combotrans.core.exceptions import CurveFitError


def hill4(x: np.ndarray, bottom: float, top: float, ec50: float, hill: float) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        out = bottom + (top - bottom) / (1.0 + (ec50 / np.where(x > 0, x, np.nan)) ** hill)
    return np.where(x > 0, out, bottom)


def hill4_inverse(y: float | np.ndarray, bottom: float, top: float, ec50: float, hill: float):
    """Concentration producing response ``y``; NaN where y is outside (bottom, top)."""
    y = np.asarray(y, dtype=float)
    lo, hi = min(bottom, top), max(bottom, top)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = (y - bottom) / (top - y)
        x = ec50 * ratio ** (1.0 / hill)
    return np.where((y > lo) & (y < hi), x, np.nan)


@dataclass
class DoseResponseFit:
    bottom: float
    top: float
    ec50: float
    hill: float
    se: dict[str, float]
    r2: float
    rmse: float
    aic: float
    n: int
    conc_min: float
    conc_max: float
    fixed: dict[str, float] = field(default_factory=dict)
    converged: bool = True
    warnings: list[str] = field(default_factory=list)

    def predict(self, x: np.ndarray | float) -> np.ndarray:
        return hill4(np.asarray(x, dtype=float), self.bottom, self.top, self.ec50, self.hill)

    def inverse(self, y: float | np.ndarray) -> np.ndarray:
        return hill4_inverse(y, self.bottom, self.top, self.ec50, self.hill)

    @property
    def ec50_in_range(self) -> bool:
        return self.conc_min <= self.ec50 <= self.conc_max

    def absolute_ic(self, level: float = 0.5) -> tuple[float | None, str]:
        """Concentration giving ``level`` inhibition.

        Returns (value, qualifier) where qualifier is "=" (estimated within tested range),
        ">" (not reached up to the highest tested concentration: right-censored),
        "<" (already exceeded at the lowest tested concentration: left-censored) or
        "undefined" (level outside the fitted asymptotes).
        """
        x = float(self.inverse(level))
        if np.isnan(x):
            if self.top <= level:
                return None, ">"
            return None, "undefined"
        if x > self.conc_max:
            return None, ">"
        if x < self.conc_min:
            return None, "<"
        return x, "="

    def is_acceptable(self, min_r2: float = 0.8) -> bool:
        return self.converged and self.r2 >= min_r2

    def to_dict(self) -> dict:
        ic50, q = self.absolute_ic(0.5)
        return dict(bottom=self.bottom, top=self.top, ec50=self.ec50, hill=self.hill,
                    se=self.se, r2=self.r2, rmse=self.rmse, aic=self.aic, n=self.n,
                    conc_min=self.conc_min, conc_max=self.conc_max, fixed=self.fixed,
                    converged=self.converged, ec50_in_range=self.ec50_in_range,
                    absolute_ic50=ic50, absolute_ic50_qualifier=q, warnings=self.warnings)


def fit_hill(
    conc: np.ndarray,
    response: np.ndarray,
    fix_bottom: float | None = 0.0,
    fix_top: float | None = None,
    hill_bounds: tuple[float, float] = (0.1, 10.0),
    top_bounds: tuple[float, float] = (0.0, 1.5),
    max_iterations: int = 10000,
    max_starts: int = 9,
) -> DoseResponseFit:
    """Fit a 4PL model to (conc, response) with optional fixed bottom/top.

    Zero-dose points are used only when ``bottom`` is free (they inform the baseline).
    Raises :class:`CurveFitError` if there are too few distinct positive concentrations for
    the number of free parameters or if no starting point converges.
    """
    x = np.asarray(conc, dtype=float)
    y = np.asarray(response, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x >= 0)
    x, y = x[ok], y[ok]
    pos = x > 0
    n_free = 2 + (fix_bottom is None) + (fix_top is None)
    n_unique = len(np.unique(x[pos]))
    if n_unique < max(3, n_free - 1) or len(x[pos]) < n_free:
        raise CurveFitError(
            f"Insufficient dose levels for a dose-response fit ({n_unique} distinct positive "
            f"concentrations, {n_free} free parameters)")
    xf, yf = (x, y) if fix_bottom is None else (x[pos], y[pos])
    cmin, cmax = float(x[pos].min()), float(x[pos].max())

    def model(xx, *p):
        it = iter(p)
        b = fix_bottom if fix_bottom is not None else next(it)
        t = fix_top if fix_top is not None else next(it)
        log_ec50 = next(it)
        h = next(it)
        return hill4(xx, b, t, 10.0 ** log_ec50, h)

    lo, hi, names = [], [], []
    if fix_bottom is None:
        lo.append(-0.5)
        hi.append(0.5)
        names.append("bottom")
    if fix_top is None:
        lo.append(top_bounds[0])
        hi.append(top_bounds[1])
        names.append("top")
    lo += [np.log10(cmin) - 3, hill_bounds[0]]
    hi += [np.log10(cmax) + 3, hill_bounds[1]]
    names += ["log10_ec50", "hill"]

    best = None
    y_top_guess = float(np.clip(np.nanmax(yf), top_bounds[0] + 1e-6, top_bounds[1] - 1e-6))
    log_mid = (np.log10(cmin) + np.log10(cmax)) / 2
    starts = []
    for h in (1.0, 2.5, 0.5):
        for le in (log_mid, np.log10(cmin), np.log10(cmax)):
            p0 = []
            if fix_bottom is None:
                p0.append(float(np.clip(np.nanmin(yf), -0.49, 0.49)))
            if fix_top is None:
                p0.append(max(y_top_guess, 0.05) if top_bounds[0] < 0.05 else
                          (top_bounds[0] + top_bounds[1]) / 2)
            p0 += [le, h]
            starts.append(p0)
    starts = starts[:max(1, max_starts)]
    sst_f = float(np.sum((yf - yf.mean()) ** 2))
    for n_tried, p0 in enumerate(starts):
        # early stop: after the first three starts, accept an essentially perfect fit
        if best is not None and n_tried >= 3 and sst_f > 0 and best[0] / sst_f < 0.02:
            break
        p0 = [float(np.clip(v, a + 1e-9, b - 1e-9)) for v, a, b in zip(p0, lo, hi, strict=True)]
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", OptimizeWarning)
                warnings.simplefilter("ignore", RuntimeWarning)
                popt, pcov = curve_fit(model, xf, yf, p0=p0, bounds=(lo, hi), method="trf",
                                       maxfev=max_iterations)
        except (RuntimeError, ValueError):
            continue
        sse = float(np.sum((model(xf, *popt) - yf) ** 2))
        if best is None or sse < best[0] - 1e-12:
            best = (sse, popt, pcov)
    if best is None:
        raise CurveFitError("Dose-response fit did not converge from any starting point")
    sse, popt, pcov = best
    params = dict(zip(names, popt, strict=True))
    perr = np.sqrt(np.clip(np.diag(pcov), 0, np.inf)) if np.all(np.isfinite(pcov)) else \
        np.full(len(popt), np.nan)
    se = {k: float(v) for k, v in zip(names, perr, strict=True)}
    n = len(xf)
    sst = float(np.sum((yf - yf.mean()) ** 2))
    r2 = 1.0 - sse / sst if sst > 0 else (1.0 if sse < 1e-12 else 0.0)
    k = len(popt)
    aic = n * np.log(max(sse / n, 1e-300)) + 2 * k
    msgs = []
    at_bound = [nm for nm, v, a, b in zip(names, popt, lo, hi, strict=True)
                if np.isclose(v, a, atol=1e-6) or np.isclose(v, b, atol=1e-6)]
    if at_bound:
        msgs.append(f"parameters at bounds: {', '.join(at_bound)}")
    fit = DoseResponseFit(
        bottom=float(fix_bottom if fix_bottom is not None else params["bottom"]),
        top=float(fix_top if fix_top is not None else params["top"]),
        ec50=float(10.0 ** params["log10_ec50"]),
        hill=float(params["hill"]),
        se=se, r2=float(r2), rmse=float(np.sqrt(sse / n)), aic=float(aic), n=n,
        conc_min=cmin, conc_max=cmax,
        fixed={k2: v for k2, v in (("bottom", fix_bottom), ("top", fix_top)) if v is not None},
        warnings=msgs,
    )
    if not fit.ec50_in_range:
        fit.warnings.append("EC50 outside tested concentration range (extrapolated)")
    return fit
