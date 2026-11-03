"""Simple pharmacokinetic models used for *exposure-duration context only*.

These functions are not dose calculators and are not used to predict patient exposure.
They answer one narrow question: given a reported human Cmax and half-life, for how long per
dosing interval might plasma concentrations stay above an in-vitro effective concentration?

One-compartment, first-order elimination after the peak::

    k = ln(2) / t_half
    C(t) = Cmax · exp(-k t)            (t measured from Tmax)

Steady state with dosing interval τ (superposition, linear PK)::

    Cmin,ss = Cmax,ss · exp(-k τ)
    time above threshold per interval = ln(Cmax,ss / C*) / k, bounded to [0, τ]

Assumptions (all must be acceptable for the result to be meaningful):
linear (dose-proportional) PK; mono-exponential decline (no distribution phase);
absorption phase ignored (time before Tmax not counted → conservative); plasma is the
relevant compartment; the reported Cmax is at steady state when ``steady_state=True``.
The functions refuse to run when inputs are missing — they never substitute defaults.
"""

from __future__ import annotations

import math

import numpy as np

from combotrans.core.exceptions import InsufficientDataError


def elimination_rate(t_half_h: float) -> float:
    if t_half_h is None or not t_half_h > 0:
        raise InsufficientDataError("A positive half-life is required")
    return math.log(2) / t_half_h


def concentration_after_peak(cmax: float, t_half_h: float, t_h: float | np.ndarray):
    return cmax * np.exp(-elimination_rate(t_half_h) * np.asarray(t_h, dtype=float))


def accumulation_ratio(t_half_h: float, tau_h: float) -> float:
    """R = 1 / (1 - exp(-k τ)); Cmax,ss = R · Cmax(single dose) under linear PK."""
    k = elimination_rate(t_half_h)
    if not tau_h > 0:
        raise InsufficientDataError("A positive dosing interval is required")
    return 1.0 / (1.0 - math.exp(-k * tau_h))


def time_above_single_dose(cmax: float, t_half_h: float, threshold: float) -> float:
    """Hours after Tmax during which C(t) > threshold after a single dose."""
    if threshold <= 0:
        raise ValueError("threshold must be positive")
    if cmax <= threshold:
        return 0.0
    return math.log(cmax / threshold) / elimination_rate(t_half_h)


def time_above_steady_state(cmax_ss: float, t_half_h: float, tau_h: float, threshold: float
                            ) -> dict:
    """Time above threshold per dosing interval at steady state."""
    k = elimination_rate(t_half_h)
    cmin_ss = cmax_ss * math.exp(-k * tau_h)
    if threshold <= cmin_ss:
        t = tau_h
    elif threshold >= cmax_ss:
        t = 0.0
    else:
        t = math.log(cmax_ss / threshold) / k
    return {"cmax_ss": cmax_ss, "cmin_ss": cmin_ss, "time_above_h": t,
            "fraction_of_interval": t / tau_h, "tau_h": tau_h}


def time_above_profile(times_h: np.ndarray, conc: np.ndarray, threshold: float) -> float:
    """Time above threshold from an observed concentration-time profile (linear interpolation
    between samples; crossings located by linear interpolation)."""
    t = np.asarray(times_h, dtype=float)
    c = np.asarray(conc, dtype=float)
    order = np.argsort(t)
    t, c = t[order], c[order]
    total = 0.0
    for i in range(len(t) - 1):
        t0, t1, c0, c1 = t[i], t[i + 1], c[i], c[i + 1]
        above0, above1 = c0 > threshold, c1 > threshold
        if above0 and above1:
            total += t1 - t0
        elif above0 != above1:
            tc = t0 + (threshold - c0) * (t1 - t0) / (c1 - c0)
            total += (tc - t0) if above0 else (t1 - tc)
    return float(total)


def auc_trapezoid(times_h: np.ndarray, conc: np.ndarray) -> float:
    t = np.asarray(times_h, dtype=float)
    c = np.asarray(conc, dtype=float)
    o = np.argsort(t)
    return float(np.trapezoid(c[o], t[o]))
