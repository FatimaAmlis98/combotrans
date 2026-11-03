"""Random-effects meta-analysis of study-level effects.

Inputs: effects y_i with sampling variances v_i (i = 1..k).

Fixed-effect (inverse variance): w_i = 1/v_i, μ_FE = Σ w_i y_i / Σ w_i.
Cochran's Q = Σ w_i (y_i − μ_FE)²,  df = k − 1.
DerSimonian–Laird between-study variance::

    τ² = max(0, (Q − df) / (Σw − Σw² / Σw))

Random-effects weights w*_i = 1 / (v_i + τ²); μ_RE = Σ w*_i y_i / Σ w*_i; SE = (Σ w*_i)^-½.
I² = max(0, (Q − df) / Q) (Higgins & Thompson 2002).

Confidence interval: Wald (normal) or Hartung–Knapp–Sidik–Jonkman (HKSJ, default)::

    q = Σ w*_i (y_i − μ_RE)² / (k − 1);  SE_HK = sqrt(q / Σ w*_i);  CI = μ ± t_{k−1} SE_HK

HKSJ has better coverage for small k (IntHout et al. BMC Med Res Methodol 2014). A
prediction interval μ ± t_{k−2} sqrt(τ² + SE²) is reported when k ≥ 3.

Validated against ``statsmodels.stats.meta_analysis.combine_effects`` in
tests/scientific_validation/test_meta_analysis_reference.py.

Pooling is only meaningful when effects measure the same quantity under comparable
conditions; callers stratify by schedule and metric before calling this function.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy import stats


@dataclass
class MetaAnalysisResult:
    k: int
    mu_fixed: float
    mu_random: float
    se_random: float
    ci_low: float
    ci_high: float
    ci_method: str
    tau2: float
    q: float
    q_pvalue: float
    i2: float
    prediction_low: float | None
    prediction_high: float | None

    def to_dict(self) -> dict:
        return asdict(self)


def random_effects(y, v, ci_method: str = "HKSJ", alpha: float = 0.05) -> MetaAnalysisResult:
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    if len(y) != len(v) or len(y) < 2:
        raise ValueError("At least two studies with effects and variances are required")
    if np.any(v <= 0) or not np.all(np.isfinite(v)):
        raise ValueError("Sampling variances must be positive and finite")
    k = len(y)
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    ws = 1.0 / (v + tau2)
    mu = float(np.sum(ws * y) / np.sum(ws))
    se = float(np.sqrt(1.0 / np.sum(ws)))
    if ci_method.upper() == "HKSJ":
        qhk = float(np.sum(ws * (y - mu) ** 2) / df)
        se_ci = float(np.sqrt(qhk / np.sum(ws)))
        crit = stats.t.ppf(1 - alpha / 2, df)
    else:
        se_ci, crit = se, stats.norm.ppf(1 - alpha / 2)
    i2 = max(0.0, (q - df) / q) if q > 0 else 0.0
    pl = ph = None
    if k >= 3:
        tp = stats.t.ppf(1 - alpha / 2, k - 2)
        half = tp * np.sqrt(tau2 + se ** 2)
        pl, ph = mu - half, mu + half
    return MetaAnalysisResult(k, mu_fe, mu, se, mu - crit * se_ci, mu + crit * se_ci,
                              ci_method.upper(), tau2, q, float(stats.chi2.sf(q, df)), i2,
                              None if pl is None else float(pl),
                              None if ph is None else float(ph))
