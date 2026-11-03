"""Bootstrap uncertainty for summary synergy and efficacy scores.

Resampling unit = **biological replicate** (whole replicate dose matrices are resampled with
replacement). Technical replicates are never treated as independent units. Monotherapy fits
are re-estimated in every resample so that curve-fitting uncertainty propagates into
Loewe/ZIP.

Justification and limits: a non-parametric percentile bootstrap is only computed when at
least ``min_bio_replicates`` biological replicates exist. With fewer than ~5 replicates the
bootstrap distribution is coarse (there are only C(2n-1, n) distinct resamples) and
percentile intervals are known to under-cover; this is reported in ``warnings``.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from combotrans.efficacy.matrix import DoseMatrix


@dataclass
class BootstrapResult:
    estimate: float | None
    ci_low: float | None
    ci_high: float | None
    se: float | None
    n_resamples: int
    n_units: int
    confidence: float
    estimable: bool
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return self.__dict__.copy()


def bootstrap_statistic(
    m: DoseMatrix,
    statistic: Callable[[np.ndarray], float],
    n_resamples: int = 1000,
    confidence: float = 0.95,
    seed: int = 0,
    min_bio_replicates: int = 2,
) -> BootstrapResult:
    units = m.bio_units
    est = statistic(m.mean)
    est = None if est is None or not np.isfinite(est) else float(est)
    if len(units) < min_bio_replicates:
        return BootstrapResult(est, None, None, None, 0, len(units), confidence, False,
                               [f"Only {len(units)} biological replicate(s): bootstrap CI not "
                                "estimable (technical replicates are not independent)."])
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_resamples):
        draw = list(rng.choice(units, size=len(units), replace=True))
        mat = m.matrix_for_units(draw)
        try:
            v = statistic(mat)
        except Exception:  # noqa: BLE001 - a failed resample (e.g. curve fit) is recorded
            v = np.nan
        vals.append(v)
    arr = np.asarray(vals, dtype=float)
    ok = arr[np.isfinite(arr)]
    warn = []
    if len(units) < 5:
        warn.append(f"Only {len(units)} biological replicates: percentile bootstrap intervals "
                    "are coarse and may under-cover.")
    if len(ok) < 0.9 * n_resamples:
        warn.append(f"{n_resamples - len(ok)} resamples failed (e.g. curve-fit failure).")
    if len(ok) < 20:
        return BootstrapResult(est, None, None, None, n_resamples, len(units), confidence, False,
                               warn + ["Too few successful resamples for an interval."])
    alpha = (1 - confidence) / 2
    return BootstrapResult(est, float(np.quantile(ok, alpha)), float(np.quantile(ok, 1 - alpha)),
                           float(np.std(ok, ddof=1)), n_resamples, len(units), confidence, True,
                           warn)
