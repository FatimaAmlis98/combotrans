"""Agreement statistics for comparing two sets of synergy measurements of the same units.

Used by the pre-specified validation analyses (V8–V10) and available to users comparing
their own replicate screens:

* :func:`wilson` — Wilson score interval for a proportion;
* :func:`cohen_kappa` — Cohen's κ for categorical calls;
* :func:`spearman` — Spearman ρ that returns ``None`` instead of NaN;
* :func:`replication_rate` — share of one screen's synergy calls repeated in the other;
* :func:`cluster_bootstrap` — percentile CIs resampling whole clusters (e.g. all units of a
  combination), with the option to evaluate several statistics on the *same* resamples so
  paired differences can be bootstrapped.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
from scipy.stats import spearmanr

CALLS = ("antagonism", "additive", "synergy")
Stat = Callable[[np.ndarray], float | None]


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float | None, float | None]:
    """Wilson score 95 % interval for k successes out of n (``(None, None)`` if n = 0)."""
    if n == 0:
        return None, None
    p = k / n
    den = 1 + z ** 2 / n
    centre = (p + z ** 2 / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return float(centre - half), float(centre + half)


def cohen_kappa(a: np.ndarray, b: np.ndarray, categories: Sequence[str] = CALLS
                ) -> float | None:
    """Cohen's κ between two arrays of category labels (``None`` if undefined)."""
    a, b = np.asarray(a), np.asarray(b)
    if len(a) == 0:
        return None
    po = float(np.mean(a == b))
    pe = float(sum(np.mean(a == c) * np.mean(b == c) for c in categories))
    return None if pe == 1 else (po - pe) / (1 - pe)


def spearman(x: np.ndarray, y: np.ndarray) -> float | None:
    if len(x) < 3:
        return None
    r = spearmanr(x, y).statistic
    return float(r) if np.isfinite(r) else None


def replication_rate(a: np.ndarray, b: np.ndarray, call: str = "synergy") -> float | None:
    """Among units called ``call`` in a, the share also called ``call`` in b."""
    a, b = np.asarray(a), np.asarray(b)
    m = a == call
    return float(np.mean(b[m] == call)) if m.any() else None


def cluster_bootstrap(clusters: np.ndarray, stats: Stat | dict[str, Stat], *, seed: int,
                      n: int = 2000, min_valid: float = 0.9
                      ) -> list[float | None] | dict[str, list[float | None]]:
    """Percentile 95 % CI(s) resampling whole clusters with replacement.

    ``clusters`` labels each row; each statistic takes an integer row-index array. With a
    dict of statistics, all are evaluated on the same resamples (so a statistic that is a
    paired difference gets a valid paired CI). A CI is ``[None, None]`` when fewer than
    ``min_valid`` of the resamples give a finite value.
    """
    single = not isinstance(stats, dict)
    funcs: dict[str, Stat] = {"_": stats} if single else stats  # type: ignore[dict-item]
    rng = np.random.default_rng(seed)
    _, inverse = np.unique(clusters, return_inverse=True)
    members = [np.flatnonzero(inverse == g) for g in range(inverse.max() + 1)]
    vals: dict[str, list[float]] = {k: [] for k in funcs}
    for _ in range(n):
        pick = rng.integers(0, len(members), len(members))
        idx = np.concatenate([members[i] for i in pick])
        for k, f in funcs.items():
            v = f(idx)
            if v is not None and np.isfinite(v):
                vals[k].append(v)
    out = {k: ([float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
               if len(v) >= n * min_valid else [None, None]) for k, v in vals.items()}
    return out["_"] if single else out
