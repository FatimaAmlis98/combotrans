"""Bliss independence.

For fractional inhibitions E_A and E_B of the monotherapies at the doses used in the
combination, the expected combined inhibition under probabilistic independence is::

    E_AB = E_A + E_B - E_A * E_B

Synergy (percentage points) = 100 * (observed - E_AB). Positive = more inhibition than
expected (synergy), negative = less (antagonism).

Assumptions / failure conditions
--------------------------------
* E_A, E_B must be probabilities in [0, 1]. Values outside (noise, growth stimulation, or
  NCI cytotoxicity > 1) are clipped for the expectation and the number of clipped values is
  reported.
* Uses *observed* monotherapy responses at the exact tested doses — no curve fitting, so it
  is applicable to sparse/anchored designs where Loewe/ZIP are not.

Reference: Bliss CI. Ann Appl Biol 1939;26:585-615.
"""

from __future__ import annotations

import numpy as np

from combotrans.efficacy.matrix import DoseMatrix


def bliss_expected(e_a: np.ndarray, e_b: np.ndarray) -> np.ndarray:
    e_a = np.asarray(e_a, dtype=float)
    e_b = np.asarray(e_b, dtype=float)
    return e_a + e_b - e_a * e_b


def bliss_matrix(m: DoseMatrix, mean: np.ndarray | None = None) -> tuple[np.ndarray, dict]:
    """Return (synergy matrix in percentage points, info). Monotherapy cells are 0 by definition."""
    mat = m.mean if mean is None else mean
    mono_a = mat[:, 0]
    mono_b = mat[0, :]
    n_clipped = int(np.sum((mono_a < 0) | (mono_a > 1)) + np.sum((mono_b < 0) | (mono_b > 1)))
    expected = bliss_expected(np.clip(mono_a, 0, 1)[:, None], np.clip(mono_b, 0, 1)[None, :])
    syn = 100.0 * (mat - expected)
    syn[0, :] = 0.0
    syn[:, 0] = 0.0
    return syn, {"expected": expected, "n_clipped_monotherapy_values": n_clipped}
