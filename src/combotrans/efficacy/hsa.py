"""Highest Single Agent (HSA; Gaddum's non-interaction).

Expected response = the larger of the two monotherapy responses at the doses used::

    E_HSA(a, b) = max(E_A(a), E_B(b))

Synergy (percentage points) = 100 * (observed - E_HSA). A positive HSA score means the
combination beats the better single agent at those doses ("combination benefit"); it is the
least stringent reference model and is not a test of pharmacological interaction.

Reference: Berenbaum MC. Pharmacol Rev 1989;41:93-141; Tan X et al. Bioinformatics 2012.
"""

from __future__ import annotations

import numpy as np

from combotrans.efficacy.matrix import DoseMatrix


def hsa_matrix(m: DoseMatrix, mean: np.ndarray | None = None) -> tuple[np.ndarray, dict]:
    mat = m.mean if mean is None else mean
    expected = np.maximum(mat[:, 0][:, None], mat[0, :][None, :])
    syn = 100.0 * (mat - expected)
    syn[0, :] = 0.0
    syn[:, 0] = 0.0
    return syn, {"expected": expected}
