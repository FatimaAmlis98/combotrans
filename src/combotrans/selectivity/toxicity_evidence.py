"""Explicit statements about what normal-cell evidence does and does not exist.

Rule: NO NORMAL-CELL DATA DOES NOT MEAN NO TOXICITY. This module generates specific
"missing experiment" descriptions instead of any favourable default.
"""

from __future__ import annotations

import pandas as pd


def missing_normal_evidence(drug_a: str, drug_b: str, cancer_cell_line: str,
                            tissue: str | None, normal_models: pd.DataFrame,
                            duration_h: float | None, assay: str | None) -> list[str]:
    cond = []
    if duration_h:
        cond.append(f"{duration_h:g} h exposure")
    if assay:
        cond.append(f"{assay} readout")
    cond_txt = f" under matched conditions ({', '.join(cond)})" if cond else ""
    tissue_txt = f" from {tissue} tissue" if tissue else ""
    if normal_models.empty:
        return [f"No non-malignant model has been tested with {drug_a}, {drug_b} or their "
                f"combination. Missing: matched normal-cell dose-response matrix of {drug_a} + "
                f"{drug_b}{tissue_txt}{cond_txt}, with both monotherapies, for comparison with "
                f"{cancer_cell_line}. Absence of data is not evidence of absence of toxicity."]
    msgs = []
    if not normal_models["has_combination"].any():
        lines = ", ".join(normal_models["cell_line"])
        msgs.append(f"Normal models ({lines}) were tested with single agents only; the "
                    f"combination {drug_a} + {drug_b} has not been tested in any non-malignant "
                    f"model. Monotherapy selectivity does not imply combination selectivity.")
    return msgs
