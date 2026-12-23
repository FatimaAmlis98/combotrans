"""Explicit statements about what normal-cell evidence does and does not exist.

Rule: NO NORMAL-CELL DATA DOES NOT MEAN NO TOXICITY. This module generates specific
"missing experiment" descriptions instead of any favourable default.

The experiment named here is deliberately NOT tissue-matched to the cancer model. The
dose-limiting toxicities of cancer medicines are frequently in tissues other than the
tumour's origin — bone marrow and gut epithelium above all, and especially so among the
overlapping toxicities of drugs with different mechanisms — so a tissue-matched normal model
measures the wrong compartment. The permitted comparator compartments are listed in
``configs/evidence_rules.yaml`` → ``selectivity.permitted_comparator_tissues``.

Basis: Adam Palmer (UNC Chapel Hill), December 2026; and Meyer CT et al. Rethinking the role
of synergy calculations in the next century of drug combination discovery. Med
2026;7(5):101103, doi:10.1016/j.medj.2026.101103.
"""

from __future__ import annotations

import pandas as pd

#: Why the requested readouts are haematopoietic and gut-epithelial rather than tissue-matched.
COMPARTMENT_RATIONALE = (
    "A haematopoietic readout (bone-marrow colony-forming units, or primary mononuclear "
    "cells) and a gut-epithelial readout are requested rather than a tissue-matched model, "
    "because the dose-limiting toxicities of cancer medicines are frequently in tissues other "
    "than the tumour's origin, and especially so among the overlapping toxicities of drugs "
    "with different mechanisms."
)


def missing_normal_evidence(drug_a: str, drug_b: str, cancer_cell_line: str,
                            tissue: str | None, normal_models: pd.DataFrame,
                            duration_h: float | None, assay: str | None) -> list[str]:
    """Name the specific missing experiment.

    ``tissue`` is the cancer model's tissue. It is recorded in the gap details but does NOT
    shape the requested comparator: see the module docstring.
    """
    cond = []
    if duration_h:
        cond.append(f"{duration_h:g} h exposure")
    if assay:
        cond.append(f"{assay} readout")
    cond_txt = f" under matched conditions ({', '.join(cond)})" if cond else ""
    if normal_models.empty:
        return [f"No non-malignant model has been tested with {drug_a}, {drug_b} or their "
                f"combination. Missing: normal-cell dose-response matrix of {drug_a} + "
                f"{drug_b} on a haematopoietic readout (bone-marrow colony-forming units, or "
                f"primary mononuclear cells) and on a gut-epithelial readout"
                f"{cond_txt}, with both monotherapies, for comparison with "
                f"{cancer_cell_line}. {COMPARTMENT_RATIONALE} Absence of data is not evidence "
                f"of absence of toxicity."]
    msgs = []
    if not normal_models["has_combination"].any():
        lines = ", ".join(normal_models["cell_line"])
        msgs.append(f"Normal models ({lines}) were tested with single agents only; the "
                    f"combination {drug_a} + {drug_b} has not been tested in any non-malignant "
                    f"model. Monotherapy selectivity does not imply combination selectivity.")
    return msgs
