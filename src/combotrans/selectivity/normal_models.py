"""Identification of non-malignant comparator models for a drug pair.

Comparators are **partitioned**, never filtered. A non-malignant model whose tissue is not one
of the permitted comparator compartments (``configs/evidence_rules.yaml`` →
``selectivity.permitted_comparator_tissues``) is still returned and still scored; it is marked
``in_permitted_compartment = False`` so the engine can report it as context rather than let it
set the selectivity status. See that config block for why the permitted compartments are
haematopoietic and gut-epithelial rather than tissue-matched.
"""

from __future__ import annotations

import pandas as pd

from combotrans.config import evidence_rules

COLUMNS = ["cell_line", "tissue", "has_combination", "has_mono_a", "has_mono_b", "assays",
           "durations_h", "response_types", "in_permitted_compartment"]


def permitted_comparator_tissues() -> list[str]:
    """Permitted non-malignant comparator compartments, from the versioned rule set."""
    return list(evidence_rules()["selectivity"].get("permitted_comparator_tissues") or [])


def is_permitted_comparator(tissue: str | None,
                            permitted: list[str] | None = None) -> bool:
    """Whether a comparator's tissue is in a permitted compartment.

    An unknown or missing tissue is NOT permitted: absence of a tissue label is not evidence
    that the comparator measures the right compartment.
    """
    if permitted is None:
        permitted = permitted_comparator_tissues()
    if not permitted:
        return False
    t = str(tissue or "").strip().lower()
    if not t or t in {"nan", "none", "unknown"}:
        return False
    return any(p.strip().lower() in t for p in permitted)


def normal_models_for_pair(df: pd.DataFrame, drug_a: str, drug_b: str) -> pd.DataFrame:
    """Normal-model cell lines with any measurement of the pair or of either single agent.

    Returns one row per normal cell line with flags for combination / monotherapy coverage and
    for whether the model sits in a permitted comparator compartment.
    """
    n = df[(df["model_type"] == "normal") & (df["control_type"] == "none")]
    if n.empty:
        return pd.DataFrame(columns=COLUMNS)
    permitted = permitted_comparator_tissues()
    rows = []
    for cl, g in n.groupby("cell_line"):
        pair = ((g["drug_a"] == drug_a) & (g["drug_b"] == drug_b)) | \
               ((g["drug_a"] == drug_b) & (g["drug_b"] == drug_a))
        has_combo = bool((pair & (g["conc_a_um"] > 0) & (g["conc_b_um"] > 0)).any())

        def mono(d: str, g: pd.DataFrame = g) -> bool:
            return bool((((g["drug_a"] == d) & (g["conc_a_um"] > 0) & (g["conc_b_um"] == 0)) |
                         ((g["drug_b"] == d) & (g["conc_b_um"] > 0) & (g["conc_a_um"] == 0))
                         ).any())
        if not (has_combo or mono(drug_a) or mono(drug_b)):
            continue
        tissue = str(g["tissue"].iloc[0])
        rows.append(dict(cell_line=cl, tissue=tissue,
                         has_combination=has_combo, has_mono_a=mono(drug_a),
                         has_mono_b=mono(drug_b),
                         assays="|".join(sorted(set(map(str, g["assay"])))),
                         durations_h="|".join(sorted({f"{x:g}" for x in g["duration_h"].dropna()})),
                         response_types="|".join(
                             sorted(set(map(str, g["response_type"])))),
                         in_permitted_compartment=is_permitted_comparator(tissue, permitted)))
    if not rows:
        return pd.DataFrame(columns=COLUMNS)
    return pd.DataFrame(rows)
