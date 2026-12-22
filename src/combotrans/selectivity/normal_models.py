"""Identification of non-malignant comparator models for a drug pair."""

from __future__ import annotations

import pandas as pd


def normal_models_for_pair(df: pd.DataFrame, drug_a: str, drug_b: str) -> pd.DataFrame:
    """Normal-model cell lines with any measurement of the pair or of either single agent.

    Returns one row per normal cell line with flags for combination / monotherapy coverage.
    """
    n = df[(df["model_type"] == "normal") & (df["control_type"] == "none")]
    if n.empty:
        return pd.DataFrame(columns=["cell_line", "tissue", "has_combination", "has_mono_a",
                                     "has_mono_b", "assays", "durations_h",
                                     "response_types"])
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
        rows.append(dict(cell_line=cl, tissue=str(g["tissue"].iloc[0]),
                         has_combination=has_combo, has_mono_a=mono(drug_a),
                         has_mono_b=mono(drug_b),
                         assays="|".join(sorted(set(map(str, g["assay"])))),
                         durations_h="|".join(sorted({f"{x:g}" for x in g["duration_h"].dropna()})),
                         response_types="|".join(
                             sorted(set(map(str, g["response_type"]))))))
    return pd.DataFrame(rows)
