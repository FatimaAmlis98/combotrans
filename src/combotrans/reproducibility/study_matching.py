"""Study matching: enumerate experiments testing a drug pair and classify pairwise relations.

Pairwise match categories (most to least similar):

1. ``EXACT_REPLICATION`` — same cell line, schedule, exposure duration and assay.
2. ``SAME_PAIR_SAME_CELL_LINE`` — same cell line and schedule; duration or assay differ.
3. ``SAME_PAIR_DIFFERENT_MODEL`` — same schedule, different cell line.
4. ``SAME_PAIR_DIFFERENT_CONDITIONS`` — different treatment schedule.
5. ``RELATED_CONTEXT_ONLY`` — shares one drug and the model, not the pair (see
   :func:`related_context`).

None of these categories by itself implies *independence*; that is decided separately in
:mod:`experiment_independence`.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

from combotrans.core.enums import MatchCategory
from combotrans.harmonization.deduplication import experiment_fingerprint


def experiments_for_pair(df: pd.DataFrame, drug_a: str, drug_b: str,
                         model_type: str | None = "cancer") -> pd.DataFrame:
    d = df[(df["control_type"] == "none") & (df["conc_a_um"] > 0) & (df["conc_b_um"] > 0)]
    if "is_duplicate" in d:
        d = d[~d["is_duplicate"].astype(bool)]
    d = d[((d["drug_a"] == drug_a) & (d["drug_b"] == drug_b)) |
          ((d["drug_a"] == drug_b) & (d["drug_b"] == drug_a))]
    if model_type:
        d = d[d["model_type"] == model_type]
    rows = []
    for exp, g in d.groupby("experiment_id"):
        first = g.iloc[0]
        rows.append(dict(
            experiment_id=exp, dataset_id=first["dataset_id"], study_id=first["study_id"],
            publication=first.get("publication", ""), laboratory=first.get("laboratory", ""),
            parent_dataset=first.get("parent_dataset", ""), cell_line=first["cell_line"],
            tissue=first.get("tissue", ""), cancer_type=first.get("cancer_type", ""),
            schedule=first["schedule"],
            duration_h=float(first["duration_h"]) if pd.notna(first["duration_h"]) else np.nan,
            assay=first.get("assay", ""), n_measurements=len(g),
            conc_a_range=(float(g["conc_a_um"].min()), float(g["conc_a_um"].max())),
            conc_b_range=(float(g["conc_b_um"].min()), float(g["conc_b_um"].max())),
            fingerprint=experiment_fingerprint(g), is_synthetic=bool(g["is_synthetic"].any())))
    return pd.DataFrame(rows)


def classify_match(e1: dict, e2: dict, duration_tol_h: float = 1e-6) -> MatchCategory:
    if e1["schedule"] != e2["schedule"]:
        return MatchCategory.SAME_PAIR_DIFFERENT_CONDITIONS
    if e1["cell_line"] != e2["cell_line"]:
        return MatchCategory.SAME_PAIR_DIFFERENT_MODEL
    same_dur = (pd.isna(e1["duration_h"]) and pd.isna(e2["duration_h"])) or (
        abs(float(e1["duration_h"]) - float(e2["duration_h"])) <= duration_tol_h)
    if same_dur and (e1.get("assay") or "") == (e2.get("assay") or ""):
        return MatchCategory.EXACT_REPLICATION
    return MatchCategory.SAME_PAIR_SAME_CELL_LINE


def pairwise_matches(exps: pd.DataFrame) -> pd.DataFrame:
    rows = []
    recs = exps.to_dict("records")
    for e1, e2 in combinations(recs, 2):
        rows.append(dict(experiment_1=e1["experiment_id"], experiment_2=e2["experiment_id"],
                         category=classify_match(e1, e2).value))
    return pd.DataFrame(rows, columns=["experiment_1", "experiment_2", "category"])


def related_context(df: pd.DataFrame, drug_a: str, drug_b: str) -> pd.DataFrame:
    """Experiments sharing exactly one drug of the pair in a cell line where the pair was tested."""
    pair_lines = set(experiments_for_pair(df, drug_a, drug_b, None).get("cell_line", []))
    d = df[(df["control_type"] == "none") & (df["drug_a"] != "") & (df["drug_b"] != "") &
           df["cell_line"].isin(pair_lines)]
    one = ((d["drug_a"].isin([drug_a, drug_b])) ^ (d["drug_b"].isin([drug_a, drug_b])))
    d = d[one]
    if d.empty:
        return pd.DataFrame(columns=["drug_a", "drug_b", "cell_line", "experiment_id",
                                     "category"])
    out = d.groupby(["drug_a", "drug_b", "cell_line", "experiment_id"]).size().reset_index(
        name="n_measurements")
    out["category"] = MatchCategory.RELATED_CONTEXT_ONLY.value
    return out
