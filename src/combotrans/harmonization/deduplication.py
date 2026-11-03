"""Duplicate detection and canonical drug-pair ordering.

* **Exact duplicates**: identical measurement content (all scientific fields) — typically the
  same record imported twice or re-published by an aggregator.
* **Pair ordering**: a combination (A, B) is identified by the unordered pair; rows are
  re-oriented so that ``drug_a < drug_b`` lexicographically, swapping concentrations and
  sequential schedules consistently. Monotherapy rows keep the drug in ``drug_a``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from combotrans.core.enums import Schedule
from combotrans.core.provenance import stable_hash
from combotrans.harmonization.schedules import swap_schedule

CONTENT_FIELDS = [
    "cell_line", "drug_a", "drug_b", "conc_a_um", "conc_b_um", "schedule", "duration_h",
    "assay", "inhibition", "bio_replicate", "tech_replicate", "plate",
]


def combination_id(drug_a: str, drug_b: str) -> str:
    """Stable identifier for an unordered drug pair, e.g. ``COMB-1a2b3c4d``."""
    a, b = sorted([str(drug_a), str(drug_b)])
    return "COMB-" + stable_hash([a, b])[:8]


def orient_pairs(df: pd.DataFrame) -> pd.DataFrame:
    """Re-orient rows so the pair is in canonical (sorted) order. Returns a copy."""
    df = df.copy()
    a = df["drug_a"].fillna("").astype(str)
    b = df["drug_b"].fillna("").astype(str)
    # monotherapy of B stored in drug_b only -> move to drug_a
    mono_b = (a == "") & (b != "")
    swap = ((a != "") & (b != "") & (a > b)) | mono_b
    if swap.any():
        for x, y in (("drug_a", "drug_b"), ("drug_a_original", "drug_b_original"),
                     ("conc_a_um", "conc_b_um"), ("conc_a_original", "conc_b_original")):
            if x in df and y in df:
                df.loc[swap, [x, y]] = df.loc[swap, [y, x]].to_numpy()
        if "schedule" in df:
            df.loc[swap, "schedule"] = df.loc[swap, "schedule"].map(
                lambda s: swap_schedule(Schedule(s)).value)
    return df


def find_exact_duplicates(df: pd.DataFrame) -> pd.Series:
    """Boolean mask marking rows that duplicate an earlier row on all content fields."""
    cols = [c for c in CONTENT_FIELDS if c in df.columns]
    rounded = df[cols].copy()
    for c in ("conc_a_um", "conc_b_um", "inhibition", "duration_h"):
        if c in rounded:
            rounded[c] = np.round(pd.to_numeric(rounded[c], errors="coerce").astype(float), 9)
    return rounded.duplicated(keep="first")


def experiment_fingerprint(df_exp: pd.DataFrame) -> str:
    """Fingerprint of an experiment's measurement vector (to detect re-published copies)."""
    cols = ["conc_a_um", "conc_b_um", "inhibition"]
    sub = df_exp[cols].astype(float).round(6).sort_values(cols)
    return stable_hash(sub.to_numpy().tolist())
