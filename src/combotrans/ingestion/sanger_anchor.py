"""Sanger anchored combination screen — curve-level summary adapter.

Source: GDSC combinations portal (https://gdsc-combinations.depmap.sanger.ac.uk/), files
``<tissue>_anchor_combo.csv.gz``; Jaaks P et al. *Nature* 2022;603:166–173.

These files contain **curve-level summaries**, not well-level measurements: for each anchor
drug (fixed concentration) × library drug (7-point series) × cell line they report library
IC50/Emax, combination IC50/Emax, the Bliss-expected Emax and the differences. They are
therefore loaded as *study-level effects* (one row per anchor concentration) rather than
into the canonical measurement table, and can only be compared with quantities of the same
kind (e.g. Bliss excess at high concentration).

``Delta Emax`` = Bliss Emax − Combo Emax on the viability scale, i.e. how much more the
combination inhibits than Bliss predicts at the library drug's maximum concentration.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

COLUMNS = {
    "Cell Line name": "cell_line", "SDIM": "sanger_model_id", "Tissue": "tissue",
    "Cancer Type": "cancer_type", "Anchor Name": "anchor", "Anchor Conc": "anchor_conc_um",
    "Library Name": "library", "Maxc": "library_max_conc_um", "Library Emax": "library_emax",
    "Bliss Emax": "bliss_emax", "Combo Emax": "combo_emax", "Delta Emax": "delta_emax",
    "Delta Xmid": "delta_xmid", "Synergy?": "sanger_synergy_flag",
}


def name_key(x: str) -> str:
    """Case- and punctuation-insensitive key used for exact matching (no fuzzy matching)."""
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def read_anchor_summary(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    df.columns = [c.strip() for c in df.columns]
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"Sanger anchor file missing columns: {missing}")
    out = df[list(COLUMNS)].rename(columns=COLUMNS)
    out["bliss_excess_pp"] = 100.0 * out["delta_emax"]
    out["dataset_id"] = "sanger_anchor"
    out["publication"] = "doi:10.1038/s41586-022-04437-2"
    return out


def pair_cell_effects(summary: pd.DataFrame) -> pd.DataFrame:
    """Average Bliss excess per unordered drug pair × cell line (over anchor concentrations
    and both anchor/library orientations)."""
    s = summary.copy()
    s["drug_1"] = [min(a, b, key=name_key) for a, b in zip(s["anchor"], s["library"],
                                                            strict=True)]
    s["drug_2"] = [max(a, b, key=name_key) for a, b in zip(s["anchor"], s["library"],
                                                            strict=True)]
    g = s.groupby(["drug_1", "drug_2", "cell_line"])
    return g.agg(sanger_bliss_excess_pp=("bliss_excess_pp", "mean"),
                 n_curves=("bliss_excess_pp", "size"),
                 sanger_synergy_flag_any=("sanger_synergy_flag", "max")).reset_index()
