"""DepMap CRISPR gene-effect integration (file-based).

DepMap releases are large files downloaded manually from https://depmap.org/portal/ (the
release must be recorded). Expected inputs:

* ``CRISPRGeneEffect.csv`` — rows = models (ModelID, e.g. ACH-000001), columns
  "SYMBOL (EntrezID)", values = Chronos gene effect (≈ -1 median of common essentials).
* ``Model.csv`` — ModelID → CellLineName / StrippedCellLineName / OncotreeLineage.

Only the columns for requested genes are read (``usecols``) to keep memory low. A gene effect
< -0.5 is commonly used to call a dependency; this is reported as context only — dependency
on a drug target does not prove drug response or combination benefit.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from combotrans.harmonization.cell_line_normalization import cell_line_key

DEPENDENCY_THRESHOLD = -0.5


def _gene_columns(header: list[str], genes: list[str]) -> dict[str, str]:
    want = {g.upper() for g in genes}
    out = {}
    for col in header:
        sym = re.sub(r"\s*\(.*\)$", "", col).strip().upper()
        if sym in want:
            out[sym] = col
    return out


def load_gene_effects(gene_effect_csv: str | Path, model_csv: str | Path, genes: list[str],
                      cell_lines: list[str] | None = None) -> pd.DataFrame:
    """Long table: cell_line, depmap_id, gene, gene_effect, is_dependency."""
    header = pd.read_csv(gene_effect_csv, nrows=0).columns.tolist()
    id_col = header[0]
    cols = _gene_columns(header[1:], genes)
    if not cols:
        return pd.DataFrame(columns=["cell_line", "depmap_id", "gene", "gene_effect",
                                     "is_dependency"])
    ge = pd.read_csv(gene_effect_csv, usecols=[id_col, *cols.values()]).rename(
        columns={id_col: "depmap_id", **{v: k for k, v in cols.items()}})
    models = pd.read_csv(model_csv, usecols=lambda c: c in {
        "ModelID", "CellLineName", "StrippedCellLineName", "OncotreeLineage"})
    models["key"] = models.get("StrippedCellLineName", models["CellLineName"]).map(cell_line_key)
    ge = ge.merge(models.rename(columns={"ModelID": "depmap_id"}), on="depmap_id", how="left")
    if cell_lines:
        keys = {cell_line_key(c): c for c in cell_lines}
        ge = ge[ge["key"].isin(keys)]
        ge["cell_line"] = ge["key"].map(keys)
    else:
        ge["cell_line"] = ge.get("CellLineName")
    long = ge.melt(id_vars=["cell_line", "depmap_id"], value_vars=list(cols),
                   var_name="gene", value_name="gene_effect")
    long["is_dependency"] = long["gene_effect"] < DEPENDENCY_THRESHOLD
    return long.reset_index(drop=True)
