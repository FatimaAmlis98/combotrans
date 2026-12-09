"""DepMap CRISPR gene-effect integration (file-based).

DepMap releases are large files (e.g. DepMap 24Q4 Public, figshare 10.25452/figshare.plus.
27993248, CC BY 4.0; registered as ``depmap_24q4_*`` in ``configs/datasets.yaml``). The
release must be recorded. Expected inputs:

* ``CRISPRGeneEffect.csv`` — rows = models (ModelID, e.g. ACH-000001), columns
  "SYMBOL (EntrezID)", values = Chronos gene effect (≈ -1 median of common essentials).
* ``Model.csv`` — ModelID → CellLineName / StrippedCellLineName / RRID / OncotreeLineage.

Cell lines are matched to DepMap models by **RRID** when a Cellosaurus identity is supplied
(``identities`` from :func:`combotrans.biology.cellosaurus.resolve_cell_lines`), otherwise by
name key (case and punctuation ignored). RRID matching is authoritative: it joins NCI-60
``OVCAR-3`` to DepMap ``NIH:OVCAR-3`` and ``786-0`` to ``786-O``, and keeps sublines such as
``HL-60(TB)`` apart from their parent line.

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
LONG_COLUMNS = ["cell_line", "depmap_id", "gene", "gene_effect", "is_dependency",
                "match_method"]


def _gene_columns(header: list[str], genes: list[str]) -> dict[str, str]:
    want = {g.upper() for g in genes}
    out = {}
    for col in header:
        sym = re.sub(r"\s*\(.*\)$", "", col).strip().upper()
        if sym in want:
            out[sym] = col
    return out


def _models(model_csv: str | Path) -> pd.DataFrame:
    m = pd.read_csv(model_csv, usecols=lambda c: c in {
        "ModelID", "CellLineName", "StrippedCellLineName", "RRID", "OncotreeLineage"})
    names = m["StrippedCellLineName"] if "StrippedCellLineName" in m else m["CellLineName"]
    m["key"] = names.fillna(m.get("CellLineName", "")).map(cell_line_key)
    if "RRID" not in m:
        m["RRID"] = None
    return m


def match_models(cell_lines: list[str], model_csv: str | Path,
                 identities: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per (input name, DepMap model): cell_line, depmap_id, match_method.

    A name with a resolved Cellosaurus accession is matched by RRID only; other names by
    name key. Names with no DepMap model are absent.
    """
    m = _models(model_csv)
    acc = {}
    if identities is not None and not identities.empty:
        ok = identities[identities["status"] == "resolved"]
        acc = dict(zip(ok["name"], ok["accession"], strict=True))
    rows = []
    for name in dict.fromkeys(cell_lines):
        if name in acc:
            hit = m[m["RRID"] == acc[name]]
            rows += [(name, d, "rrid") for d in hit["ModelID"]]
        else:
            hit = m[m["key"] == cell_line_key(name)]
            rows += [(name, d, "name") for d in hit["ModelID"]]
    return pd.DataFrame(rows, columns=["cell_line", "depmap_id", "match_method"])


def load_gene_effects(gene_effect_csv: str | Path, model_csv: str | Path, genes: list[str],
                      cell_lines: list[str] | None = None,
                      identities: pd.DataFrame | None = None) -> pd.DataFrame:
    """Long table: cell_line, depmap_id, gene, gene_effect, is_dependency, match_method.

    Without ``cell_lines`` every screened model is returned under its DepMap name.
    """
    header = pd.read_csv(gene_effect_csv, nrows=0).columns.tolist()
    id_col = header[0]
    cols = _gene_columns(header[1:], genes)
    if not cols:
        return pd.DataFrame(columns=LONG_COLUMNS)
    ge = pd.read_csv(gene_effect_csv, usecols=[id_col, *cols.values()]).rename(
        columns={id_col: "depmap_id", **{v: k for k, v in cols.items()}})
    if cell_lines:
        # several input names may map to one model (and vice versa): keep every pair
        ge = match_models(cell_lines, model_csv, identities).merge(ge, on="depmap_id")
    else:
        names = _models(model_csv)[["ModelID", "CellLineName"]].rename(
            columns={"ModelID": "depmap_id", "CellLineName": "cell_line"})
        ge = ge.merge(names, on="depmap_id", how="left").assign(match_method="all")
    long = ge.melt(id_vars=["cell_line", "depmap_id", "match_method"], value_vars=list(cols),
                   var_name="gene", value_name="gene_effect")
    long["is_dependency"] = long["gene_effect"] < DEPENDENCY_THRESHOLD
    return long[LONG_COLUMNS].reset_index(drop=True)


def depmap_coverage(cell_lines: list[str], gene_effect_csv: str | Path,
                    model_csv: str | Path, identities: pd.DataFrame | None = None
                    ) -> pd.DataFrame:
    """Per input cell line: whether DepMap has the model and CRISPR data for it.

    status: ``crispr_available`` | ``in_depmap_no_crispr`` | ``not_in_depmap``.
    """
    screened = set(pd.read_csv(gene_effect_csv, usecols=[0]).iloc[:, 0])
    matched = match_models(cell_lines, model_csv, identities)
    ids = identities.set_index("name") if identities is not None and not identities.empty \
        else pd.DataFrame()
    rows = []
    for name in dict.fromkeys(cell_lines):
        hit = matched[matched["cell_line"] == name]
        with_crispr = [d for d in hit["depmap_id"] if d in screened]
        status = ("crispr_available" if with_crispr else
                  "in_depmap_no_crispr" if len(hit) else "not_in_depmap")
        info = ids.loc[name] if name in ids.index else None
        rows.append(dict(
            cell_line=name, status=status,
            depmap_ids="|".join(with_crispr or list(hit["depmap_id"])),
            match_method=hit["match_method"].iloc[0] if len(hit) else "",
            cellosaurus_accession=None if info is None else info.get("accession"),
            cellosaurus_status=None if info is None else info.get("status"),
            problematic=bool(info is not None and info.get("problematic")),
            problem_note="" if info is None else info.get("problem_note", "")))
    return pd.DataFrame(rows)
