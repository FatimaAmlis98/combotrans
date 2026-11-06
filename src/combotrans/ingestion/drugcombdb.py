"""DrugCombDB adapter (dose-level response table).

DrugCombDB (Liu H et al. NAR 2020;48:D871–D881) distributes, at
http://drugcombdb.denglab.org/download/:

* ``drugcombs_response.csv`` — one row per dose cell:
  ``BlockID, Row, Col, DrugRow, DrugCol, ConcRow, ConcCol, Response, ConcRowUnit,
  ConcColUnit, source``;
* ``drugcombs_scored.csv`` — one row per block: ``ID`` (= BlockID), ``Drug1, Drug2,
  Cell line, ZIP, Bliss, Loewe, HSA`` (DrugCombDB's own synergy scores).

The response file has **no cell-line column**; cell lines are joined from the scored file.
``Response`` is ≈ 100 at zero dose, i.e. percent of control (viability / growth). Because
sources were processed differently, a source is accepted only if its median zero-dose
response lies within 100 ± ``vehicle_tolerance``; rejected sources are reported, never
silently converted.

DrugCombDB aggregates other screens (e.g. NCI-ALMANAC, O'Neil et al. 2016). ``source`` is
used as the study identifier, and records re-distributed from a dataset ComboTrans can
import directly receive ``parent_dataset`` so they are not counted as independent of it.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans.harmonization.pipeline import ColumnMapping, HarmonizationResult, harmonize

SOURCE_TO_PARENT = {"ALMANAC": "nci_almanac", "NCI-ALMANAC": "nci_almanac"}
RESPONSE_COLUMNS = ["BlockID", "Row", "Col", "DrugRow", "DrugCol", "ConcRow", "ConcCol",
                    "Response", "ConcRowUnit", "ConcColUnit", "source"]

MAPPING = ColumnMapping(
    columns={"experiment_id": "BlockID", "drug_a": "DrugRow", "drug_b": "DrugCol",
             "conc_a": "ConcRow", "conc_b": "ConcCol", "conc_unit_a": "ConcRowUnit",
             "conc_unit_b": "ConcColUnit", "response": "Response", "cell_line": "cell_line",
             "study_id": "source", "parent_dataset": "parent_dataset"},
    constants={"response_type": "viability_percent", "schedule": "simultaneous",
               "model_type": "cancer"},
)


@dataclass
class DrugCombDBImport:
    result: HarmonizationResult
    source_checks: pd.DataFrame  # per source: n_blocks, vehicle median, accepted, reason
    scores: pd.DataFrame  # DrugCombDB's published block scores (BlockID-indexed)


def read_scored(path: str | Path) -> pd.DataFrame:
    s = pd.read_csv(path)
    s.columns = [c.strip() for c in s.columns]
    return s.rename(columns={"ID": "BlockID", "Cell line": "cell_line"})


def read_response(path: str | Path, sources: list[str] | None = None,
                  block_ids: set[int] | None = None, chunksize: int = 1_000_000
                  ) -> pd.DataFrame:
    parts = []
    for chunk in pd.read_csv(path, chunksize=chunksize, usecols=RESPONSE_COLUMNS,
                             dtype={"DrugRow": str, "DrugCol": str, "source": str,
                                    "ConcRowUnit": str, "ConcColUnit": str}):
        if sources is not None:
            chunk = chunk[chunk["source"].isin(sources)]
        if block_ids is not None:
            chunk = chunk[chunk["BlockID"].isin(block_ids)]
        parts.append(chunk)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=RESPONSE_COLUMNS)


def source_vehicle_checks(resp: pd.DataFrame, tolerance: float = 10.0) -> pd.DataFrame:
    veh = resp[(resp["ConcRow"] == 0) & (resp["ConcCol"] == 0)]
    rows = []
    for src, g in resp.groupby("source"):
        v = veh.loc[veh["source"] == src, "Response"]
        med = float(v.median()) if len(v) else np.nan
        ok = bool(len(v)) and abs(med - 100.0) <= tolerance
        rows.append(dict(source=src, n_blocks=int(g["BlockID"].nunique()), n_rows=len(g),
                         vehicle_median=med, accepted=ok,
                         reason="" if ok else ("no zero-dose cells" if not len(v) else
                                               f"vehicle median {med:.1f} not within "
                                               f"100 ± {tolerance:g}")))
    return pd.DataFrame(rows)


def harmonize_drugcombdb(resp: pd.DataFrame, scored: pd.DataFrame,
                         dataset_id: str = "drugcombdb", vehicle_tolerance: float = 10.0
                         ) -> DrugCombDBImport:
    checks = source_vehicle_checks(resp, vehicle_tolerance)
    accepted = set(checks.loc[checks["accepted"], "source"])
    r = resp[resp["source"].isin(accepted)].merge(scored[["BlockID", "cell_line"]],
                                                  on="BlockID", how="left")
    r["parent_dataset"] = r["source"].map(SOURCE_TO_PARENT).fillna("")
    res = harmonize(r, dataset_id, MAPPING)
    scores = scored[scored["BlockID"].isin(set(r["BlockID"]))].copy()
    return DrugCombDBImport(res, checks, scores)


def import_drugcombdb(response_path: str | Path, scored_path: str | Path,
                      dataset_id: str = "drugcombdb", sources: list[str] | None = None,
                      vehicle_tolerance: float = 10.0):
    """Import DrugCombDB into the standard processed/manifest layout (via ``import_file``)."""
    from combotrans.ingestion.generic_upload import import_file

    resp = read_response(response_path, sources)
    scored = read_scored(scored_path)
    checks = source_vehicle_checks(resp, vehicle_tolerance)
    accepted = set(checks.loc[checks["accepted"], "source"])
    r = resp[resp["source"].isin(accepted)].merge(scored[["BlockID", "cell_line"]],
                                                  on="BlockID", how="left")
    r["parent_dataset"] = r["source"].map(SOURCE_TO_PARENT).fillna("")
    res = import_file(response_path, dataset_id, MAPPING, source_key="drugcombdb", raw=r)
    res.source_checks = checks  # type: ignore[attr-defined]
    return res
