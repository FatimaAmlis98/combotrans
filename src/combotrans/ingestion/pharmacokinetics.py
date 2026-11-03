"""Human pharmacokinetic evidence ingestion.

PK values enter ComboTrans only through a curated table (``data/reference/pk_curated.csv``
or a user-supplied file) in which **every row carries its source citation, population and
regimen**. Rows without a citation are rejected. ComboTrans ships no real PK values; the
demonstration file is synthetic and flagged ``is_synthetic=true``.

Columns: record_id, drug, parameter, value, unit, dose, route, regimen, dosing_interval_h,
steady_state, population, n_subjects, variability_cv_percent, matrix, active_metabolite,
source_type, source_citation, source_url, accessed, is_synthetic, notes

Concentration-time profiles (optional) use a second table with columns:
profile_id, drug, time_h, concentration, unit, regimen, population, source_citation,
is_synthetic.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from pydantic import ValidationError

from combotrans.core.enums import PKParameter
from combotrans.core.models import PKRecord

PK_COLUMNS = [
    "record_id", "drug", "parameter", "value", "unit", "dose", "route", "regimen",
    "dosing_interval_h", "steady_state", "population", "n_subjects", "variability_cv_percent",
    "matrix", "active_metabolite", "source_type", "source_citation", "source_url", "accessed",
    "is_synthetic", "notes",
]


def _none(v):
    if v is None:
        return None
    if isinstance(v, float) and pd.isna(v):
        return None
    if isinstance(v, str) and v.strip() == "":
        return None
    return v


def _bool(v):
    v = _none(v)
    if v is None:
        return None
    return str(v).strip().lower() in {"true", "1", "yes", "y"}


def parse_pk_table(df: pd.DataFrame) -> tuple[list[PKRecord], pd.DataFrame]:
    """Validate rows into :class:`PKRecord`; return (records, rejected rows with reasons)."""
    records: list[PKRecord] = []
    rejected = []
    valid_params = {p.value for p in PKParameter}
    for i, row in df.iterrows():
        r = {k: _none(row.get(k)) for k in PK_COLUMNS}
        reason = None
        if r["source_citation"] is None:
            reason = "missing source_citation (PK values without provenance are not accepted)"
        elif r["parameter"] not in valid_params:
            reason = f"unknown parameter {r['parameter']!r}"
        if reason is None:
            try:
                records.append(PKRecord(
                    record_id=str(r["record_id"] or f"pk{i}"), drug=str(r["drug"]),
                    parameter=PKParameter(r["parameter"]), value=float(r["value"]),
                    unit=str(r["unit"]), dose=r["dose"], route=r["route"], regimen=r["regimen"],
                    dosing_interval_h=float(r["dosing_interval_h"]) if r["dosing_interval_h"]
                    is not None else None,
                    steady_state=_bool(r["steady_state"]), population=r["population"],
                    n_subjects=int(float(r["n_subjects"])) if r["n_subjects"] is not None
                    else None,
                    variability_cv_percent=float(r["variability_cv_percent"])
                    if r["variability_cv_percent"] is not None else None,
                    matrix=str(r["matrix"] or "plasma"), active_metabolite=r["active_metabolite"],
                    source_type=str(r["source_type"] or "unspecified"),
                    source_citation=str(r["source_citation"]), source_url=r["source_url"],
                    accessed=r["accessed"], is_synthetic=bool(_bool(r["is_synthetic"])),
                    notes=r["notes"]))
            except (ValidationError, ValueError, TypeError) as exc:
                reason = f"validation error: {exc}".splitlines()[0]
        if reason:
            rejected.append({**{k: row.get(k) for k in PK_COLUMNS if k in row}, "reason": reason})
    return records, pd.DataFrame(rejected)


def load_pk_file(path: str | Path) -> tuple[list[PKRecord], pd.DataFrame]:
    df = pd.read_csv(path, dtype=object, keep_default_na=False, na_values=[""])
    return parse_pk_table(df)


def load_pk_profiles(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    required = {"profile_id", "drug", "time_h", "concentration", "unit", "source_citation"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"PK profile file missing columns: {sorted(missing)}")
    return df
