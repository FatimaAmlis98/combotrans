"""Harmonisation pipeline: source table -> canonical measurement table.

Steps (each recorded as a :class:`ProcessingStep`):

1. Column mapping (source -> canonical) and constants.
2. Row-level validation; invalid rows are moved to a *rejected* table with a reason.
3. Drug and cell-line identifier mapping (exact, ambiguity-aware).
4. Concentration conversion to µM (original value and unit retained).
5. Response conversion to fractional inhibition (original value retained).
6. Schedule normalisation, control-type inference, canonical pair orientation.
7. Experiment identifiers and measurement identifiers.
8. Exact-duplicate flagging (duplicates are retained but flagged, never silently dropped).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from combotrans.core.enums import ControlType, ModelType, ResponseType
from combotrans.core.exceptions import SchemaValidationError
from combotrans.core.models import MEASUREMENT_COLUMNS
from combotrans.core.provenance import ProcessingStep, stable_hash
from combotrans.harmonization.cell_line_normalization import (
    CellLineRegistry,
    map_cell_line_column,
)
from combotrans.harmonization.concentration import (
    convert_concentrations,
    response_to_inhibition,
)
from combotrans.harmonization.deduplication import find_exact_duplicates, orient_pairs
from combotrans.harmonization.drug_normalization import DrugRegistry, map_drug_column
from combotrans.harmonization.schedules import normalize_schedule
from combotrans.harmonization.text import clean_identifiers

#: Columns of the ComboTrans *input template* (what users upload).
TEMPLATE_COLUMNS = [
    "study_id", "experiment_id", "publication", "laboratory", "parent_dataset",
    "cell_line", "model_type", "tissue", "cancer_type",
    "drug_a", "drug_b", "conc_a", "conc_b", "conc_unit", "conc_unit_a", "conc_unit_b",
    "response", "response_type", "schedule", "duration_h", "assay",
    "bio_replicate", "tech_replicate", "plate", "batch", "control_type",
]
TEMPLATE_REQUIRED = ["cell_line", "drug_a", "conc_a", "response"]


@dataclass
class ColumnMapping:
    """Maps template column -> source column name, plus constant values for missing columns."""

    columns: dict[str, str] = field(default_factory=dict)
    constants: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def identity(cls) -> ColumnMapping:
        return cls()

    def apply(self, raw: pd.DataFrame) -> pd.DataFrame:
        out = pd.DataFrame(index=raw.index)
        for col in TEMPLATE_COLUMNS:
            src = self.columns.get(col, col)
            if src in raw.columns:
                out[col] = raw[src]
            elif col in self.constants:
                out[col] = self.constants[col]
        for col, val in self.constants.items():
            if col not in out:
                out[col] = val
        return out


@dataclass
class HarmonizationResult:
    data: pd.DataFrame
    rejected: pd.DataFrame
    drug_mapping: pd.DataFrame
    cell_line_mapping: pd.DataFrame
    steps: list[ProcessingStep]

    @property
    def n_imported(self) -> int:
        return int(len(self.data))

    @property
    def n_rejected(self) -> int:
        return int(len(self.rejected))


def _blank(s: pd.Series) -> pd.Series:
    return s.isna() | (s.astype("string").str.strip() == "")


def harmonize(
    raw: pd.DataFrame,
    dataset_id: str,
    mapping: ColumnMapping | None = None,
    drug_registry: DrugRegistry | None = None,
    cell_registry: CellLineRegistry | None = None,
    is_synthetic: bool = False,
    default_response_type: ResponseType | str | None = None,
) -> HarmonizationResult:
    mapping = mapping or ColumnMapping.identity()
    steps: list[ProcessingStep] = []
    df = mapping.apply(raw)
    steps.append(ProcessingStep(step="column_mapping", description="Mapped source columns",
                                parameters={"columns": mapping.columns,
                                            "constants": {k: str(v) for k, v in
                                                          mapping.constants.items()}},
                                records_in=len(raw), records_out=len(df)))

    missing = [c for c in TEMPLATE_REQUIRED if c not in df.columns]
    if missing:
        raise SchemaValidationError(f"Required columns missing after mapping: {missing}")
    raw_names = {c: df[c].copy() for c in ("cell_line", "drug_a", "drug_b") if c in df}
    n_cleaned = {}
    for c, col in raw_names.items():
        df[c], n_cleaned[c] = clean_identifiers(col)
    steps.append(ProcessingStep(
        step="identifier_cleaning",
        description="Removed control/zero-width characters and surrounding whitespace from "
                    "cell-line and drug identifiers (raw text kept in *_original)",
        parameters={"values_with_invisible_characters": n_cleaned},
        records_in=len(df), records_out=len(df)))
    if "response_type" not in df.columns:
        if default_response_type is None:
            raise SchemaValidationError(
                "response_type is required (column or constant): the meaning of the "
                "response value cannot be guessed.")
        df["response_type"] = str(ResponseType(default_response_type))

    n0 = len(df)
    reasons = pd.Series("", index=df.index, dtype="object")

    def reject(mask: pd.Series, why: str) -> None:
        nonlocal reasons
        m = mask & (reasons == "")
        reasons.loc[m] = why

    for c in ("drug_b", "conc_b", "schedule", "duration_h", "control_type", "model_type",
              "study_id", "experiment_id"):
        if c not in df:
            df[c] = np.nan
    reject(_blank(df["cell_line"]), "missing cell_line")

    # response
    valid_rt = {r.value for r in ResponseType}
    bad_rt = ~df["response_type"].astype(str).isin(valid_rt)
    reject(bad_rt, "invalid response_type")
    resp = pd.to_numeric(df["response"], errors="coerce")
    reject(resp.isna(), "non-numeric or missing response")
    inhibition = pd.Series(np.nan, index=df.index)
    for rt in df.loc[~bad_rt, "response_type"].astype(str).unique():
        m = df["response_type"].astype(str) == rt
        inhibition.loc[m] = response_to_inhibition(resp[m], rt)

    # concentrations: blank drug => concentration 0 by design
    drug_a_blank = _blank(df["drug_a"])
    drug_b_blank = _blank(df["drug_b"])
    unit_a = df["conc_unit_a"] if "conc_unit_a" in df else df.get("conc_unit")
    unit_b = df["conc_unit_b"] if "conc_unit_b" in df else df.get("conc_unit")
    if unit_a is None:
        raise SchemaValidationError("Concentration unit missing: provide conc_unit or "
                                    "conc_unit_a/conc_unit_b")
    if unit_b is None:
        unit_b = unit_a
    conc_a_raw = pd.to_numeric(df["conc_a"], errors="coerce")
    conc_b_raw = pd.to_numeric(df["conc_b"], errors="coerce")
    conc_a_raw = conc_a_raw.where(~(drug_a_blank & conc_a_raw.isna()), 0.0)
    conc_b_raw = conc_b_raw.where(~(drug_b_blank & conc_b_raw.isna()), 0.0)
    ca, ea = convert_concentrations(conc_a_raw, unit_a.fillna("uM").astype(str))
    cb, eb = convert_concentrations(conc_b_raw, unit_b.fillna("uM").astype(str))
    for errs, label in ((ea, "drug A"), (eb, "drug B")):
        m = (errs != "") & (reasons == "")
        reasons.loc[m] = f"{label} concentration: " + errs[m]
    reject(drug_a_blank & (ca > 0), "concentration given for missing drug A")
    reject(drug_b_blank & (cb > 0), "concentration given for missing drug B")

    # identifiers
    drug_a_c, rep_a = map_drug_column(df["drug_a"].where(~drug_a_blank, ""), drug_registry)
    drug_b_c, rep_b = map_drug_column(df["drug_b"].where(~drug_b_blank, ""), drug_registry)
    drug_report = (pd.concat([rep_a, rep_b]).drop_duplicates("original")
                   .reset_index(drop=True))
    reject((~drug_a_blank) & drug_a_c.isna(), "ambiguous drug A identifier")
    reject((~drug_b_blank) & drug_b_c.isna(), "ambiguous drug B identifier")
    cl_c, cl_report = map_cell_line_column(df["cell_line"].astype("string"), cell_registry)
    reject((~_blank(df["cell_line"])) & cl_c.isna(), "ambiguous cell line identifier")

    out = pd.DataFrame(index=df.index)
    out["dataset_id"] = dataset_id
    out["study_id"] = df["study_id"].where(~_blank(df["study_id"]), dataset_id).astype(str)
    for c in ("publication", "laboratory", "parent_dataset", "bio_replicate", "tech_replicate",
              "plate", "batch", "assay", "tissue", "cancer_type"):
        out[c] = df[c].astype("string").fillna("") if c in df else ""
    out["cell_line"] = cl_c.fillna("")
    out["cell_line_original"] = raw_names["cell_line"].astype(str)
    if cell_registry is not None:
        mt = []
        for name, given in zip(out["cell_line"], df["model_type"], strict=True):
            if isinstance(given, str) and given.strip():
                mt.append(given.strip().lower())
            elif name and name in {c.canonical_name for c in cell_registry.all()}:
                mt.append(cell_registry.get(name).model_type.value)
            else:
                mt.append(ModelType.UNKNOWN.value)
        out["model_type"] = mt
    else:
        out["model_type"] = df["model_type"].astype("string").fillna("unknown").str.lower()
    out.loc[~out["model_type"].isin([m.value for m in ModelType]), "model_type"] = "unknown"
    out["drug_a"] = drug_a_c.fillna("")
    out["drug_a_original"] = raw_names["drug_a"].astype("string").fillna("")
    out["drug_b"] = drug_b_c.fillna("")
    out["drug_b_original"] = (raw_names["drug_b"] if "drug_b" in raw_names else df["drug_b"]
                              ).astype("string").fillna("")
    out["conc_a_um"] = ca
    out["conc_b_um"] = cb
    out["conc_a_original"] = (conc_a_raw.astype(str) + " " + unit_a.fillna("").astype(str))
    out["conc_b_original"] = (conc_b_raw.astype(str) + " " + unit_b.fillna("").astype(str))
    out["schedule"] = df["schedule"].map(lambda v: normalize_schedule(v).value)
    out["duration_h"] = pd.to_numeric(df["duration_h"], errors="coerce")
    out["response_type"] = df["response_type"].astype(str)
    out["response_original"] = resp
    out["inhibition"] = inhibition
    given_ct = df["control_type"].astype("string").str.lower().str.strip()
    inferred = np.where((out["conc_a_um"] == 0) & (out["conc_b_um"] == 0),
                        ControlType.VEHICLE.value, ControlType.NONE.value)
    ct = given_ct.where(given_ct.isin([c.value for c in ControlType]), pd.NA)
    out["control_type"] = ct.fillna(pd.Series(inferred, index=df.index))
    out["is_synthetic"] = bool(is_synthetic)

    rejected = raw.loc[reasons != ""].copy()
    rejected["rejection_reason"] = reasons[reasons != ""]
    out = out.loc[reasons == ""].copy()
    steps.append(ProcessingStep(step="validation", description="Row-level schema validation",
                                records_in=n0, records_out=len(out)))

    out = orient_pairs(out)
    steps.append(ProcessingStep(step="pair_orientation",
                                description="Canonical (sorted) drug-pair orientation",
                                records_in=len(out), records_out=len(out)))

    # experiment ids
    exp_given = df.loc[out.index, "experiment_id"]
    key_cols = ["study_id", "cell_line", "drug_a", "drug_b", "schedule", "duration_h", "assay"]

    def _derive(row: pd.Series) -> str:
        if row["control_type"] in (ControlType.VEHICLE.value, ControlType.POSITIVE.value) and \
                not row["drug_a"]:
            return f"{dataset_id}::controls::{row['plate'] or row['study_id']}"
        return f"{dataset_id}::" + stable_hash([str(row[c]) for c in key_cols])[:12]

    given = exp_given.astype("string").str.strip()
    has_given = given.notna() & (given != "") & (given != "nan")
    exp_ids = (dataset_id + "::" + given).where(has_given)
    missing = ~has_given.to_numpy()
    if missing.any():
        exp_ids[missing] = out[missing].apply(_derive, axis=1).to_numpy()
    out["experiment_id"] = exp_ids.astype(str).to_numpy()
    out["measurement_id"] = [f"{dataset_id}:{i}" for i in range(len(out))]
    out = out[MEASUREMENT_COLUMNS].reset_index(drop=True)

    dup = find_exact_duplicates(out)
    out["is_duplicate"] = dup.to_numpy()
    steps.append(ProcessingStep(step="duplicate_flagging",
                                description="Exact duplicates flagged (retained)",
                                parameters={"n_duplicates": int(dup.sum())},
                                records_in=len(out), records_out=len(out)))
    return HarmonizationResult(out, rejected.reset_index(drop=True), drug_report, cl_report,
                               steps)
