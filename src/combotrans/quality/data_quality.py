"""Experimental quality-control engine (runs before any efficacy analysis).

``run_quality(df)`` evaluates a canonical measurement table and returns a
:class:`QualityReport` with:

* missingness of required/recommended metadata,
* duplicate observations and duplicate dose combinations,
* invalid concentrations and implausible response values,
* unit consistency (one response representation per experiment),
* replicate consistency, outliers, control validation, batch diagnostics,
* per-block dose-matrix QC with per-analysis suitability.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from combotrans.config import quality_rules
from combotrans.core.enums import Severity, Suitability
from combotrans.core.exceptions import InsufficientDataError
from combotrans.efficacy.matrix import build_dose_matrix, list_blocks
from combotrans.quality.batch_effects import batch_diagnostics
from combotrans.quality.control_qc import control_checks
from combotrans.quality.dose_matrix_qc import assess_matrix
from combotrans.quality.models import MatrixQC, QCWarning, QualityReport
from combotrans.quality.replicate_qc import flag_outliers, replicate_warnings


def missingness_table(df: pd.DataFrame) -> list[dict]:
    rules = quality_rules()
    rows = []
    for col in rules["metadata_required"] + rules["metadata_recommended"]:
        if col not in df:
            frac = 1.0
        else:
            s = df[col]
            blank = s.isna() | (s.astype(str).str.strip().isin(["", "nan", "unknown"]))
            if col == "drug_a":
                blank = blank & (df["control_type"] == "none")
            frac = float(blank.mean()) if len(s) else 0.0
        rows.append(dict(column=col, required=col in rules["metadata_required"],
                         missing_fraction=frac))
    return rows


def _missingness_warnings(miss: list[dict], scope: str) -> list[QCWarning]:
    r = quality_rules()["missingness"]
    out = []
    for m in miss:
        if m["missing_fraction"] <= r["warn_fraction"]:
            continue
        col = m["column"]
        sev = Severity.CRITICAL if (m["required"] and m["missing_fraction"] > r["critical_fraction"]
                                    ) else Severity.WARNING if m["required"] else Severity.INFO
        why = {
            "schedule": "Simultaneous and sequential treatments cannot be distinguished; "
                        "experiments may be pooled inappropriately.",
            "duration_h": "Exposure duration is needed to compare in-vitro exposure with human "
                          "pharmacokinetics and to match studies.",
            "assay": "Assay comparability is required for selectivity and cross-study matching.",
            "bio_replicate": "Biological replication cannot be distinguished from technical "
                             "replication; uncertainty cannot be estimated.",
            "batch": "Batch effects cannot be assessed.",
            "plate": "Plate-level control QC (Z') cannot be performed.",
            "publication": "Independent studies cannot be distinguished from re-publications.",
        }.get(col, "Missing metadata limits interpretation and provenance.")
        affected = {
            "schedule": ["reproducibility", "exposure"], "duration_h": ["exposure",
                                                                        "selectivity",
                                                                        "reproducibility"],
            "assay": ["selectivity", "reproducibility"], "bio_replicate": ["uncertainty"],
            "batch": ["batch_effects"], "plate": ["control_qc"],
            "publication": ["reproducibility"],
        }.get(col, ["all"])
        out.append(QCWarning(
            code=f"MISSING_{col.upper()}", severity=sev, scope=scope,
            detected=f"'{col}' missing for {m['missing_fraction']:.0%} of records.",
            why_it_matters=why, affected_analyses=affected,
            correction=f"Provide '{col}' in the upload (see docs/data_dictionary.md)."))
    return out


def run_quality(df: pd.DataFrame, scope: str | None = None, max_blocks: int | None = 500
                ) -> QualityReport:
    if df.empty:
        raise InsufficientDataError("No records to assess")
    rules = quality_rules()
    scope = scope or ",".join(sorted(df["dataset_id"].astype(str).unique()))
    warns: list[QCWarning] = []

    miss = missingness_table(df)
    warns += _missingness_warnings(miss, scope)

    # duplicates
    n_dup = int(df.get("is_duplicate", pd.Series(False, index=df.index)).astype(bool).sum())
    treated = df[df["control_type"] == "none"]
    dose_keys = ["experiment_id", "conc_a_um", "conc_b_um", "bio_replicate", "tech_replicate"]
    dup_dose = int(treated.duplicated(subset=[k for k in dose_keys if k in treated], keep="first"
                                      ).sum()) - n_dup
    dup_summary = {"exact_duplicates": n_dup, "duplicate_dose_combinations": max(dup_dose, 0)}
    if n_dup:
        warns.append(QCWarning(
            code="DUPLICATE_RECORDS", severity=Severity.WARNING, scope=scope,
            detected=f"{n_dup} exact duplicate records (flagged, excluded from analysis).",
            why_it_matters="Duplicates inflate apparent replication and sample size.",
            affected_analyses=["replicate_qc", "bootstrap_uncertainty", "reproducibility"],
            correction="Remove repeated imports; check whether the source aggregates other "
                       "datasets.", n_affected=n_dup))
    if dup_dose > 0:
        warns.append(QCWarning(
            code="UNLABELLED_REPEATS", severity=Severity.INFO, scope=scope,
            detected=f"{dup_dose} dose combinations measured repeatedly without distinct "
                     "replicate labels.",
            why_it_matters="Unlabelled repeats are treated as technical replicates of one "
                           "biological replicate (conservative).",
            affected_analyses=["bootstrap_uncertainty"],
            correction="Provide bio_replicate / tech_replicate labels.", n_affected=dup_dose))

    # value checks
    r = rules["response"]
    bad_resp = treated[(treated["inhibition"] < r["plausible_min"]) |
                       (treated["inhibition"] > r["plausible_max"])]
    if len(bad_resp):
        warns.append(QCWarning(
            code="IMPLAUSIBLE_RESPONSE", severity=Severity.WARNING, scope=scope,
            detected=f"{len(bad_resp)} responses outside [{r['plausible_min']}, "
                     f"{r['plausible_max']}] inhibition.",
            why_it_matters="Extreme values usually indicate normalisation errors or wrong "
                           "response_type and distort synergy estimates.",
            affected_analyses=["bliss", "hsa", "loewe", "zip", "dose_response_fit"],
            correction="Check response_type (viability vs inhibition, fraction vs percent).",
            n_affected=int(len(bad_resp))))
    out_of_prob = treated[(treated["inhibition"] < 0) | (treated["inhibition"] > 1)]
    if len(out_of_prob) and len(out_of_prob) != len(bad_resp):
        warns.append(QCWarning(
            code="RESPONSE_OUTSIDE_UNIT_INTERVAL", severity=Severity.INFO, scope=scope,
            detected=f"{len(out_of_prob)} responses outside [0, 1] inhibition.",
            why_it_matters="Bliss independence treats inhibition as a probability; values "
                           "outside [0, 1] are clipped for the expectation.",
            affected_analyses=["bliss"],
            correction="Expected for noisy or cytotoxic (NCI growth %) data; interpret Bliss "
                       "with care.", n_affected=int(len(out_of_prob))))
    bad_conc = df[(df["conc_a_um"] < 0) | (df["conc_b_um"] < 0) |
                  ~np.isfinite(df["conc_a_um"]) | ~np.isfinite(df["conc_b_um"])]
    if len(bad_conc):
        warns.append(QCWarning(
            code="INVALID_CONCENTRATION", severity=Severity.CRITICAL, scope=scope,
            detected=f"{len(bad_conc)} records with invalid concentrations.",
            why_it_matters="Dose-response analyses are undefined for invalid doses.",
            affected_analyses=["all"], correction="Correct the concentration values.",
            n_affected=int(len(bad_conc))))
    mixed = df[df["control_type"] == "none"].groupby("experiment_id")["response_type"].nunique()
    if (mixed > 1).any():
        warns.append(QCWarning(
            code="INCONSISTENT_RESPONSE_UNITS", severity=Severity.CRITICAL, scope=scope,
            detected=f"{int((mixed > 1).sum())} experiments mix response representations.",
            why_it_matters="Mixing viability and inhibition (or % and fraction) within one "
                           "dose matrix corrupts every derived quantity.",
            affected_analyses=["all"], correction="Harmonise response_type per experiment."))

    outliers = flag_outliers(df)
    if outliers.any():
        warns.append(QCWarning(
            code="OUTLIER_MEASUREMENTS", severity=Severity.INFO, scope=scope,
            detected=f"{int(outliers.sum())} measurements with |modified z| > "
                     f"{rules['outliers']['robust_z_threshold']} within their dose cell.",
            why_it_matters="Single aberrant wells can drive cell-level synergy values.",
            affected_analyses=["bliss", "hsa", "loewe", "zip"],
            correction="Inspect the flagged wells; outliers are flagged, not removed.",
            n_affected=int(outliers.sum()),
            details={"measurement_ids": df.loc[outliers, "measurement_id"].astype(str)
                     .tolist()[:50]}))

    rep_w, rep_summary = replicate_warnings(df, scope)
    warns += rep_w
    ctrl_w, ctrl_summary = control_checks(df, scope)
    warns += ctrl_w
    batch_w, batch_summary = batch_diagnostics(df, scope)
    warns += batch_w

    matrices: list[MatrixQC] = []
    blocks = list_blocks(df)
    if max_blocks is not None:
        blocks = blocks.head(max_blocks)
    for b in blocks.to_dict("records"):
        dur = None if pd.isna(b["duration_h"]) else float(b["duration_h"])
        try:
            m = build_dose_matrix(df, b["drug_a"], b["drug_b"], b["cell_line"],
                                  schedule=b["schedule"], duration_h=dur)
        except InsufficientDataError:
            continue
        label = f"{b['drug_a']}+{b['drug_b']}@{b['cell_line']}[{b['schedule']}]"
        matrices.append(assess_matrix(m, label))

    crit = any(w.severity == Severity.CRITICAL for w in warns)
    if crit:
        overall = Suitability.NOT_SUPPORTED if any(
            w.code in {"INVALID_CONCENTRATION", "INCONSISTENT_RESPONSE_UNITS", "ABNORMAL_VEHICLE"}
            for w in warns) else Suitability.LIMITED
    elif any(w.severity == Severity.WARNING for w in warns):
        overall = Suitability.LIMITED
    else:
        overall = Suitability.SUPPORTED
    return QualityReport(
        dataset_ids=sorted(df["dataset_id"].astype(str).unique()), n_records=int(len(df)),
        overall_status=overall, warnings=warns, missingness=miss,
        replicate_summary=rep_summary, control_summary=ctrl_summary,
        duplicate_summary=dup_summary, batch_summary=batch_summary, matrices=matrices,
        contains_synthetic_data=bool(df["is_synthetic"].astype(bool).any()))
