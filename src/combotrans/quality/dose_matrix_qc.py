"""Dose-matrix quality: design classification, coverage and per-analysis suitability.

A sparse design is *not* declared unusable. Instead each downstream analysis receives a
suitability status with reasons, e.g. an anchored design supports Bliss/HSA at the tested
points but not Loewe/ZIP, which require monotherapy curves and full dose grids.
"""

from __future__ import annotations

import numpy as np

from combotrans.config import quality_rules
from combotrans.core.enums import DesignType, Severity, Suitability
from combotrans.efficacy.matrix import DoseMatrix
from combotrans.quality.models import AnalysisSuitability, MatrixQC, QCWarning


def _log_spacing_cv(conc: np.ndarray) -> float | None:
    c = np.sort(conc[conc > 0])
    if len(c) < 3:
        return None
    steps = np.diff(np.log10(c))
    return float(np.std(steps, ddof=1) / np.mean(steps)) if np.mean(steps) > 0 else None


def classify_design(m: DoseMatrix) -> DesignType:
    na, nb = len(m.conc_a) - 1, len(m.conc_b) - 1
    combo = m.combo_mask
    n_combo = int(combo.sum())
    if n_combo == 0:
        return DesignType.MONOTHERAPY_ONLY
    if n_combo == 1:
        return DesignType.SINGLE_POINT
    if min(na, nb) <= 3 and max(na, nb) >= 4:
        a_rows = combo[1:, 1:]
        if np.all(a_rows.sum(axis=0) <= 3) or np.all(a_rows.sum(axis=1) <= 3):
            return DesignType.ANCHORED
    grid = na * nb
    if n_combo / grid >= 0.8 and min(na, nb) >= 3:
        return DesignType.FULL_MATRIX
    sub = combo[1:, 1:]
    if sub.shape[0] == sub.shape[1] and np.array_equal(sub, np.eye(sub.shape[0], dtype=bool)):
        return DesignType.FIXED_RATIO
    return DesignType.SPARSE


def assess_matrix(m: DoseMatrix, block_label: str | None = None) -> MatrixQC:
    rules = quality_rules()["dose_matrix"]
    label = block_label or f"{m.drug_a}+{m.drug_b}@{m.cell_line}"
    design = classify_design(m)
    na, nb = len(m.conc_a) - 1, len(m.conc_b) - 1
    n_combo = int(m.combo_mask.sum())
    completeness = n_combo / (na * nb) if na * nb else 0.0
    mono_a = int(np.isfinite(m.mean[1:, 0]).sum())
    mono_b = int(np.isfinite(m.mean[0, 1:]).sum())
    n_bio = len(m.bio_units)
    cv_a, cv_b = _log_spacing_cv(m.conc_a), _log_spacing_cv(m.conc_b)
    warns: list[QCWarning] = []
    min_curve = rules["min_concentrations_per_drug_for_curve"]
    min_lz = rules["min_concentrations_for_loewe_zip"]

    suit: list[AnalysisSuitability] = []
    # Bliss / HSA need observed monotherapy at the tested doses
    reasons = []
    st = Suitability.SUPPORTED
    if mono_a == 0 or mono_b == 0:
        st = Suitability.NOT_SUPPORTED
        reasons.append("Monotherapy responses missing for at least one drug at tested doses.")
    elif mono_a < na or mono_b < nb:
        st = Suitability.LIMITED
        reasons.append("Monotherapy responses missing at some combination doses; affected "
                       "cells cannot be scored.")
    if n_combo == 0:
        st = Suitability.NOT_SUPPORTED
        reasons.append("No combination measurements.")
    for a in ("bliss", "hsa"):
        suit.append(AnalysisSuitability(analysis=a, status=st, reasons=list(reasons)))

    # curve fitting
    curve_reasons = []
    curve_st = Suitability.SUPPORTED
    if mono_a < min_curve or mono_b < min_curve:
        curve_st = Suitability.NOT_SUPPORTED if min(mono_a, mono_b) < 3 else Suitability.LIMITED
        curve_reasons.append(f"Monotherapy dose levels A={mono_a}, B={mono_b}; at least "
                             f"{min_curve} recommended for a 4PL fit.")
    suit.append(AnalysisSuitability(analysis="dose_response_fit", status=curve_st,
                                    reasons=curve_reasons))
    lz_reasons = list(curve_reasons)
    lz_st = curve_st
    if design not in (DesignType.FULL_MATRIX,):
        lz_st = Suitability.NOT_SUPPORTED if design in (
            DesignType.SINGLE_POINT, DesignType.MONOTHERAPY_ONLY, DesignType.ANCHORED,
            DesignType.FIXED_RATIO) else Suitability.LIMITED
        lz_reasons.append(f"Design is '{design.value}'; Loewe/ZIP surface analyses require a "
                          "(near-)complete dose matrix.")
    if min(na, nb) < min_lz and lz_st == Suitability.SUPPORTED:
        lz_st = Suitability.LIMITED
        lz_reasons.append(f"Fewer than {min_lz} concentrations of one drug.")
    for a in ("loewe", "zip"):
        suit.append(AnalysisSuitability(analysis=a, status=lz_st, reasons=list(lz_reasons)))
    boot_st = Suitability.SUPPORTED if n_bio >= 2 else Suitability.NOT_SUPPORTED
    suit.append(AnalysisSuitability(
        analysis="bootstrap_uncertainty", status=boot_st,
        reasons=[] if n_bio >= 2 else [f"{n_bio} biological replicate(s); at least 2 required."]))

    if completeness < rules["min_grid_completeness"] and n_combo > 0:
        warns.append(QCWarning(
            code="DOSE_GRID_INCOMPLETE", severity=Severity.WARNING, scope=label,
            detected=f"Combination grid {completeness:.0%} complete ({n_combo}/{na * nb} cells); "
                     f"design classified as {design.value}.",
            why_it_matters="Synergy summaries averaged over an incomplete grid depend on which "
                           "dose regions were tested; Loewe/ZIP surfaces cannot be estimated.",
            affected_analyses=["loewe", "zip", "synergy_summary"],
            correction="Test the full dose matrix (all pairwise concentrations) or restrict "
                       "conclusions to Bliss/HSA at the tested points.",
            n_affected=na * nb - n_combo))
    if mono_a == 0 or mono_b == 0:
        warns.append(QCWarning(
            code="MISSING_MONOTHERAPY", severity=Severity.CRITICAL, scope=label,
            detected=f"Monotherapy points: {m.drug_a}={mono_a}, {m.drug_b}={mono_b}.",
            why_it_matters="Every synergy reference model needs single-agent responses from the "
                           "same experiment; without them expected effects are undefined.",
            affected_analyses=["bliss", "hsa", "loewe", "zip", "exposure", "selectivity"],
            correction="Include single-agent dose series of both drugs on the same plates."))
    elif min(mono_a, mono_b) < min_curve:
        warns.append(QCWarning(
            code="SPARSE_MONOTHERAPY", severity=Severity.WARNING, scope=label,
            detected=f"Monotherapy dose levels: {m.drug_a}={mono_a}, {m.drug_b}={mono_b}.",
            why_it_matters="Too few single-agent doses for a reliable 4PL fit; IC50, Loewe and "
                           "ZIP estimates are unreliable or unavailable.",
            affected_analyses=["dose_response_fit", "loewe", "zip", "selectivity_index"],
            correction=f"Use at least {min_curve} (ideally 6-8) log-spaced concentrations "
                       "spanning the EC50."))
    for cv, drug in ((cv_a, m.drug_a), (cv_b, m.drug_b)):
        if cv is not None and cv > rules["max_log_spacing_cv"]:
            warns.append(QCWarning(
                code="IRREGULAR_SPACING", severity=Severity.INFO, scope=label,
                detected=f"Irregular log-concentration spacing for {drug} (CV={cv:.2f}).",
                why_it_matters="Uneven spacing weights dose regions unequally in matrix-average "
                               "synergy scores.",
                affected_analyses=["synergy_summary"],
                correction="Use evenly log-spaced dilution series."))
    if n_bio < 2:
        warns.append(QCWarning(
            code="NO_BIOLOGICAL_REPLICATES", severity=Severity.WARNING, scope=label,
            detected=f"{n_bio} biological replicate(s).",
            why_it_matters="Without independent biological replicates experimental variability "
                           "cannot be estimated; confidence intervals are not reported.",
            affected_analyses=["bootstrap_uncertainty", "reproducibility"],
            correction="Repeat the experiment on independent days/cell passages (>= 3)."))
    return MatrixQC(block=label, design=design, n_conc_a=na, n_conc_b=nb,
                    grid_completeness=float(completeness), log_spacing_cv_a=cv_a,
                    log_spacing_cv_b=cv_b, mono_a_points=mono_a, mono_b_points=mono_b,
                    combination_points=n_combo, n_bio_replicates=n_bio, suitability=suit,
                    warnings=warns)
