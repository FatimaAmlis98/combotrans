"""Combination efficacy engine: orchestrates fitting, synergy models, uncertainty and comparison.

Two concepts are reported separately and never merged:

* **Combination efficacy** — how strongly the combination inhibits the model (absolute
  activity: maximal and mean observed inhibition, benefit over the best single agent).
* **Synergy** — deviation from a stated non-interaction reference (Bliss, HSA, Loewe, ZIP).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from combotrans.config import analysis_defaults
from combotrans.core.enums import EfficacyStatus, Suitability
from combotrans.core.exceptions import CurveFitError
from combotrans.core.provenance import AnalysisProvenance, provenance_for
from combotrans.efficacy.bliss import bliss_matrix
from combotrans.efficacy.comparison import compare_metrics
from combotrans.efficacy.dose_response import DoseResponseFit, fit_hill
from combotrans.efficacy.hsa import hsa_matrix
from combotrans.efficacy.loewe import loewe_matrix
from combotrans.efficacy.matrix import DoseMatrix, build_dose_matrix
from combotrans.efficacy.uncertainty import BootstrapResult, bootstrap_statistic
from combotrans.efficacy.zip import zip_matrix
from combotrans.quality.dose_matrix_qc import assess_matrix
from combotrans.quality.models import MatrixQC


@dataclass
class EfficacyResult:
    drug_a: str
    drug_b: str
    cell_line: str
    matrix: DoseMatrix
    qc: MatrixQC
    fits: dict[str, dict | None]
    fit_errors: dict[str, str]
    synergy: dict[str, np.ndarray | None]
    synergy_info: dict[str, dict]
    synergy_summary: dict[str, dict]
    efficacy_summary: dict[str, Any]
    comparison: dict[str, Any]
    status: EfficacyStatus
    status_reasons: list[str]
    provenance: AnalysisProvenance
    notes: list[str] = field(default_factory=list)

    def fit_objects(self) -> dict[str, DoseResponseFit | None]:
        return self._fit_objs  # type: ignore[attr-defined]

    def to_dict(self) -> dict:
        def arr(x):
            return None if x is None else np.where(np.isfinite(x), x, np.nan).tolist()
        return {
            "drug_a": self.drug_a, "drug_b": self.drug_b, "cell_line": self.cell_line,
            "schedule": self.matrix.schedule, "duration_h": self.matrix.duration_h,
            "model_type": self.matrix.model_type, "assay": self.matrix.assay,
            "conc_a_um": self.matrix.conc_a.tolist(), "conc_b_um": self.matrix.conc_b.tolist(),
            "mean_inhibition": arr(self.matrix.mean),
            "n_bio_replicates": len(self.matrix.bio_units),
            "qc": self.qc.model_dump(mode="json"),
            "monotherapy_fits": self.fits, "fit_errors": self.fit_errors,
            "synergy_matrices": {k: arr(v) for k, v in self.synergy.items()},
            "synergy_info": {k: {kk: (arr(vv) if isinstance(vv, np.ndarray) else vv)
                                 for kk, vv in v.items()} for k, v in self.synergy_info.items()},
            "synergy_summary": self.synergy_summary,
            "efficacy_summary": self.efficacy_summary,
            "metric_comparison": self.comparison,
            "status": self.status.value, "status_reasons": self.status_reasons,
            "notes": self.notes + self.matrix.notes,
            "is_synthetic": self.matrix.is_synthetic,
            "provenance": self.provenance.model_dump(mode="json"),
        }


def _combo_mean(mat: np.ndarray) -> float:
    sub = mat[1:, 1:]
    return float(np.nanmean(sub)) if np.isfinite(sub).any() else np.nan


def _fit_mono(conc: np.ndarray, resp: np.ndarray, cfg: dict) -> DoseResponseFit:
    return fit_hill(conc, resp, fix_bottom=0.0, hill_bounds=tuple(cfg["hill_bounds"]),
                    max_iterations=cfg["max_iterations"])


def _synergy_for(method: str, m: DoseMatrix, mean: np.ndarray, cfg: dict,
                 fits: tuple[DoseResponseFit | None, DoseResponseFit | None] | None = None):
    if method == "bliss":
        return bliss_matrix(m, mean)
    if method == "hsa":
        return hsa_matrix(m, mean)
    if fits is None:
        fa = _fit_mono(m.conc_a, mean[:, 0], cfg)
        fb = _fit_mono(m.conc_b, mean[0, :], cfg)
    else:
        fa, fb = fits
    if method == "loewe":
        return loewe_matrix(m, fa, fb, mean)
    if method == "zip":
        return zip_matrix(m, fa, fb, mean, hill_bounds=tuple(cfg["hill_bounds"]))
    raise ValueError(method)


def efficacy_status(eff: dict, syn: dict[str, dict], qc_ok: bool, cfg: dict,
                    design: str = "full_matrix") -> tuple[EfficacyStatus, list[str]]:
    reasons: list[str] = []
    if design in ("single_point", "monotherapy_only"):
        return EfficacyStatus.INSUFFICIENT_EVIDENCE, [
            f"Design '{design}': a single combination dose cannot characterise interaction or "
            "dose dependence."]
    if not qc_ok:
        return EfficacyStatus.INSUFFICIENT_EVIDENCE, [
            "Dose-matrix QC does not support Bliss/HSA (missing monotherapy or combination "
            "data)."]
    active = eff["max_combination_inhibition"] is not None and \
        eff["max_combination_inhibition"] >= cfg["active_max_inhibition"]
    reasons.append(
        f"Maximal observed combination inhibition {eff['max_combination_inhibition']:.2f} "
        f"({'≥' if active else '<'} {cfg['active_max_inhibition']:.2f} activity threshold).")
    thr = cfg["synergy_threshold"]
    syn_methods, ci_methods = [], []
    for k, s in syn.items():
        if s.get("mean") is None:
            continue
        if s["mean"] > thr:
            syn_methods.append(k)
        boot = s.get("bootstrap") or {}
        if boot.get("estimable") and boot.get("ci_low") is not None and boot["ci_low"] > 0:
            ci_methods.append(k)
    synergistic = ("bliss" in syn_methods or "zip" in syn_methods or "loewe" in syn_methods)
    reasons.append(
        f"Mean synergy above {thr} percentage points for: {', '.join(syn_methods) or 'none'}"
        + (f"; bootstrap 95% CI excludes 0 for: {', '.join(ci_methods)}" if ci_methods else
           "; no metric has a bootstrap CI excluding 0 (or CI not estimable)."))
    if active and synergistic:
        return EfficacyStatus.SUPPORTED, reasons
    if active:
        return EfficacyStatus.ACTIVE_NOT_SYNERGISTIC, reasons
    if synergistic:
        return EfficacyStatus.SYNERGISTIC_LOW_ACTIVITY, reasons
    return EfficacyStatus.NOT_SUPPORTED, reasons


def run_efficacy(
    df: pd.DataFrame,
    drug_a: str,
    drug_b: str,
    cell_line: str,
    schedule: str | None = None,
    duration_h: float | None = None,
    bootstrap: bool = True,
    n_resamples: int | None = None,
    methods: tuple[str, ...] = ("bliss", "hsa", "loewe", "zip"),
) -> EfficacyResult:
    defaults = analysis_defaults()
    cfg_dr, cfg_eff, cfg_bs = defaults["dose_response"], defaults["efficacy"], defaults["bootstrap"]
    m = build_dose_matrix(df, drug_a, drug_b, cell_line, schedule, duration_h)
    qc = assess_matrix(m)
    notes: list[str] = []

    fits: dict[str, DoseResponseFit | None] = {"a": None, "b": None}
    fit_errors: dict[str, str] = {}
    for key, conc, resp in (("a", m.conc_a, m.mono_a), ("b", m.conc_b, m.mono_b)):
        try:
            f = _fit_mono(conc, resp, cfg_dr)
            if not f.is_acceptable(cfg_dr["min_r2_acceptable"]):
                fit_errors[key] = f"fit R²={f.r2:.2f} below {cfg_dr['min_r2_acceptable']}"
            fits[key] = f
        except CurveFitError as exc:
            fit_errors[key] = str(exc)
    acceptable = {k: (f if f is not None and k not in fit_errors else None)
                  for k, f in fits.items()}

    synergy: dict[str, np.ndarray | None] = {}
    info: dict[str, dict] = {}
    summary: dict[str, dict] = {}
    n_boot = n_resamples or cfg_bs["n_resamples"]
    for method in methods:
        suit = qc.status(method)
        if suit == Suitability.NOT_SUPPORTED:
            synergy[method] = None
            reasons = next(x.reasons for x in qc.suitability if x.analysis == method)
            summary[method] = {"mean": None, "available": False, "reason": "; ".join(reasons)}
            continue
        try:
            if method in ("loewe", "zip") and (acceptable["a"] is None or acceptable["b"] is None):
                raise CurveFitError("monotherapy fit unavailable or unacceptable: " +
                                    "; ".join(f"{k}: {v}" for k, v in fit_errors.items()))
            mat, inf = _synergy_for(method, m, m.mean, cfg_dr,
                                    (acceptable["a"], acceptable["b"]))
        except CurveFitError as exc:
            synergy[method] = None
            summary[method] = {"mean": None, "available": False, "reason": str(exc)}
            continue
        synergy[method] = mat
        info[method] = inf
        sub = mat[1:, 1:]
        finite = sub[np.isfinite(sub)]
        s: dict[str, Any] = {
            "available": True,
            "suitability": suit.value,
            "mean": float(finite.mean()) if finite.size else None,
            "max": float(finite.max()) if finite.size else None,
            "min": float(finite.min()) if finite.size else None,
            "n_cells_scored": int(finite.size),
        }
        if finite.size:
            i, j = np.unravel_index(np.nanargmax(np.where(np.isfinite(sub), sub, -np.inf)),
                                    sub.shape)
            s["max_cell"] = {"conc_a_um": float(m.conc_a[i + 1]),
                             "conc_b_um": float(m.conc_b[j + 1])}
        if bootstrap and qc.status("bootstrap_uncertainty") == Suitability.SUPPORTED:
            def stat(mean: np.ndarray, _method: str = method) -> float:
                mm, _ = _synergy_for(_method, m, mean, cfg_dr)
                return _combo_mean(mm)
            b: BootstrapResult = bootstrap_statistic(
                m, stat, n_resamples=n_boot if method in ("bliss", "hsa") else
                min(n_boot, cfg_bs["max_resamples_fitted_models"]),
                confidence=cfg_bs["confidence"], seed=cfg_bs["random_seed"])
            s["bootstrap"] = b.to_dict()
        else:
            s["bootstrap"] = {"estimable": False,
                              "warnings": ["Bootstrap not run (fewer than 2 biological "
                                           "replicates or disabled)."]}
        summary[method] = s

    combo = m.mean[1:, 1:]
    best_mono = float(np.nanmax([np.nanmax(m.mono_a[1:]) if np.isfinite(m.mono_a[1:]).any()
                                 else np.nan,
                                 np.nanmax(m.mono_b[1:]) if np.isfinite(m.mono_b[1:]).any()
                                 else np.nan])) if (np.isfinite(m.mono_a[1:]).any() or
                                                    np.isfinite(m.mono_b[1:]).any()) else None
    max_combo = float(np.nanmax(combo)) if np.isfinite(combo).any() else None
    eff = {
        "max_combination_inhibition": max_combo,
        "mean_combination_inhibition": float(np.nanmean(combo)) if np.isfinite(combo).any()
        else None,
        "max_monotherapy_inhibition": best_mono,
        "benefit_over_best_monotherapy": (max_combo - best_mono) if (
            max_combo is not None and best_mono is not None) else None,
        "monotherapy_a_ic50": fits["a"].absolute_ic(0.5) if fits["a"] else None,
        "monotherapy_b_ic50": fits["b"].absolute_ic(0.5) if fits["b"] else None,
        "interpretation": "Absolute activity (efficacy) is distinct from synergy: a synergistic "
                          "combination can have modest activity and an active combination can "
                          "be additive.",
    }
    if bootstrap and qc.status("bootstrap_uncertainty") == Suitability.SUPPORTED:
        eff["mean_combination_inhibition_bootstrap"] = bootstrap_statistic(
            m, _combo_mean, n_resamples=n_boot, confidence=cfg_bs["confidence"],
            seed=cfg_bs["random_seed"]).to_dict()
    comparison = compare_metrics(synergy, margin=cfg_eff["disagreement_margin"])
    qc_ok = qc.status("bliss") != Suitability.NOT_SUPPORTED
    status, reasons = efficacy_status(eff, summary, qc_ok, cfg_eff, qc.design.value) \
        if max_combo is not None \
        else (EfficacyStatus.INSUFFICIENT_EVIDENCE, ["No combination measurements."])
    if any(rt == "nci_percent_growth" for rt in m.response_types):
        notes.append("Responses are NCI-60 percent growth converted to 1 - PG/100; values > 1 "
                     "indicate net cell kill and are clipped in the Bliss expectation.")
    sub_df = df[df["measurement_id"].astype(str).isin(set(m.measurement_ids))]
    prov = provenance_for("efficacy", "4PL fit + Bliss/HSA/Loewe/ZIP", sub_df, {
        "drug_a": drug_a, "drug_b": drug_b, "cell_line": cell_line, "schedule": schedule,
        "duration_h": duration_h, "methods": list(methods), "dose_response": cfg_dr,
        "efficacy": cfg_eff, "bootstrap": {**cfg_bs, "n_resamples": n_boot}})
    res = EfficacyResult(
        drug_a=drug_a, drug_b=drug_b, cell_line=cell_line, matrix=m, qc=qc,
        fits={k: (f.to_dict() if f else None) for k, f in fits.items()},
        fit_errors=fit_errors, synergy=synergy, synergy_info=info, synergy_summary=summary,
        efficacy_summary=eff, comparison=comparison, status=status, status_reasons=reasons,
        provenance=prov, notes=notes)
    res._fit_objs = fits  # type: ignore[attr-defined]
    return res
