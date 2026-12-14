"""Build :class:`DimensionAssessment` objects from module results."""

from __future__ import annotations

import numpy as np

from combotrans.core.enums import DesignType, Severity
from combotrans.efficacy.engine import EfficacyResult
from combotrans.evidence.integration import (
    EFFICACY_DIRECTION,
    EXPOSURE_DIRECTION,
    SELECTIVITY_DIRECTION,
    reproducibility_direction,
)
from combotrans.evidence.models import DimensionAssessment
from combotrans.evidence.uncertainty import completeness
from combotrans.pharmacokinetics.compatibility import ExposureAssessment
from combotrans.reproducibility.engine import ReproducibilityAssessment
from combotrans.selectivity.engine import SelectivityAssessment


def efficacy_dimension(eff: EfficacyResult) -> DimensionAssessment:
    m = eff.matrix
    items = {
        "combination_measurements": bool(m.combo_mask.any()),
        "monotherapy_a": bool(np.isfinite(m.mono_a[1:]).any()),
        "monotherapy_b": bool(np.isfinite(m.mono_b[1:]).any()),
        "full_dose_matrix": eff.qc.design == DesignType.FULL_MATRIX,
        "biological_replicates": len(m.bio_units) >= 2,
        "acceptable_curve_fits": not eff.fit_errors,
    }
    unc = []
    for k, s in eff.synergy_summary.items():
        b = s.get("bootstrap") or {}
        if s.get("available") and s.get("mean") is None:
            unc.append(f"{k}: not estimable — no dose cell could be scored "
                       f"({s.get('n_cells_scored', 0)} cells)")
        elif b.get("estimable"):
            unc.append(f"{k}: mean {s['mean']:+.1f} (95% CI {b['ci_low']:+.1f} to "
                       f"{b['ci_high']:+.1f})")
        elif s.get("available"):
            unc.append(f"{k}: mean {s['mean']:+.1f} (no CI: " +
                       "; ".join(b.get("warnings", [])) + ")")
        else:
            unc.append(f"{k}: not available — {s.get('reason', '')}")
    conflicts = list(eff.comparison.get("explanation", []))
    if eff.comparison.get("n_conflicting_cells"):
        conflicts.append(f"{eff.comparison['n_conflicting_cells']} dose cells where reference "
                         "models disagree in direction.")
    crit = [w for w in eff.qc.warnings if w.severity == Severity.CRITICAL]
    quality = "low" if crit else ("moderate" if eff.qc.warnings else "high")
    return DimensionAssessment(
        dimension="efficacy", status=eff.status.value,
        direction=EFFICACY_DIRECTION[eff.status], rationale=eff.status_reasons,
        supporting_records=m.experiment_ids, completeness=completeness(items),
        completeness_items=items,
        study_quality=f"{quality} (dose-matrix QC: {len(eff.qc.warnings)} warning(s), design "
                      f"{eff.qc.design.value})",
        uncertainty=unc, conflicts=conflicts,
        limitations=[w.detected for w in eff.qc.warnings] + m.notes)


def exposure_dimension(exp: ExposureAssessment, duration_known: bool) -> DimensionAssessment:
    pa, pb = exp.pk[exp.drug_a], exp.pk[exp.drug_b]
    items = {
        "cmax_a": pa["cmax_total_um"] is not None or pa["cmax_unbound_um"] is not None,
        "cmax_b": pb["cmax_total_um"] is not None or pb["cmax_unbound_um"] is not None,
        "unbound_a": pa["cmax_unbound_um"] is not None,
        "unbound_b": pb["cmax_unbound_um"] is not None,
        "half_life_a": pa["half_life_h"] is not None,
        "half_life_b": pb["half_life_h"] is not None,
        "exposure_duration_known": duration_known,
    }
    q = "synthetic PK (demonstration only)" if exp.contains_synthetic_pk else (
        "curated PK with citations" if exp.data_sources else "no PK evidence")
    return DimensionAssessment(
        dimension="exposure", status=exp.status.value, direction=EXPOSURE_DIRECTION[exp.status],
        rationale=exp.reasons, supporting_records=exp.data_sources,
        completeness=completeness(items), completeness_items=items, study_quality=q,
        uncertainty=exp.uncertainty, limitations=exp.limitations + exp.assumptions)


def selectivity_dimension(sel: SelectivityAssessment) -> DimensionAssessment:
    comps = sel.combination_comparisons
    items = {
        "normal_model_tested": bool(sel.normal_models),
        "normal_combination_tested": bool(comps),
        "comparable_assay": any(not c.get("comparability_issues") for c in comps),
        "shared_dose_grid": any(c.get("n_shared_cells", 0) > 0 for c in comps),
    }
    unc = []
    for c in comps:
        if c.get("mean_delta_effective_ci95"):
            lo, hi = c["mean_delta_effective_ci95"]
            unc.append(f"{c['normal_cell_line']}: Δ_eff 95% CI {lo:+.2f} to {hi:+.2f}")
    conflicts = []
    if len({c["status"] for c in comps}) > 1:
        conflicts.append("Normal models disagree: " + ", ".join(
            f"{c['normal_cell_line']}={c['status']}" for c in comps))
    return DimensionAssessment(
        dimension="selectivity", status=sel.status.value,
        direction=SELECTIVITY_DIRECTION[sel.status], rationale=sel.reasons + sel.missing_evidence,
        supporting_records=[e for c in comps for e in c.get("experiment_ids", [])],
        completeness=completeness(items), completeness_items=items,
        study_quality="in-vitro normal-cell models" if comps else "no normal-cell evidence",
        uncertainty=unc, conflicts=conflicts, limitations=sel.limitations)


def reproducibility_dimension(rep: ReproducibilityAssessment, efficacy_status
                              ) -> DimensionAssessment:
    units = {u["unit_id"] for u in rep.units}
    items = {
        "multiple_experiments": len(rep.experiments) >= 2,
        "multiple_independent_units": len(units) >= 2,
        "standard_errors_available": bool(rep.units) and all(
            u.get("variance") is not None for u in rep.units),
        "schedule_known": bool(rep.experiments) and all(
            e["schedule"] != "unknown" for e in rep.experiments),
    }
    unc = []
    if rep.meta_analysis:
        ma = rep.meta_analysis
        unc.append(f"Pooled Bliss {ma['mu_random']:+.1f} ({ma['ci_method']} 95% CI "
                   f"{ma['ci_low']:+.1f} to {ma['ci_high']:+.1f}); I²={ma['i2']:.0%}, "
                   f"τ²={ma['tau2']:.2f}, k={ma['k']}")
    return DimensionAssessment(
        dimension="reproducibility", status=rep.status.value,
        direction=reproducibility_direction(rep.status, rep.reproduced_direction,
                                            efficacy_status),
        rationale=rep.reasons, supporting_records=[e["experiment_id"] for e in rep.experiments],
        completeness=completeness(items), completeness_items=items,
        study_quality=f"{len(units)} independent unit(s) from {len(rep.experiments)} "
                      "experiment(s)",
        uncertainty=unc, conflicts=rep.contradictions, limitations=rep.limitations)
