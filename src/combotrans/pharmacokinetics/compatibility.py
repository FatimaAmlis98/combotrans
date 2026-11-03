"""Exposure-compatibility classification (explicit rules from configs/evidence_rules.yaml).

Decision rules (applied to the most favourable effective combination cell):

1. Either drug has no human Cmax (total or unbound) → ``INSUFFICIENT_PK_EVIDENCE``.
   Missing PK is never treated as compatible.
2. No combination cell reaches the target inhibition → ``CONTEXT_DEPENDENT`` (exposure
   cannot be judged because activity was not reached in the tested range).
3. limiting ratio > ``incompatible_min_ratio`` (default 10) → ``SUGGESTS_INCOMPATIBILITY``.
   Valid with total Cmax as well because unbound ≤ total.
4. Both drugs compared on **unbound** Cmax and limiting ratio ≤ ``compatible_max_ratio_unbound``
   (default 1) → ``SUPPORTS_COMPATIBILITY``, downgraded to ``CONTEXT_DEPENDENT`` if a
   duration estimate shows the concentration is sustained for < 50 % of the dosing interval.
5. Otherwise → ``CONTEXT_DEPENDENT`` (e.g. compared with total Cmax only, or ratio 1–10).

This module does not predict patient exposure or recommend doses.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from combotrans.config import analysis_defaults, evidence_rules
from combotrans.core.enums import ExposureStatus
from combotrans.core.models import PKRecord
from combotrans.core.provenance import AnalysisProvenance, provenance_for
from combotrans.efficacy.engine import EfficacyResult
from combotrans.harmonization.drug_normalization import DrugRegistry
from combotrans.pharmacokinetics.concentration_comparison import compare_matrix_to_pk
from combotrans.pharmacokinetics.duration import duration_context
from combotrans.pharmacokinetics.exposure import DrugPKSummary, summarize_drug_pk


@dataclass
class ExposureAssessment:
    drug_a: str
    drug_b: str
    cell_line: str
    status: ExposureStatus
    reasons: list[str]
    pk: dict[str, dict]
    comparison: dict | None
    duration: dict[str, dict]
    assumptions: list[str]
    limitations: list[str]
    uncertainty: list[str]
    provenance: AnalysisProvenance
    data_sources: list[str] = field(default_factory=list)
    contains_synthetic_pk: bool = False

    def to_dict(self) -> dict[str, Any]:
        d = self.__dict__.copy()
        d["status"] = self.status.value
        d["provenance"] = self.provenance.model_dump(mode="json")
        return d


def _mw(registry: DrugRegistry | None, drug: str) -> float | None:
    if registry is None or drug not in registry:
        return None
    return registry.get(drug).molecular_weight


def assess_exposure(
    eff: EfficacyResult,
    pk_records: list[PKRecord],
    registry: DrugRegistry | None = None,
    profiles: pd.DataFrame | None = None,
) -> ExposureAssessment:
    rules = evidence_rules()["exposure"]
    target = analysis_defaults()["exposure"]["target_inhibition"]
    syn_thr = analysis_defaults()["efficacy"]["synergy_threshold"]
    a, b = eff.drug_a, eff.drug_b
    pks: dict[str, DrugPKSummary] = {
        d: summarize_drug_pk(d, pk_records, _mw(registry, d)) for d in (a, b)}
    reasons: list[str] = []
    limitations = [
        "Plasma exposure may differ from tumour exposure.",
        "In-vitro media contain serum proteins; nominal concentrations are not fully unbound.",
        "Active metabolites are reported but not included in the comparison.",
        "Comparison uses mean (typical) human exposure; inter-individual variability is "
        "reported where available but not propagated.",
    ]
    assumptions = ["Effective concentration = tested combination concentrations at which mean "
                   f"inhibition ≥ {target:.0%}."]
    uncertainty = []
    for d, s in pks.items():
        if s.variability_cv_percent is not None:
            uncertainty.append(f"{d}: reported inter-individual CV of Cmax "
                               f"{s.variability_cv_percent:.0f}%.")
        if s.conversion_errors:
            uncertainty += [f"{d}: {e}" for e in s.conversion_errors]
        if s.cmax_unbound_caveats:
            uncertainty += [f"{d}: {c}" for c in s.cmax_unbound_caveats]
    missing = [d for d, s in pks.items() if not s.has_any_exposure]
    comparison = None
    durations: dict[str, dict] = {}
    prov = provenance_for("exposure", "exposure ratio vs human Cmax (unbound preferred)", None,
                          {"rules": rules, "target_inhibition": target,
                           "rule_set_version": evidence_rules()["rule_set_version"]})
    prov.experiment_ids = eff.matrix.experiment_ids
    prov.dataset_ids = eff.matrix.dataset_ids
    sources = sorted({src for s in pks.values() for src in s.sources})
    synthetic = any(s.is_synthetic for s in pks.values())
    if missing:
        reasons.append("No human Cmax (total or unbound) available for: " + ", ".join(missing)
                       + ". Missing PK evidence is not interpreted as compatible.")
        return ExposureAssessment(a, b, eff.cell_line, ExposureStatus.INSUFFICIENT_PK_EVIDENCE,
                                  reasons, {k: v.__dict__ for k, v in pks.items()}, None, {},
                                  assumptions, limitations, uncertainty, prov, sources, synthetic)

    comp = compare_matrix_to_pk(eff.matrix, pks[a], pks[b], eff.synergy.get("bliss"), target,
                                syn_thr)
    comparison = comp.to_dict()
    if comp.best_cell is None:
        status = ExposureStatus.CONTEXT_DEPENDENT
        reasons.append(f"No tested combination reached {target:.0%} inhibition; exposure "
                       "compatibility of activity cannot be judged in the tested range.")
    else:
        best = comp.best_cell
        lr = best.limiting_ratio
        both_unbound = best.basis_a == "unbound_cmax" and best.basis_b == "unbound_cmax"
        reasons.append(
            f"Most favourable effective cell: {a} {best.conc_a_um:.3g} µM "
            f"(ratio {best.ratio_a:.2g} vs {best.basis_a}), {b} {best.conc_b_um:.3g} µM "
            f"(ratio {best.ratio_b:.2g} vs {best.basis_b}); limiting ratio {lr:.2g}.")
        if comp.best_synergistic_cell is not None:
            reasons.append(f"Most favourable synergistic effective cell limiting ratio: "
                           f"{comp.best_synergistic_cell.limiting_ratio:.2g}.")
        else:
            reasons.append("No effective cell also shows Bliss synergy above threshold.")
        if lr > rules["incompatible_min_ratio"]:
            status = ExposureStatus.SUGGESTS_INCOMPATIBILITY
            reasons.append(f"Effective concentrations exceed {rules['incompatible_min_ratio']}× "
                           "the human reference concentration for at least one drug (valid "
                           "even against total Cmax because unbound ≤ total).")
        elif both_unbound and lr <= rules["compatible_max_ratio_unbound"]:
            status = ExposureStatus.SUPPORTS_COMPATIBILITY
            reasons.append("Effective concentrations of both drugs are at or below their "
                           "unbound human Cmax.")
        else:
            status = ExposureStatus.CONTEXT_DEPENDENT
            if not both_unbound:
                reasons.append("Unbound exposure unavailable for at least one drug; comparison "
                               "with total Cmax cannot establish compatibility.")
            else:
                reasons.append("Effective concentrations lie between 1× and "
                               f"{rules['incompatible_min_ratio']}× unbound Cmax.")
        dur = eff.matrix.duration_h
        for d, conc in ((a, best.conc_a_um), (b, best.conc_b_um)):
            prof = None
            if profiles is not None and not profiles.empty:
                prof = profiles[profiles["drug"] == d]
            durations[d] = duration_context(pks[d], conc, dur, prof, _mw(registry, d))
            frac = durations[d].get("fraction_of_interval")
            if frac is not None and frac < 0.5 and status == ExposureStatus.SUPPORTS_COMPATIBILITY:
                status = ExposureStatus.CONTEXT_DEPENDENT
                reasons.append(f"{d}: estimated concentration sustained for only {frac:.0%} of "
                               "the dosing interval versus continuous in-vitro exposure.")
            if dur and pks[d].half_life_h and dur > rules[
                    "in_vitro_duration_vs_half_life_warning"] * pks[d].half_life_h:
                uncertainty.append(f"{d}: in-vitro exposure ({dur:.0f} h) is much longer than "
                                   f"the half-life ({pks[d].half_life_h:.1f} h).")
    if eff.matrix.schedule not in ("simultaneous",):
        uncertainty.append(f"Experimental schedule is '{eff.matrix.schedule}'; compatibility of "
                           "the clinical schedule is not assessed.")
    return ExposureAssessment(a, b, eff.cell_line, status, reasons,
                              {k: v.__dict__ for k, v in pks.items()}, comparison, durations,
                              assumptions, limitations, uncertainty, prov, sources, synthetic)


def pk_coverage(drugs: list[str], pk_records: list[PKRecord],
                registry: DrugRegistry | None = None) -> pd.DataFrame:
    """Coverage report: which drugs have usable PK (total/unbound Cmax, half-life, AUC)."""
    rows = []
    for d in sorted(set(drugs)):
        s = summarize_drug_pk(d, pk_records, _mw(registry, d))
        rows.append(dict(drug=d, n_records=s.n_records, cmax_total=s.cmax_total_um is not None,
                         cmax_unbound=s.cmax_unbound_um is not None,
                         unbound_method=s.cmax_unbound_method, half_life=s.half_life_h is not None,
                         auc=s.auc_total_um_h is not None, is_synthetic=s.is_synthetic,
                         conversion_errors=len(s.conversion_errors)))
    return pd.DataFrame(rows)
