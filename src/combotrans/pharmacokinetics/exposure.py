"""Human exposure summaries per drug from curated PK records.

``summarize_drug_pk`` converts every record to canonical units (µM, µM·h, h, fraction) using
the verified molecular weight from the drug registry for mass units, then selects the
records used for comparison:

* Cmax total: highest-quality available record (steady-state preferred), reported with all
  alternatives so the choice is transparent.
* Cmax unbound: reported directly if available; otherwise derived from Cmax total × fu
  (see :mod:`unbound_fraction`); otherwise ``None`` — never assumed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from combotrans.core.enums import PKParameter
from combotrans.core.exceptions import InsufficientDataError, UnitConversionError
from combotrans.core.models import PKRecord
from combotrans.harmonization.units import auc_to_micromolar_hours, time_to_hours, to_micromolar
from combotrans.pharmacokinetics.unbound_fraction import derive_unbound, fu_from_protein_binding


@dataclass
class NormalizedPK:
    record: PKRecord
    value: float | None
    unit: str
    error: str | None = None


@dataclass
class DrugPKSummary:
    drug: str
    n_records: int
    cmax_total_um: float | None = None
    cmax_total_record: str | None = None
    cmax_unbound_um: float | None = None
    cmax_unbound_method: str | None = None
    cmax_unbound_caveats: list[str] = field(default_factory=list)
    fu: float | None = None
    auc_total_um_h: float | None = None
    auc_unbound_um_h: float | None = None
    half_life_h: float | None = None
    dosing_interval_h: float | None = None
    steady_state: bool | None = None
    regimen: str | None = None
    route: str | None = None
    population: str | None = None
    variability_cv_percent: float | None = None
    active_metabolites: list[str] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)
    conversion_errors: list[str] = field(default_factory=list)
    is_synthetic: bool = False
    records: list[dict[str, Any]] = field(default_factory=list)

    @property
    def has_any_exposure(self) -> bool:
        return self.cmax_total_um is not None or self.cmax_unbound_um is not None


def normalize_record(rec: PKRecord, molecular_weight: float | None) -> NormalizedPK:
    p = rec.parameter
    try:
        if p in (PKParameter.CMAX_TOTAL, PKParameter.CMAX_UNBOUND, PKParameter.CSS_AVG_TOTAL,
                 PKParameter.CMIN_TOTAL):
            return NormalizedPK(rec, to_micromolar(rec.value, rec.unit, molecular_weight), "uM")
        if p in (PKParameter.AUC_TOTAL, PKParameter.AUC_UNBOUND):
            return NormalizedPK(rec, auc_to_micromolar_hours(rec.value, rec.unit,
                                                             molecular_weight), "uM*h")
        if p in (PKParameter.HALF_LIFE, PKParameter.TMAX):
            return NormalizedPK(rec, time_to_hours(rec.value, rec.unit), "h")
        if p == PKParameter.FRACTION_UNBOUND:
            v = rec.value / 100.0 if rec.unit.strip() == "%" else rec.value
            return NormalizedPK(rec, v, "fraction")
        if p == PKParameter.PROTEIN_BINDING:
            return NormalizedPK(rec, fu_from_protein_binding(rec.value), "fraction_unbound")
    except (UnitConversionError, ValueError) as exc:
        return NormalizedPK(rec, None, "", str(exc))
    return NormalizedPK(rec, None, "", f"unsupported parameter {p}")


def _pick(items: list[NormalizedPK]) -> NormalizedPK | None:
    ok = [i for i in items if i.value is not None]
    if not ok:
        return None
    # prefer steady-state, then non-synthetic, then larger n_subjects
    return sorted(ok, key=lambda i: (not bool(i.record.steady_state), i.record.is_synthetic,
                                     -(i.record.n_subjects or 0)))[0]


def summarize_drug_pk(drug: str, records: list[PKRecord], molecular_weight: float | None
                      ) -> DrugPKSummary:
    recs = [r for r in records if r.drug == drug]
    s = DrugPKSummary(drug=drug, n_records=len(recs))
    if not recs:
        return s
    norm = [normalize_record(r, molecular_weight) for r in recs]
    s.conversion_errors = [f"{n.record.record_id}: {n.error}" for n in norm if n.error]
    s.records = [dict(record_id=n.record.record_id, parameter=n.record.parameter.value,
                      reported=f"{n.record.value} {n.record.unit}", normalized=n.value,
                      normalized_unit=n.unit, error=n.error, citation=n.record.source_citation,
                      population=n.record.population, regimen=n.record.regimen,
                      is_synthetic=n.record.is_synthetic) for n in norm]
    s.sources = sorted({r.source_citation for r in recs})
    s.is_synthetic = any(r.is_synthetic for r in recs)
    by = {p: [n for n in norm if n.record.parameter == p] for p in PKParameter}

    ct = _pick(by[PKParameter.CMAX_TOTAL])
    if ct:
        s.cmax_total_um, s.cmax_total_record = ct.value, ct.record.record_id
        s.steady_state = ct.record.steady_state
        s.dosing_interval_h = ct.record.dosing_interval_h
        s.regimen, s.route, s.population = ct.record.regimen, ct.record.route, ct.record.population
        s.variability_cv_percent = ct.record.variability_cv_percent
    fu_rec = _pick(by[PKParameter.FRACTION_UNBOUND] + by[PKParameter.PROTEIN_BINDING])
    if fu_rec:
        s.fu = fu_rec.value
    cu = _pick(by[PKParameter.CMAX_UNBOUND])
    if cu:
        s.cmax_unbound_um, s.cmax_unbound_method = cu.value, "reported"
        if ct is None:  # regimen context from the unbound record
            s.steady_state = cu.record.steady_state
            s.dosing_interval_h = cu.record.dosing_interval_h
            s.regimen, s.route = cu.record.regimen, cu.record.route
            s.population = cu.record.population
            s.variability_cv_percent = cu.record.variability_cv_percent
    elif ct and fu_rec:
        try:
            d = derive_unbound(ct.value, fu_rec.value, ct.record.model_dump(),
                               fu_rec.record.model_dump())
            s.cmax_unbound_um, s.cmax_unbound_method = d.value_um, "derived (Cmax_total × fu)"
            s.cmax_unbound_caveats = d.caveats
        except (InsufficientDataError, ValueError) as exc:
            s.cmax_unbound_caveats = [f"Unbound Cmax not derived: {exc}"]
    at = _pick(by[PKParameter.AUC_TOTAL])
    if at:
        s.auc_total_um_h = at.value
        if s.fu is not None:
            s.auc_unbound_um_h = at.value * s.fu
    au = _pick(by[PKParameter.AUC_UNBOUND])
    if au:
        s.auc_unbound_um_h = au.value
    th = _pick(by[PKParameter.HALF_LIFE])
    if th:
        s.half_life_h = th.value
    s.active_metabolites = sorted({r.active_metabolite for r in recs if r.active_metabolite})
    return s
