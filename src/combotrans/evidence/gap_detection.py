"""Evidence-gap identification and prioritisation.

Gaps are generated only from limitations actually detected in the assessment. Each gap is
ranked lexicographically (not by a composite score) on:

1. ``could_change_conclusion`` — counterfactual test: the affected dimension is set to
   favourable and to unfavourable and the category rules are re-applied; if either changes
   the category, resolving the gap could change the research conclusion;
2. ``importance`` — scientific importance of the missing evidence (documented per category);
3. ``affects_current_assessment`` — the gap currently forces a dimension to
   insufficient/context-dependent;
4. ``feasibility`` — how readily the evidence can be obtained (3 = curation/literature,
   2 = standard new experiment, 1 = difficult/new model).
"""

from __future__ import annotations

from combotrans.core.enums import GapCategory
from combotrans.evidence.integration import classify
from combotrans.evidence.models import DimensionAssessment, EvidenceGap

# category -> (dimension, importance, feasibility)
GAP_PROPERTIES: dict[GapCategory, tuple[str, int, int]] = {
    GapCategory.MISSING_PK: ("exposure", 3, 3),
    GapCategory.MISSING_UNBOUND_EXPOSURE: ("exposure", 2, 3),
    GapCategory.EXPOSURE_INCOMPATIBILITY: ("exposure", 3, 2),
    GapCategory.MISSING_NORMAL_CELL: ("selectivity", 3, 2),
    GapCategory.NONCOMPARABLE_SELECTIVITY: ("selectivity", 2, 2),
    GapCategory.INSUFFICIENT_DOSE_COVERAGE: ("efficacy", 2, 2),
    GapCategory.MISSING_MONOTHERAPY_CONTROLS: ("efficacy", 3, 2),
    GapCategory.INSUFFICIENT_REPLICATION: ("reproducibility", 3, 2),
    GapCategory.MISSING_SCHEDULE: ("reproducibility", 2, 3),
    GapCategory.INCONSISTENT_MODELS: ("reproducibility", 2, 1),
    GapCategory.CONFLICTING_EVIDENCE: ("reproducibility", 3, 1),
    GapCategory.MISSING_BIOLOGICAL_CONTEXT: ("biology", 1, 3),
    GapCategory.UNCERTAIN_DRUG_IDENTITY: ("efficacy", 3, 3),
    GapCategory.INCOMPLETE_PROVENANCE: ("reproducibility", 1, 3),
}


def _could_change(dims: dict[str, DimensionAssessment], dimension: str) -> bool:
    if dimension not in dims:
        return False
    base, _ = classify(dims)
    for alt in ("favourable", "unfavourable"):
        d2 = {k: v.model_copy() for k, v in dims.items()}
        d2[dimension] = d2[dimension].model_copy(update={"direction": alt})
        if classify(d2)[0] != base:
            return True
    return False


def make_gap(category: GapCategory, description: str, dims: dict[str, DimensionAssessment],
             details: dict | None = None) -> EvidenceGap:
    dim, importance, feasibility = GAP_PROPERTIES[category]
    affects = dim in dims and dims[dim].direction in ("insufficient", "context_dependent",
                                                      "unfavourable")
    return EvidenceGap(category=category, dimension=dim, description=description,
                       importance=importance, feasibility=feasibility,
                       could_change_conclusion=_could_change(dims, dim),
                       affects_current_assessment=affects, details=details or {})


def prioritise(gaps: list[EvidenceGap]) -> list[EvidenceGap]:
    return sorted(gaps, key=lambda g: (not g.could_change_conclusion, -g.importance,
                                       not g.affects_current_assessment, -g.feasibility))


def detect_gaps(ctx: dict, dims: dict[str, DimensionAssessment]) -> list[EvidenceGap]:
    """``ctx`` holds module outputs: efficacy, exposure, selectivity, reproducibility,
    biology (optional), drug_identity (dict drug -> status), schedule."""
    gaps: list[EvidenceGap] = []
    eff, exp, sel, rep = ctx["efficacy"], ctx["exposure"], ctx["selectivity"], ctx["reproducibility"]
    a, b, cl = eff.drug_a, eff.drug_b, eff.cell_line

    # --- efficacy / QC -----------------------------------------------------------------
    codes = {w.code: w for w in eff.qc.warnings}
    if "MISSING_MONOTHERAPY" in codes:
        gaps.append(make_gap(GapCategory.MISSING_MONOTHERAPY_CONTROLS, codes[
            "MISSING_MONOTHERAPY"].detected, dims, {"drugs": [a, b], "cell_line": cl}))
    if {"DOSE_GRID_INCOMPLETE", "SPARSE_MONOTHERAPY"} & codes.keys() or eff.fit_errors:
        gaps.append(make_gap(GapCategory.INSUFFICIENT_DOSE_COVERAGE,
                             "; ".join([codes[c].detected for c in ("DOSE_GRID_INCOMPLETE",
                                                                     "SPARSE_MONOTHERAPY")
                                        if c in codes] +
                                       [f"fit {k}: {v}" for k, v in eff.fit_errors.items()]),
                             dims, {"design": eff.qc.design.value, "n_conc_a": eff.qc.n_conc_a,
                                    "n_conc_b": eff.qc.n_conc_b}))
    for drug, status in (ctx.get("drug_identity") or {}).items():
        if status in ("unmapped", "ambiguous"):
            gaps.append(make_gap(GapCategory.UNCERTAIN_DRUG_IDENTITY,
                                 f"{drug}: identifier {status} in the drug registry.", dims,
                                 {"drug": drug, "status": status}))

    # --- exposure ------------------------------------------------------------------------
    for drug in (a, b):
        pk = exp.pk[drug]
        if pk["cmax_total_um"] is None and pk["cmax_unbound_um"] is None:
            gaps.append(make_gap(GapCategory.MISSING_PK, f"No human Cmax for {drug}.", dims,
                                 {"drug": drug}))
        elif pk["cmax_unbound_um"] is None:
            gaps.append(make_gap(GapCategory.MISSING_UNBOUND_EXPOSURE,
                                 f"Only total Cmax available for {drug}; unbound fraction "
                                 "missing.", dims, {"drug": drug}))
    if exp.status.value == "suggests_incompatibility":
        best = (exp.comparison or {}).get("best_cell") or {}
        gaps.append(make_gap(GapCategory.EXPOSURE_INCOMPATIBILITY,
                             f"Effective concentrations exceed human exposure (limiting ratio "
                             f"{best.get('limiting_ratio', float('nan')):.2g}).", dims, best))

    # --- selectivity --------------------------------------------------------------------
    if sel.status.value == "insufficient_evidence":
        gaps.append(make_gap(GapCategory.MISSING_NORMAL_CELL, " ".join(sel.missing_evidence)
                             or "No normal-cell combination data.", dims,
                             {"normal_models": [n["cell_line"] for n in sel.normal_models],
                              # Recorded for the record only; it does not choose the comparator.
                              "cancer_tissue": sel.cancer_tissue,
                              "off_compartment_models": [
                                  n["cell_line"] for n in sel.normal_models
                                  if not n.get("in_permitted_compartment")],
                              "duration_h": eff.matrix.duration_h, "assay": eff.matrix.assay}))
    elif sel.status.value == "not_comparable":
        gaps.append(make_gap(GapCategory.NONCOMPARABLE_SELECTIVITY, " ".join(sel.reasons), dims,
                             {"duration_h": eff.matrix.duration_h, "assay": eff.matrix.assay}))

    # --- reproducibility ----------------------------------------------------------------
    st = rep.status.value
    if st in ("single_study", "insufficient_evidence"):
        gaps.append(make_gap(GapCategory.INSUFFICIENT_REPLICATION,
                             f"{len({u['unit_id'] for u in rep.units})} independent evidence "
                             f"unit(s) from {len(rep.experiments)} experiment(s).", dims,
                             {"cell_line": cl}))
    if st == "contradictory":
        gaps.append(make_gap(GapCategory.CONFLICTING_EVIDENCE, "; ".join(rep.contradictions),
                             dims, {"contradictions": rep.contradictions}))
    if st == "partially_reproduced":
        gaps.append(make_gap(GapCategory.INCONSISTENT_MODELS, " ".join(rep.reasons), dims))
    if any(e["schedule"] == "unknown" for e in rep.experiments) or \
            eff.matrix.schedule in ("unknown", "mixed"):
        gaps.append(make_gap(GapCategory.MISSING_SCHEDULE,
                             "Treatment schedule not reported for at least one experiment.",
                             dims))
    if any(not (e.get("publication") or "").strip() and not e.get("is_synthetic")
           for e in rep.experiments):
        gaps.append(make_gap(GapCategory.INCOMPLETE_PROVENANCE,
                             "Publication identifier missing for at least one experiment.", dims))

    # --- biology ------------------------------------------------------------------------
    bio = ctx.get("biology")
    if bio is not None and not bio.available.get("targets"):
        gaps.append(make_gap(GapCategory.MISSING_BIOLOGICAL_CONTEXT,
                             "; ".join(bio.notes) or "No target annotation.", dims))
    return prioritise(gaps)
