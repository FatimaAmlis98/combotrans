"""Therapeutic selectivity assessment (cancer vs non-malignant models).

Decision rules (configs/evidence_rules.yaml → selectivity):

1. No normal model tested with the combination → ``INSUFFICIENT_EVIDENCE`` (monotherapy SI
   reported for context only). Missing data is never interpreted as low toxicity.
2. Normal combination data exist but are not comparable (assay/duration/response type, or
   no shared dose grid) → ``NOT_COMPARABLE``.
3. For each comparable normal model, Δ_eff = mean(cancer − normal inhibition) over
   cancer-effective shared cells:
     Δ_eff ≥ min_mean_inhibition_difference  → selective in that model
     Δ_eff < max_nonselective_difference     → not selective in that model
     otherwise                               → context dependent
   If the cancer model never reaches the target inhibition on the shared grid, Δ over all
   shared cells is used and the result is at most ``CONTEXT_DEPENDENT``.
4. Overall: ``NOT_SELECTIVE`` if any comparable normal model is not selective (toxicity in
   any normal model matters); ``SELECTIVE`` if all are selective; else ``CONTEXT_DEPENDENT``.

Comparator compartment
----------------------
Only comparators in a permitted compartment (``configs/evidence_rules.yaml`` →
``selectivity.permitted_comparator_tissues``; haematopoietic and gut-epithelial) may SET the
status. Out-of-compartment comparators — including tissue-matched ones — are **partitioned,
not dropped**: they are scored and reported as context, flagged
``in_permitted_compartment = False``, with a note that they measure a compartment that is not
the usual source of dose-limiting toxicity. If every comparator is out of compartment the
status is ``INSUFFICIENT_EVIDENCE``, because off-compartment evidence is not evidence about
the compartment where dose-limiting toxicity usually arises.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from combotrans.config import analysis_defaults, evidence_rules
from combotrans.core.enums import SelectivityStatus
from combotrans.core.exceptions import CurveFitError, InsufficientDataError
from combotrans.core.provenance import AnalysisProvenance, provenance_for
from combotrans.efficacy.dose_response import DoseResponseFit, fit_hill
from combotrans.efficacy.engine import EfficacyResult
from combotrans.efficacy.matrix import DoseMatrix, build_dose_matrix
from combotrans.selectivity.normal_models import normal_models_for_pair
from combotrans.selectivity.response_comparison import compare_combination
from combotrans.selectivity.selectivity_index import comparability, selectivity_index
from combotrans.selectivity.toxicity_evidence import missing_normal_evidence


@dataclass
class SelectivityAssessment:
    drug_a: str
    drug_b: str
    cancer_cell_line: str
    status: SelectivityStatus
    reasons: list[str]
    normal_models: list[dict]
    combination_comparisons: list[dict]
    monotherapy_si: list[dict]
    missing_evidence: list[str]
    limitations: list[str]
    provenance: AnalysisProvenance
    per_model_status: dict[str, str] = field(default_factory=dict)
    #: The cancer model's tissue. Recorded for the record only — it does NOT choose the
    #: comparator (see the module docstring).
    cancer_tissue: str | None = None

    def to_dict(self) -> dict[str, Any]:
        d = self.__dict__.copy()
        d["status"] = self.status.value
        d["provenance"] = self.provenance.model_dump(mode="json")
        return d


def _meta(m: DoseMatrix) -> dict:
    return {"assay": m.assay, "duration_h": m.duration_h, "response_types": m.response_types}


def _fit(conc, resp) -> DoseResponseFit | None:
    try:
        return fit_hill(conc, resp, fix_bottom=0.0)
    except CurveFitError:
        return None


def _mono_fit_from_df(df: pd.DataFrame, drug: str, cell_line: str) -> DoseResponseFit | None:
    d = df[(df["cell_line"] == cell_line) & (df["control_type"] == "none")]
    a = d[(d["drug_a"] == drug) & (d["conc_b_um"] == 0) & (d["conc_a_um"] > 0)]
    b = d[(d["drug_b"] == drug) & (d["conc_a_um"] == 0) & (d["conc_b_um"] > 0)]
    conc = list(a["conc_a_um"]) + list(b["conc_b_um"])
    resp = list(a["inhibition"]) + list(b["inhibition"])
    if len(set(conc)) < 3:
        return None
    return _fit(conc, resp)


def assess_selectivity(df: pd.DataFrame, eff: EfficacyResult) -> SelectivityAssessment:
    rules = evidence_rules()["selectivity"]
    target = analysis_defaults()["exposure"]["target_inhibition"]
    min_r2 = analysis_defaults()["dose_response"]["min_r2_acceptable"]
    a, b, mc = eff.drug_a, eff.drug_b, eff.matrix
    normals = normal_models_for_pair(df, a, b)
    tissue = None
    if "tissue" in df:
        t = df.loc[df["cell_line"] == eff.cell_line, "tissue"].astype(str)
        tissue = t.iloc[0] if len(t) and t.iloc[0] else None
    missing = missing_normal_evidence(a, b, eff.cell_line, tissue, normals, mc.duration_h,
                                      mc.assay)
    limitations = [
        "In-vitro normal-cell models capture only some toxicities (e.g. not organ-level, "
        "immune or cumulative toxicity).",
        "Selectivity depends on the choice of normal model, and a tissue-matched normal model "
        "measures the wrong compartment: the dose-limiting toxicities of cancer medicines are "
        "frequently in tissues other than the tumour's origin — bone marrow and gut epithelium "
        "above all — and especially so among the overlapping toxicities of drugs with "
        "different mechanisms. Comparators are therefore restricted to haematopoietic and "
        "gut-epithelial readouts for setting the status (configs/evidence_rules.yaml → "
        "selectivity.permitted_comparator_tissues); out-of-compartment comparators are "
        "reported as context. Basis: Adam Palmer (UNC Chapel Hill), December 2026; Meyer CT "
        "et al., Med 2026;7(5):101103, doi:10.1016/j.medj.2026.101103. [CITATION GAP: the "
        "Teicher paper measuring tumour cell kill alongside bone-marrow granulocyte-macrophage "
        "colony-forming unit toxicity belongs here; at least five Teicher papers share that "
        "design, so the exact reference must be taken from Palmer's email before it is cited "
        "— see docs/scientific_methodology.md and the implementation plan §4.3.]",
    ]
    prov = provenance_for("selectivity", "cancer-vs-normal inhibition difference; SI",
                          None, {"rules": rules, "target_inhibition": target,
                                 "rule_set_version": evidence_rules()["rule_set_version"]})
    reasons: list[str] = []
    fits_c = eff.fit_objects()
    mono_si = []
    for _, row in normals.iterrows():
        for drug, key in ((a, "a"), (b, "b")):
            fn = _mono_fit_from_df(df, drug, row["cell_line"])
            meta_n = {"assay": row["assays"].split("|")[0] if row["assays"] else "",
                      "duration_h": float(row["durations_h"].split("|")[0])
                      if row["durations_h"] else None,
                      "response_types": sorted(
                          set(row["response_types"].split("|")))
                      if row.get("response_types") else []}
            issues = comparability(_meta(mc), meta_n, rules["max_duration_difference_h"])
            si = selectivity_index(drug, fits_c.get(key), fn, issues, min_r2)
            d = si.__dict__.copy()
            d["normal_cell_line"] = row["cell_line"]
            d["normal_tissue"] = row.get("tissue")
            d["in_permitted_compartment"] = bool(row.get("in_permitted_compartment", False))
            mono_si.append(d)

    comps: list[dict] = []
    per_model: dict[str, str] = {}
    for _, row in normals[normals["has_combination"]].iterrows() if not normals.empty else []:
        try:
            mn = build_dose_matrix(df, a, b, row["cell_line"])
        except InsufficientDataError:
            continue
        issues = comparability(_meta(mc), _meta(mn), rules["max_duration_difference_h"])
        comp = compare_combination(mc, mn, target)
        comp["comparability_issues"] = issues
        comp["experiment_ids"] = mn.experiment_ids
        prov.experiment_ids += mn.experiment_ids
        if issues or comp["n_shared_cells"] == 0:
            st = SelectivityStatus.NOT_COMPARABLE
            comp["reason"] = "; ".join(issues) or comp.get("note", "")
        else:
            delta = comp["mean_delta_effective"]
            basis = "cancer-effective cells"
            if delta is None:
                delta, basis = comp["mean_delta_all"], "all shared cells (cancer target not reached)"
            if delta >= rules["min_mean_inhibition_difference"]:
                st = SelectivityStatus.SELECTIVE if basis == "cancer-effective cells" \
                    else SelectivityStatus.CONTEXT_DEPENDENT
            elif delta < rules["max_nonselective_difference"]:
                st = SelectivityStatus.NOT_SELECTIVE
            else:
                st = SelectivityStatus.CONTEXT_DEPENDENT
            comp["reason"] = (f"Mean cancer−normal inhibition difference {delta:+.2f} over "
                              f"{basis}.")
        comp["status"] = st.value
        row_in_compartment = bool(row.get("in_permitted_compartment", False))
        comp["in_permitted_compartment"] = row_in_compartment
        comp["normal_tissue"] = row.get("tissue")
        if not row_in_compartment:
            comp["compartment_note"] = (
                f"Reported as context only: {row['cell_line']} ({row.get('tissue')}) is not a "
                "permitted comparator compartment, so it measures a compartment that is not "
                "the usual source of dose-limiting toxicity and does not set the selectivity "
                "status.")
        per_model[row["cell_line"]] = st.value
        comps.append(comp)

    prov.experiment_ids = sorted(set(prov.experiment_ids + mc.experiment_ids))
    # Partition, do not filter: out-of-compartment comparators stay in `comps` as context but
    # are excluded from the set that may set the status.
    in_compartment = [c for c in comps if c.get("in_permitted_compartment")]
    off_compartment = [c for c in comps if not c.get("in_permitted_compartment")]
    if off_compartment:
        lines = ", ".join(f"{c['normal_cell_line']} ({c.get('normal_tissue')})"
                          for c in off_compartment)
        reasons.append(
            f"Out-of-compartment comparators reported as context only ({lines}): they measure a "
            "compartment that is not the usual source of dose-limiting toxicity. A "
            "tissue-matched comparator is off-compartment, not preferable.")
    comparable = [c for c in in_compartment
                  if c["status"] != SelectivityStatus.NOT_COMPARABLE.value]
    if not comps:
        status = SelectivityStatus.INSUFFICIENT_EVIDENCE
        reasons.append("No non-malignant model was tested with the combination.")
    elif not in_compartment:
        status = SelectivityStatus.INSUFFICIENT_EVIDENCE
        reasons.append("No comparator in a permitted compartment (haematopoietic or "
                       "gut-epithelial) was tested with the combination; the available "
                       "comparators are out of compartment. Absence of in-compartment "
                       "evidence is not evidence of absence of toxicity.")
    elif not comparable:
        status = SelectivityStatus.NOT_COMPARABLE
        reasons.append("In-compartment normal-model combination data exist but are not "
                       "comparable with the cancer experiment: "
                       + " | ".join(c["reason"] for c in in_compartment))
    else:
        sts = {c["status"] for c in comparable}
        if SelectivityStatus.NOT_SELECTIVE.value in sts:
            status = SelectivityStatus.NOT_SELECTIVE
        elif sts == {SelectivityStatus.SELECTIVE.value}:
            status = SelectivityStatus.SELECTIVE
        else:
            status = SelectivityStatus.CONTEXT_DEPENDENT
        reasons += [f"{c['normal_cell_line']}: {c['reason']} → {c['status']}" for c in comparable]
    return SelectivityAssessment(a, b, eff.cell_line, status, reasons,
                                 normals.to_dict("records"), comps, mono_si, missing,
                                 limitations, prov, per_model, tissue)
