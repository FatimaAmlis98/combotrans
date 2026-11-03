"""Monotherapy selectivity index with explicit validity checks.

    SI = IC50_normal / IC50_cancer

SI > 1 means the drug is more potent in the cancer model. The calculation is **refused**
(``valid=False`` with reasons) when:

* either dose-response fit failed or has R² below the acceptance threshold;
* the two experiments used different assays or response representations;
* exposure durations differ by more than the configured tolerance;
* both IC50 values are censored in a way that makes the ratio uninformative.

When one IC50 is censored (not reached within the tested range), a **bound** is reported
(e.g. SI > 4.2) instead of a point estimate.

Note: a monotherapy SI does not describe combination selectivity (see response_comparison).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from combotrans.efficacy.dose_response import DoseResponseFit


@dataclass
class SelectivityIndex:
    drug: str
    valid: bool
    si: float | None = None
    qualifier: str = "="  # "=", ">", "<", "undefined"
    ic50_cancer: tuple[float | None, str] | None = None
    ic50_normal: tuple[float | None, str] | None = None
    reasons: list[str] = field(default_factory=list)


def comparability(cancer_meta: dict, normal_meta: dict, max_duration_diff_h: float
                  ) -> list[str]:
    issues = []
    if (cancer_meta.get("assay") or "") != (normal_meta.get("assay") or ""):
        issues.append(f"Different assays (cancer: {cancer_meta.get('assay') or 'unknown'}, "
                      f"normal: {normal_meta.get('assay') or 'unknown'}).")
    dc, dn = cancer_meta.get("duration_h"), normal_meta.get("duration_h")
    if dc is None or dn is None:
        issues.append("Exposure duration unknown for at least one model.")
    elif abs(dc - dn) > max_duration_diff_h:
        issues.append(f"Exposure durations differ ({dc:g} h vs {dn:g} h).")
    if set(cancer_meta.get("response_types", [])) != set(normal_meta.get("response_types", [])):
        issues.append("Different response representations.")
    return issues


def selectivity_index(drug: str, fit_cancer: DoseResponseFit | None,
                      fit_normal: DoseResponseFit | None, comparability_issues: list[str],
                      min_r2: float = 0.8) -> SelectivityIndex:
    reasons = list(comparability_issues)
    for label, f in (("cancer", fit_cancer), ("normal", fit_normal)):
        if f is None:
            reasons.append(f"No dose-response fit for {drug} in the {label} model.")
        elif not f.is_acceptable(min_r2):
            reasons.append(f"Poor {label} fit for {drug} (R²={f.r2:.2f}).")
    if reasons:
        return SelectivityIndex(drug, False, reasons=reasons)
    ic_c = fit_cancer.absolute_ic(0.5)
    ic_n = fit_normal.absolute_ic(0.5)
    out = SelectivityIndex(drug, True, ic50_cancer=ic_c, ic50_normal=ic_n)
    (vc, qc), (vn, qn) = ic_c, ic_n
    if qc == "=" and qn == "=":
        out.si = vn / vc
    elif qc == "=" and qn == ">":
        out.si, out.qualifier = fit_normal.conc_max / vc, ">"
        out.reasons.append("IC50 not reached in the normal model: SI is a lower bound.")
    elif qc == "<" and qn == "=":
        out.si, out.qualifier = vn / fit_cancer.conc_min, ">"
        out.reasons.append("Cancer IC50 below lowest tested concentration: SI is a lower bound.")
    elif qc == ">" and qn == "=":
        out.si, out.qualifier = vn / fit_cancer.conc_max, "<"
        out.reasons.append("IC50 not reached in the cancer model: SI is an upper bound.")
    elif qc == "=" and qn == "<":
        out.si, out.qualifier = fit_normal.conc_min / vc, "<"
        out.reasons.append("Normal IC50 below lowest tested concentration: SI is an upper bound.")
    else:
        out.valid, out.qualifier = False, "undefined"
        out.reasons.append(f"Both IC50 values censored/undefined (cancer '{qc}', normal '{qn}').")
    return out
