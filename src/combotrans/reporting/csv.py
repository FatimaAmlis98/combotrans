"""CSV report: flattened tables written into one ZIP archive."""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import pandas as pd


def tables(bundle: dict) -> dict[str, pd.DataFrame]:
    a = bundle["assessment"]
    eff = bundle["efficacy"]
    out: dict[str, pd.DataFrame] = {}
    out["assessment_summary"] = pd.DataFrame([{
        "combination_id": a["combination_id"], "drug_a": a["drug_a"], "drug_b": a["drug_b"],
        "cell_line": a["cell_line"], "category": a["category"],
        "category_rationale": " | ".join(a["category_rationale"]),
        "evidence_completeness": a["evidence_completeness"],
        "rule_set_version": a["rule_set_version"], "software_version": a["software_version"],
        "analysis_timestamp": a["analysis_timestamp"],
        "contains_synthetic_data": a["contains_synthetic_data"]}])
    out["dimensions"] = pd.DataFrame([{
        "dimension": k, "status": v["status"], "direction": v["direction"],
        "completeness": v["completeness"], "study_quality": v["study_quality"],
        "rationale": " | ".join(v["rationale"]), "uncertainty": " | ".join(v["uncertainty"]),
        "conflicts": " | ".join(v["conflicts"]), "limitations": " | ".join(v["limitations"])}
        for k, v in a["dimensions"].items()])
    out["evidence_gaps"] = pd.DataFrame(a["gaps"]).drop(columns=["details"], errors="ignore")
    out["synergy_summary"] = pd.DataFrame([{
        "metric": k, "available": v.get("available"), "mean": v.get("mean"),
        "max": v.get("max"), "min": v.get("min"),
        "ci_low": (v.get("bootstrap") or {}).get("ci_low"),
        "ci_high": (v.get("bootstrap") or {}).get("ci_high"),
        "reason_unavailable": v.get("reason")} for k, v in eff["synergy_summary"].items()])
    rows = []
    ca, cb = eff["conc_a_um"], eff["conc_b_um"]
    for i, a_ in enumerate(ca):
        for j, b_ in enumerate(cb):
            r = {"conc_a_um": a_, "conc_b_um": b_,
                 "mean_inhibition": eff["mean_inhibition"][i][j]}
            for m, mat in eff["synergy_matrices"].items():
                r[f"{m}_synergy"] = None if mat is None else mat[i][j]
            rows.append(r)
    out["dose_matrix"] = pd.DataFrame(rows)
    out["experiments"] = pd.DataFrame(bundle["reproducibility"]["experiments"])
    pk_rows = [dict(drug=d, **r) for d, s in bundle["exposure"]["pk"].items()
               for r in s.get("records", [])]
    out["pk_evidence"] = pd.DataFrame(pk_rows)
    out["qc_warnings"] = pd.DataFrame(eff["qc"]["warnings"])
    return out


def write_csv_zip(bundle: dict, path: str | Path) -> Path:
    p = Path(path)
    with zipfile.ZipFile(p, "w", zipfile.ZIP_DEFLATED) as z:
        for name, df in tables(bundle).items():
            buf = io.StringIO()
            df.to_csv(buf, index=False)
            z.writestr(f"{name}.csv", buf.getvalue())
    return p
