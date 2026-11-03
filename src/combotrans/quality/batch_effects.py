"""Batch / plate effect diagnostics.

Dose effects must be removed before comparing batches, otherwise batches that happen to
contain more high-dose wells look "different". For every experiment-dose cell measured in
more than one batch, the residual of each measurement from the cell median is computed;
residuals are then compared across batches with the Kruskal-Wallis test. A batch effect is
flagged when p < alpha **and** the spread of batch median residuals exceeds a minimum
effect size (so trivial differences in very large datasets are not flagged).

This is a diagnostic, not a correction: ComboTrans does not batch-correct responses.
"""

from __future__ import annotations

import pandas as pd
from scipy.stats import kruskal

from combotrans.config import quality_rules
from combotrans.core.enums import Severity
from combotrans.quality.models import QCWarning


def batch_diagnostics(df: pd.DataFrame, scope: str, column: str = "batch"
                      ) -> tuple[list[QCWarning], dict]:
    rules = quality_rules()["batch"]
    d = df[(df["control_type"] == "none")].copy()
    if column not in d or d[column].astype(str).str.strip().eq("").all():
        return [], {"column": column, "status": "no batch information"}
    d = d[d[column].astype(str).str.strip() != ""]
    keys = ["experiment_id", "conc_a_um", "conc_b_um"]
    multi = d.groupby(keys)[column].transform("nunique") > 1
    d = d[multi]
    if d.empty or d[column].nunique() < 2:
        return [], {"column": column, "status": "batches not overlapping at any dose cell"}
    d["resid"] = d["inhibition"] - d.groupby(keys)["inhibition"].transform("median")
    groups = [g["resid"].to_numpy() for _, g in d.groupby(column) if len(g) >= 3]
    if len(groups) < 2:
        return [], {"column": column, "status": "too few measurements per batch"}
    stat, p = kruskal(*groups)
    med = d.groupby(column)["resid"].median()
    spread = float(med.max() - med.min())
    summary = {"column": column, "n_batches": int(d[column].nunique()), "kruskal_h": float(stat),
               "p_value": float(p), "median_residual_by_batch": med.round(4).to_dict(),
               "effect_size_range": spread}
    warns = []
    if p < rules["kruskal_alpha"] and spread >= rules["min_effect_size"]:
        warns.append(QCWarning(
            code="POSSIBLE_BATCH_EFFECT", severity=Severity.WARNING, scope=scope,
            detected=f"Dose-adjusted responses differ between {column}es (Kruskal-Wallis "
                     f"p={p:.2g}; median residual range {spread:.2f}).",
            why_it_matters="Systematic batch differences can masquerade as synergy differences "
                           "or as poor reproducibility.",
            affected_analyses=["bliss", "hsa", "loewe", "zip", "reproducibility"],
            correction="Analyse batches separately, include batch as a stratification factor, "
                       "or repeat the affected batch.",
            details=summary))
    summary["status"] = "flagged" if warns else "no evidence of batch effect"
    summary["median_residual_by_batch"] = {str(k): float(v) for k, v in
                                           summary["median_residual_by_batch"].items()}
    return warns, summary
