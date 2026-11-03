"""Cross-study reproducibility assessment for a drug pair.

Procedure
---------
1. Enumerate cancer-model experiments testing the pair (study_matching).
2. Estimate a study-level effect per experiment: mean Bliss synergy over combination cells
   (percentage points) with a bootstrap SE over biological replicates when ≥ 2 exist.
   Bliss is used because it is defined for sparse and anchored designs too, so every
   experiment can contribute the *same* quantity.
3. Group experiments into independent evidence units (experiment_independence); a unit's
   effect is the inverse-variance mean of its experiments (simple mean if SEs missing).
4. Stratify by treatment schedule (never pooled). Within the primary schedule:
   * consistency of effect direction across units (heterogeneity.consistency_summary);
   * random-effects meta-analysis (DL τ², HKSJ CI) when ≥ 2 units all have SEs;
   * leave-one-out sensitivity and subgroup by cell line.
5. Classify (configs/evidence_rules.yaml → reproducibility):
   0 experiments → INSUFFICIENT_EVIDENCE; 1 unit → SINGLE_STUDY;
   opposite significant directions → CONTRADICTORY;
   majority direction in ≥ consistent_fraction of units and (if pooled) the pooled CI
   excludes zero in that direction → REPRODUCED; otherwise PARTIALLY_REPRODUCED.
   I² ≥ i2_high is reported as heterogeneity in magnitude (not a downgrade by itself).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from combotrans.config import analysis_defaults, evidence_rules
from combotrans.core.enums import MatchCategory, ReproducibilityStatus
from combotrans.core.exceptions import InsufficientDataError
from combotrans.core.provenance import AnalysisProvenance, provenance_for
from combotrans.efficacy.bliss import bliss_matrix
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.efficacy.uncertainty import bootstrap_statistic
from combotrans.reproducibility.experiment_independence import (
    independence_edges,
    independent_units,
)
from combotrans.reproducibility.heterogeneity import consistency_summary, direction
from combotrans.reproducibility.meta_analysis import random_effects
from combotrans.reproducibility.sensitivity import leave_one_out, subgroup
from combotrans.reproducibility.study_matching import (
    experiments_for_pair,
    pairwise_matches,
    related_context,
)


@dataclass
class ReproducibilityAssessment:
    drug_a: str
    drug_b: str
    status: ReproducibilityStatus
    reproduced_direction: str | None
    reasons: list[str]
    experiments: list[dict]
    units: list[dict]
    matches: list[dict]
    independence_edges: list[dict]
    by_schedule: dict[str, dict]
    meta_analysis: dict | None
    sensitivity: dict
    related_context: list[dict]
    limitations: list[str]
    provenance: AnalysisProvenance
    contradictions: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        d = self.__dict__.copy()
        d["status"] = self.status.value
        d["provenance"] = self.provenance.model_dump(mode="json")
        return d


def experiment_effect(df: pd.DataFrame, exp: dict, a: str, b: str, n_resamples: int,
                      seed: int) -> dict:
    dur = None if pd.isna(exp["duration_h"]) else float(exp["duration_h"])
    try:
        m = build_dose_matrix(df, a, b, exp["cell_line"], exp["schedule"], dur,
                              study_ids=[exp["study_id"]])
    except InsufficientDataError as exc:
        return {"effect": None, "se": None, "note": str(exc)}
    if not np.isfinite(m.mono_a[1:]).any() or not np.isfinite(m.mono_b[1:]).any():
        return {"effect": None, "se": None, "note": "monotherapy missing; Bliss undefined"}

    def stat(mean: np.ndarray) -> float:
        s, _ = bliss_matrix(m, mean)
        sub = s[1:, 1:]
        return float(np.nanmean(sub)) if np.isfinite(sub).any() else np.nan

    bs = bootstrap_statistic(m, stat, n_resamples=n_resamples, seed=seed)
    return {"effect": bs.estimate, "se": bs.se if bs.estimable else None,
            "ci": (bs.ci_low, bs.ci_high) if bs.estimable else None, "n_bio": bs.n_units,
            "max_combination_inhibition": float(np.nanmax(m.mean[1:, 1:])),
            "note": "; ".join(bs.warnings)}


def _unit_table(exps: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (unit, sched), g in exps.groupby(["unit_id", "schedule"]):
        g = g[g["effect"].notna()]
        if g.empty:
            continue
        if g["se"].notna().all() and (g["se"] > 0).all():
            w = 1 / g["se"] ** 2
            eff = float((w * g["effect"]).sum() / w.sum())
            var = float(1 / w.sum())
        else:
            eff, var = float(g["effect"].mean()), None
        se = np.sqrt(var) if var else None
        rows.append(dict(unit_id=unit, schedule=sched, effect=eff, variance=var,
                         ci=(eff - 1.96 * se, eff + 1.96 * se) if se else None,
                         n_experiments=len(g), cell_lines="|".join(sorted(set(g["cell_line"]))),
                         datasets="|".join(sorted(set(g["dataset_id"]))),
                         studies="|".join(sorted(set(g["study_id"])))))
    return pd.DataFrame(rows)


def assess_reproducibility(df: pd.DataFrame, drug_a: str, drug_b: str,
                           n_resamples: int = 300) -> ReproducibilityAssessment:
    rules = evidence_rules()["reproducibility"]
    thr = analysis_defaults()["efficacy"]["synergy_threshold"]
    seed = analysis_defaults()["bootstrap"]["random_seed"]
    limitations = [
        "Study-level effect = mean Bliss synergy over tested combination cells; it depends on "
        "the dose range tested in each study.",
        "Few independent studies make heterogeneity estimates (τ², I²) imprecise.",
    ]
    exps = experiments_for_pair(df, drug_a, drug_b)
    prov = provenance_for("reproducibility", "Bliss study effects + DL/HKSJ random effects",
                          None, {"rules": rules, "synergy_threshold": thr,
                                 "rule_set_version": evidence_rules()["rule_set_version"]})
    rel = related_context(df, drug_a, drug_b).to_dict("records")
    if exps.empty:
        return ReproducibilityAssessment(
            drug_a, drug_b, ReproducibilityStatus.INSUFFICIENT_EVIDENCE, None,
            ["No cancer-model combination experiments found."], [], [], [], [], {}, None, {},
            rel, limitations, prov)
    exps, graph = independent_units(exps)
    effs = [experiment_effect(df, e, drug_a, drug_b, n_resamples, seed)
            for e in exps.to_dict("records")]
    exps["effect"] = [e["effect"] for e in effs]
    exps["se"] = [e["se"] for e in effs]
    exps["ci"] = [e.get("ci") for e in effs]
    exps["n_bio"] = [e.get("n_bio") for e in effs]
    exps["max_combination_inhibition"] = [e.get("max_combination_inhibition") for e in effs]
    exps["effect_note"] = [e.get("note", "") for e in effs]
    exps["direction"] = [direction(e, thr) for e in exps["effect"]]
    prov.experiment_ids = exps["experiment_id"].tolist()
    prov.dataset_ids = sorted(exps["dataset_id"].unique())
    units = _unit_table(exps)
    matches = pairwise_matches(exps)

    by_schedule: dict[str, dict] = {}
    for sched, g in units.groupby("schedule") if not units.empty else []:
        cons = consistency_summary(g["effect"].tolist(), g["ci"].tolist(), thr)
        entry: dict[str, Any] = {"n_units": len(g), "consistency": cons, "meta": None}
        if len(g) >= rules["min_independent_units"] and g["variance"].notna().all():
            r = random_effects(g["effect"], g["variance"],
                               analysis_defaults()["meta_analysis"]["ci_method"])
            entry["meta"] = r.to_dict()
        by_schedule[str(sched)] = entry

    reasons: list[str] = []
    contradictions: list[str] = []
    if units.empty:
        status, rep_dir = ReproducibilityStatus.INSUFFICIENT_EVIDENCE, None
        reasons.append("Experiments exist but no study-level effect could be estimated "
                       "(missing monotherapy data).")
        primary = None
    else:
        counts = units.groupby("schedule")["unit_id"].nunique()
        primary = sorted(counts.index, key=lambda s: (-counts[s], s != "simultaneous", s))[0]
        g = units[units["schedule"] == primary]
        entry = by_schedule[str(primary)]
        cons = entry["consistency"]
        rep_dir = cons["majority_direction"]
        reasons.append(f"Primary schedule '{primary}': {len(g)} independent evidence unit(s) "
                       f"from {len(exps)} experiment(s).")
        if len(g) < rules["min_independent_units"]:
            status = ReproducibilityStatus.SINGLE_STUDY
            reasons.append("Only one independent evidence unit: replication not established.")
        elif cons["contradictory"]:
            status = ReproducibilityStatus.CONTRADICTORY
            for u in g.to_dict("records"):
                contradictions.append(f"{u['unit_id']} ({u['studies']}; {u['cell_lines']}): "
                                      f"Bliss {u['effect']:+.1f} → {direction(u['effect'], thr)}")
            reasons.append("Independent units disagree in direction (synergy vs antagonism or "
                           "CIs on opposite sides of zero).")
        else:
            meta = entry["meta"]
            i2 = meta["i2"] if meta else None
            consistent = cons["fraction_majority"] >= rules["consistent_fraction"]
            pooled_ok = True
            if meta and rep_dir == "synergy":
                pooled_ok = meta["ci_low"] > 0
            elif meta and rep_dir == "antagonism":
                pooled_ok = meta["ci_high"] < 0
            if consistent and pooled_ok:
                status = ReproducibilityStatus.REPRODUCED
            else:
                status = ReproducibilityStatus.PARTIALLY_REPRODUCED
            reasons.append(f"{cons['fraction_majority']:.0%} of units show '{rep_dir}'"
                           + (f"; pooled {meta['ci_method']} 95% CI {meta['ci_low']:+.1f} to "
                              f"{meta['ci_high']:+.1f}; I²={i2:.0%}" if meta else
                              "; pooled analysis not possible (SE missing)") + ".")
            if i2 is not None and i2 >= rules["i2_high"]:
                reasons.append(f"Substantial heterogeneity in effect magnitude (I²={i2:.0%}); "
                               "direction is consistent but magnitudes differ between units.")
        if len(by_schedule) > 1:
            dirs = {s: e["consistency"]["majority_direction"] for s, e in by_schedule.items()}
            if len(set(dirs.values())) > 1:
                reasons.append(f"Effect direction differs by schedule: {dirs} (schedule "
                               "dependence; schedules are not pooled).")
    exact = (matches["category"] == MatchCategory.EXACT_REPLICATION.value).sum() \
        if not matches.empty else 0
    if exact:
        reasons.append(f"{exact} exact-replication experiment pair(s) identified (same cell "
                       "line, schedule, duration and assay).")
    sens: dict = {}
    if primary is not None:
        g = units[(units["schedule"] == primary) & units["variance"].notna()]
        if len(g) >= 3:
            sens["leave_one_out"] = leave_one_out(g)
        if len(g) >= 2:
            ex = exps[exps["schedule"] == primary][["unit_id", "cell_line"]].drop_duplicates(
                "unit_id")
            gg = g.merge(ex, on="unit_id", how="left", suffixes=("", "_first"))
            sens["subgroup_by_cell_line"] = subgroup(gg, "cell_line")
    return ReproducibilityAssessment(
        drug_a, drug_b, status, rep_dir, reasons,
        exps.drop(columns=["fingerprint"]).to_dict("records"), units.to_dict("records"),
        matches.to_dict("records"), independence_edges(graph), by_schedule,
        by_schedule.get(str(primary), {}).get("meta") if primary is not None else None, sens,
        rel, limitations, prov, contradictions)
