"""H1 (docs/research_protocol.md): exposure of synergistic combinations vs human PK.

Population: combination dose matrices (drug pair x cell line, cancer models) with mean Bliss
or mean ZIP synergy > ``efficacy.synergy_threshold`` (10 pp) AND curated human Cmax for
both drugs. Outcome: limiting ratio of the most favourable effective cell (mean inhibition
>= ``exposure.target_inhibition``) > ``exposure.incompatible_min_ratio`` (10), compared with
unbound Cmax where available and total Cmax otherwise. Reported as a proportion with a
Wilson 95 % CI. Matrices in the population where no cell reaches the target inhibition have
no limiting ratio and are reported separately (not counted in the denominator).

Pre-specified sensitivity analyses (reported, not used to change the primary result):
* S1 pair level: a drug pair is in the population if any of its matrices is; it counts as
  > 10 only if every qualifying matrix does (the pair's most favourable cell line);
* S2 QC: population restricted to matrices with efficacy status ``supported``;
* S3 synergistic cell: limiting ratio of the most favourable effective cell that is itself
  Bliss-synergistic (> 10 pp) instead of any effective cell;
* S4 total exposure: limiting ratio against total Cmax for both drugs (no protein-binding
  correction), since unbound Cmax rests on label binding values that can be bounds
  (e.g. axitinib "> 99 %").

    python scripts/run_h1.py --dataset nci_almanac --out validation/results/h1
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans import __version__
from combotrans.config import analysis_defaults, evidence_rules
from combotrans.config import analysis_defaults as _defaults
from combotrans.core.enums import ExposureStatus
from combotrans.efficacy.engine import run_efficacy
from combotrans.pharmacokinetics.compatibility import _mw, assess_exposure
from combotrans.pharmacokinetics.concentration_comparison import compare_matrix_to_pk
from combotrans.pharmacokinetics.exposure import summarize_drug_pk
from combotrans.reproducibility.agreement import wilson
from combotrans.workflow import Workspace

_WS: Workspace | None = None


def _init(datasets: list[str]) -> None:
    global _WS
    _WS = Workspace.load(datasets)


def _num(x):
    return None if x is None or not np.isfinite(x) else float(x)


def _block(args: tuple[str, str, str]) -> dict:
    a, b, cell = args
    ws = _WS
    assert ws is not None
    eff = run_efficacy(ws.data, a, b, cell, bootstrap=False, methods=("bliss", "zip"))
    exp = assess_exposure(eff, ws.pk_records, ws.drugs, ws.pk_profiles)
    lr_total = None
    if exp.status != ExposureStatus.INSUFFICIENT_PK_EVIDENCE:
        tot = [replace(summarize_drug_pk(d, ws.pk_records, _mw(ws.drugs, d)),
                       cmax_unbound_um=None) for d in (a, b)]
        if all(t.cmax_total_um for t in tot):
            ct = compare_matrix_to_pk(eff.matrix, tot[0], tot[1], eff.synergy.get("bliss"),
                                      _defaults()["exposure"]["target_inhibition"],
                                      _defaults()["efficacy"]["synergy_threshold"])
            lr_total = ct.best_cell.limiting_ratio if ct.best_cell else None
    bl = eff.synergy_summary.get("bliss") or {}
    zp = eff.synergy_summary.get("zip") or {}
    comp = exp.comparison or {}
    best, best_syn = comp.get("best_cell"), comp.get("best_synergistic_cell")
    return {
        "drug_a": a, "drug_b": b, "cell_line": cell,
        "efficacy_status": eff.status.value, "n_bio_replicates": eff.qc.n_bio_replicates,
        "bliss_mean": _num(bl.get("mean")), "zip_mean": _num(zp.get("mean")),
        "zip_unavailable_reason": None if zp.get("available") else zp.get("reason"),
        "max_inhibition": _num(eff.efficacy_summary.get("max_combination_inhibition")),
        "pk_both": exp.status != ExposureStatus.INSUFFICIENT_PK_EVIDENCE,
        "exposure_status": exp.status.value,
        "n_effective_cells": comp.get("n_effective_cells"),
        "limiting_ratio": best and best.get("limiting_ratio"),
        "best_conc_a_um": best and best.get("conc_a_um"),
        "best_conc_b_um": best and best.get("conc_b_um"),
        "basis_a": best and best.get("basis_a"), "basis_b": best and best.get("basis_b"),
        "ratio_a": best and best.get("ratio_a"), "ratio_b": best and best.get("ratio_b"),
        "limiting_ratio_synergistic_cell": best_syn and best_syn.get("limiting_ratio"),
        "limiting_ratio_total_cmax": lr_total,
    }


def _prop(k: int, n: int) -> dict:
    lo, hi = wilson(k, n) if n else (None, None)
    return {"k": int(k), "n": int(n), "proportion": (k / n) if n else None,
            "wilson95": [lo, hi]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="nci_almanac")
    ap.add_argument("--out", default="validation/results/h1")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    syn_thr = analysis_defaults()["efficacy"]["synergy_threshold"]
    lr_thr = evidence_rules()["exposure"]["incompatible_min_ratio"]

    ws = Workspace.load([a.dataset])
    blocks = ws.combinations()[["drug_a", "drug_b", "cell_line"]].drop_duplicates()
    jobs = list(blocks.itertuples(index=False, name=None))
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=([a.dataset],)) as ex:
        rows = list(ex.map(_block, jobs, chunksize=8))
    df = pd.DataFrame(rows).sort_values(["drug_a", "drug_b", "cell_line"])
    df["synergistic"] = (df["bliss_mean"] > syn_thr) | (df["zip_mean"] > syn_thr)
    df["in_population"] = df["synergistic"] & df["pk_both"]
    df["ratio_defined"] = df["limiting_ratio"].notna()
    df["outcome_gt10"] = df["limiting_ratio"] > lr_thr
    df.to_csv(out / "h1_matrices.csv", index=False)

    pop = df[df["in_population"]]
    est = pop[pop["ratio_defined"]]
    primary = _prop(int(est["outcome_gt10"].sum()), len(est))

    # S1 pair level
    pairs = (est.groupby(["drug_a", "drug_b"])
             .agg(n_matrices=("cell_line", "size"),
                  n_gt10=("outcome_gt10", "sum"),
                  min_limiting_ratio=("limiting_ratio", "min"),
                  median_limiting_ratio=("limiting_ratio", "median"))
             .reset_index())
    pairs["all_gt10"] = pairs["n_gt10"] == pairs["n_matrices"]
    pairs.to_csv(out / "h1_pairs.csv", index=False)
    s2 = est[est["efficacy_status"] == "supported"]
    s3 = pop[pop["limiting_ratio_synergistic_cell"].notna()]
    s4 = est[est["limiting_ratio_total_cmax"].notna()]
    basis = (est["basis_a"].fillna("") + "/" + est["basis_b"].fillna("")).value_counts()

    report = {
        "hypothesis": "H1",
        "definition": ("Proportion of combination dose matrices with mean Bliss or ZIP > "
                       f"{syn_thr} pp and curated Cmax for both drugs whose limiting ratio "
                       f"(most favourable cell with inhibition >= 50 %) exceeds {lr_thr}; "
                       "unbound Cmax where available, total otherwise."),
        "dataset": a.dataset, "software_version": __version__,
        "rule_set_version": evidence_rules()["rule_set_version"],
        "run_timestamp": datetime.now(UTC).isoformat(),
        "counts": {
            "matrices_total": len(df),
            "pairs_total": int(df[["drug_a", "drug_b"]].drop_duplicates().shape[0]),
            "matrices_with_pk_both": int(df["pk_both"].sum()),
            "pairs_with_pk_both": int(df[df["pk_both"]][["drug_a", "drug_b"]]
                                      .drop_duplicates().shape[0]),
            "matrices_synergistic": int(df["synergistic"].sum()),
            "matrices_synergistic_by_bliss": int((df["bliss_mean"] > syn_thr).sum()),
            "matrices_synergistic_by_zip": int((df["zip_mean"] > syn_thr).sum()),
            "matrices_in_population": len(pop),
            "population_without_effective_cell": int((~pop["ratio_defined"]).sum()),
            "zip_unavailable_in_pk_matrices": int(df[df["pk_both"]]["zip_mean"].isna().sum()),
        },
        "primary": primary,
        "limiting_ratio_distribution": (est["limiting_ratio"].describe(
            percentiles=[.1, .25, .5, .75, .9]).to_dict() if len(est) else {}),
        "comparison_basis_counts": basis.to_dict(),
        "sensitivity": {
            "S1_pair_level_all_matrices_gt10": _prop(int(pairs["all_gt10"].sum()), len(pairs)),
            "S2_efficacy_supported_only": _prop(int(s2["outcome_gt10"].sum()), len(s2)),
            "S3_synergistic_effective_cell": _prop(
                int((s3["limiting_ratio_synergistic_cell"] > lr_thr).sum()), len(s3)),
            "S4_total_cmax_both_drugs": _prop(
                int((s4["limiting_ratio_total_cmax"] > lr_thr).sum()), len(s4)),
        },
        "limitations": [
            "Matrices of the same drug pair across NCI-60 lines are not independent; the "
            "Wilson CI treats them as independent (S1 gives the pair-level view).",
            "ALMANAC dose matrices are 3x3 (4x4 with monotherapy); the most favourable "
            "effective cell is limited to tested concentrations.",
            "ZIP needs acceptable monotherapy fits; where unavailable, selection is by Bliss.",
            "Plasma Cmax vs nominal in-vitro concentration; tumour exposure, media protein "
            "binding and exposure duration are not accounted for.",
            "Exposure duration is not stored per row in the ALMANAC file.",
        ],
    }
    (out / "h1_report.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps({k: report[k] for k in ("counts", "primary", "sensitivity",
                                             "comparison_basis_counts")}, indent=2,
                     default=float))
    print(pairs.to_string(index=False))


if __name__ == "__main__":
    main()
