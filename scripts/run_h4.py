"""H4 (docs/research_protocol.md; pre-specified in docs/validation_protocol.md Addendum E).

Does the translational assessment re-prioritise a synergy-only ranking? For every dose
matrix (drug pair x cell line) the full workflow assigns a translational category; Kendall
tau-b between mean Bliss and the ordinal category score is reported with a cluster
bootstrap CI over drug pairs, plus the top-synergy matrices that are demoted.

    python scripts/run_h4.py --dataset nci_almanac --out validation/results/h4
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from combotrans import __version__
from combotrans.config import evidence_rules
from combotrans.core.enums import ExposureStatus
from combotrans.evidence.prioritization import CATEGORY_ORDER
from combotrans.reproducibility.agreement import wilson
from combotrans.workflow import Workspace, assess_combination

SEED = 20261214
N_BOOT = 2000
_WS: Workspace | None = None


def _init(datasets: list[str]) -> None:
    global _WS
    _WS = Workspace.load(datasets)


def _block(args: tuple[str, str, str]) -> dict:
    a, b, cell = args
    assert _WS is not None
    r = assess_combination(_WS, a, b, cell, n_resamples=20, bootstrap=False)
    A = r.assessment
    return {"drug_a": a, "drug_b": b, "cell_line": cell,
            "combination_id": A.combination_id,
            "bliss_mean": A.synergy_only_rank_basis.get("bliss_mean"),
            "zip_mean": A.synergy_only_rank_basis.get("zip_mean"),
            "category": A.category.value,
            "pk_both": r.exposure.status != ExposureStatus.INSUFFICIENT_PK_EVIDENCE,
            **{f"{k}_status": v.status for k, v in A.dimensions.items()},
            "evidence_completeness": A.evidence_completeness}


def _tau(df: pd.DataFrame) -> float | None:
    if len(df) < 2 or df["category_score"].nunique() < 2:
        return None
    t = kendalltau(df["bliss_mean"], df["category_score"], variant="b").statistic
    return None if pd.isna(t) else float(t)


def analyse(df: pd.DataFrame) -> dict:
    df = df[df["bliss_mean"].notna()].copy()
    df["category_score"] = df["category"].map(CATEGORY_ORDER)
    tau = kendalltau(df["bliss_mean"], df["category_score"], variant="b")
    pairs = df[["drug_a", "drug_b"]].drop_duplicates().to_numpy()
    groups = {tuple(p): g for p, g in df.groupby(["drug_a", "drug_b"])}
    rng = np.random.default_rng(SEED)
    boots = []
    for _ in range(N_BOOT):
        pick = pairs[rng.integers(0, len(pairs), len(pairs))]
        t = _tau(pd.concat([groups[tuple(p)] for p in pick], ignore_index=True))
        if t is not None:
            boots.append(t)
    ci = [float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))] if boots else None
    top_k = max(1, len(df) // 3)
    top = df.nlargest(top_k, "bliss_mean")
    demoted = top[top["category_score"] <= 2]
    lo, hi = wilson(len(demoted), len(top))
    return {
        "n_matrices": int(len(df)), "n_pairs": int(len(pairs)),
        "kendall_tau_b": None if pd.isna(tau.statistic) else float(tau.statistic),
        "p_value_naive": None if pd.isna(tau.pvalue) else float(tau.pvalue),
        "tau_cluster_bootstrap95": ci, "n_bootstrap_estimable": len(boots),
        "interpretation_rule_met_upper_bound_below_0_5": (ci is not None and ci[1] < 0.5),
        "top_third": {"k_demoted": int(len(demoted)), "n": int(len(top)),
                      "proportion": len(demoted) / len(top), "wilson95": [lo, hi],
                      "bliss_cutoff": float(top["bliss_mean"].min())},
        "category_counts": df["category"].value_counts().to_dict(),
        "category_by_dimension_status": (
            df.groupby(["category", "efficacy_status", "exposure_status",
                        "selectivity_status", "reproducibility_status"]).size()
            .rename("n").reset_index().to_dict("records")),
        "demoted": demoted[["drug_a", "drug_b", "cell_line", "bliss_mean", "category"]]
        .sort_values("bliss_mean", ascending=False).to_dict("records"),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="nci_almanac")
    ap.add_argument("--out", default="validation/results/h4")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ws = Workspace.load([a.dataset])
    jobs = list(ws.combinations()[["drug_a", "drug_b", "cell_line"]].drop_duplicates()
                .itertuples(index=False, name=None))
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=([a.dataset],)) as ex:
        rows = list(ex.map(_block, jobs, chunksize=8))
    df = pd.DataFrame(rows).sort_values(["drug_a", "drug_b", "cell_line"])
    df.to_csv(out / "h4_matrices.csv", index=False)
    report = {
        "hypothesis": "H4", "pre_specification": "docs/validation_protocol.md Addendum E",
        "dataset": a.dataset, "software_version": __version__,
        "rule_set_version": evidence_rules()["rule_set_version"],
        "run_timestamp": datetime.now(UTC).isoformat(),
        "primary_pk_both": analyse(df[df["pk_both"]]),
        "secondary_all": analyse(df),
    }
    (out / "h4_report.json").write_text(json.dumps(report, indent=2, default=str))
    for k in ("primary_pk_both", "secondary_all"):
        r = report[k]
        print(k, {x: r[x] for x in ("n_matrices", "n_pairs", "kendall_tau_b",
                                    "tau_cluster_bootstrap95", "top_third",
                                    "category_counts")})
    print(pd.DataFrame(report["primary_pk_both"]["category_by_dimension_status"])
          .to_string(index=False))


if __name__ == "__main__":
    main()
