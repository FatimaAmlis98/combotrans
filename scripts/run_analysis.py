"""Assess every combination in a workspace and compare synergy-only vs translational ranking.

    python scripts/run_analysis.py --demo --out results/demo_run
    python scripts/run_analysis.py --out results/run            # imported data

Writes assessments.csv, gaps.csv, ranking_comparison.json and one JSON per combination.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from combotrans.evidence.prioritization import compare_rankings
from combotrans.reporting.json import to_jsonable
from combotrans.workflow import Workspace, assess_combination


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--out", default="results/run")
    ap.add_argument("--n-resamples", type=int, default=100)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ws = Workspace.load_demo() if a.demo else Workspace.load()
    rows, gaps = [], []
    for p in ws.combinations()[["drug_a", "drug_b"]].drop_duplicates().itertuples(index=False):
        r = assess_combination(ws, p.drug_a, p.drug_b, n_resamples=a.n_resamples)
        A = r.assessment
        rows.append({"combination_id": A.combination_id, "drug_a": A.drug_a, "drug_b": A.drug_b,
                     "cell_line": A.cell_line, "category": A.category.value,
                     "bliss_mean": A.synergy_only_rank_basis.get("bliss_mean"),
                     "zip_mean": A.synergy_only_rank_basis.get("zip_mean"),
                     **{f"{k}_status": v.status for k, v in A.dimensions.items()},
                     "evidence_completeness": A.evidence_completeness,
                     "contains_synthetic_data": A.contains_synthetic_data})
        gaps += [{"combination_id": A.combination_id, **g.model_dump(mode="json")}
                 for g in A.gaps]
        (out / f"{A.combination_id}.json").write_text(json.dumps(to_jsonable(r.to_dict()),
                                                                 indent=1))
    pd.DataFrame(rows).to_csv(out / "assessments.csv", index=False)
    pd.DataFrame(gaps).to_csv(out / "gaps.csv", index=False)
    cmp = compare_rankings(rows)
    (out / "ranking_comparison.json").write_text(json.dumps(to_jsonable(cmp), indent=2))
    print(pd.DataFrame(rows)[["combination_id", "drug_a", "drug_b", "category",
                              "bliss_mean"]].to_string(index=False))
    print(f"Kendall tau (Bliss vs category): {cmp['kendall_tau']}; top-synergy demoted: "
          f"{cmp.get('top_synergy_demoted')}")


if __name__ == "__main__":
    main()
