"""V9 — synergy-threshold calibration; V10 — do replicates improve synergy calls?

Pre-specified in docs/validation_protocol.md, Addendum D (committed before this script was
written or run). Same inputs, exclusions and units as V8 (``validate_within_lab.py``). Usage:

    python scripts/validate_thresholds.py --original "<original fitted csv>" \
        --validation "<validation fitted csv>"
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans import __version__
from combotrans.core.provenance import sha256_file
from combotrans.reproducibility.agreement import (cluster_bootstrap, cohen_kappa,
                                                  replication_rate, spearman)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_within_lab import UNIT, load, units  # noqa: E402

SEED = 20261129
N_BOOT = 2000
THRESHOLDS = (5.0, 7.5, 10.0, 12.5, 15.0, 20.0, 25.0, 30.0)
DEFAULT = 10.0
OUT = Path(__file__).resolve().parents[1] / "validation" / "results"


def calls(x: np.ndarray, t: float) -> np.ndarray:
    return np.where(x > t, "synergy", np.where(x < -t, "antagonism", "additive"))


def boot(clusters: np.ndarray, stats: dict) -> dict:
    return cluster_bootstrap(clusters, stats, seed=SEED, n=N_BOOT)  # type: ignore[return-value]


# ----------------------------------------------------------------------- V9
def v9(m: pd.DataFrame) -> dict:
    x, y, cl = m["demax_pp_orig"].to_numpy(), m["demax_pp_val"].to_numpy(), m["COMBI_ID"].to_numpy()
    rows = []
    for t in THRESHOLDS:
        cx, cy = calls(x, t), calls(y, t)
        syn = cx == "synergy"

        def dir_rep(i, t=t):
            s = x[i] > t
            return float(np.mean(y[i][s] > 0)) if s.any() else None

        ci = boot(cl, {"replication": lambda i, cx=cx, cy=cy: replication_rate(cx[i], cy[i]),
                       "direction_replication": dir_rep,
                       "kappa": lambda i, cx=cx, cy=cy: cohen_kappa(cx[i], cy[i])})
        rows.append({
            "threshold_pp": t, "n_synergy_calls_original": int(syn.sum()),
            "replication": replication_rate(cx, cy), "replication_ci95": ci["replication"],
            "direction_replication": float(np.mean(y[syn] > 0)) if syn.any() else None,
            "direction_replication_ci95": ci["direction_replication"],
            "kappa": cohen_kappa(cx, cy), "kappa_ci95": ci["kappa"]})
    ref = next(r for r in rows if r["threshold_pp"] == DEFAULT)
    qualifying = [r["threshold_pp"] for r in rows if r["threshold_pp"] != DEFAULT
                  and r["direction_replication_ci95"][0] is not None
                  and ref["direction_replication_ci95"][1] is not None
                  and r["direction_replication_ci95"][0] > ref["direction_replication_ci95"][1]
                  and r["n_synergy_calls_original"] >= 0.5 * ref["n_synergy_calls_original"]]
    decision = (f"change recommended to the user: threshold(s) {qualifying} meet the "
                "pre-specified rule" if qualifying else
                "no threshold meets the pre-specified rule; the 10 pp default is consistent "
                "with the data")
    return {"n_units": len(m), "n_combinations": int(m["COMBI_ID"].nunique()),
            "by_threshold": rows, "qualifying_thresholds": qualifying, "decision": decision}


# ----------------------------------------------------------------------- V10
def three_plates(d: pd.DataFrame) -> pd.DataFrame:
    per_plate = (d.groupby([*UNIT, "BARCODE"], sort=True)["demax_pp"].mean().reset_index()
                 .sort_values([*UNIT, "BARCODE"]))
    per_plate["rank"] = per_plate.groupby(UNIT).cumcount()
    wide = per_plate[per_plate["rank"] < 3].pivot_table(index=UNIT, columns="rank",
                                                        values="demax_pp")
    return wide.dropna().rename(columns={0: "p1", 1: "p2", 2: "p3"}).reset_index()


def v10(o: pd.DataFrame) -> dict:
    w = three_plates(o)
    p1, p2, p3 = (w[c].to_numpy() for c in ("p1", "p2", "p3"))
    mean12 = (p1 + p2) / 2
    a, b, ref = calls(p1, DEFAULT), calls(mean12, DEFAULT), calls(p3, DEFAULT)
    cl = w["COMBI_ID"].to_numpy()

    def diff(f, g):
        def h(i):
            u, v = f(i), g(i)
            return None if u is None or v is None else v - u
        return h

    k_a = lambda i: cohen_kappa(a[i], ref[i])  # noqa: E731
    k_b = lambda i: cohen_kappa(b[i], ref[i])  # noqa: E731
    r_a = lambda i: replication_rate(a[i], ref[i])  # noqa: E731
    r_b = lambda i: replication_rate(b[i], ref[i])  # noqa: E731
    s_a = lambda i: spearman(p1[i], p3[i])  # noqa: E731
    s_b = lambda i: spearman(mean12[i], p3[i])  # noqa: E731
    ci = boot(cl, {"kappa_A": k_a, "kappa_B": k_b, "kappa_B_minus_A": diff(k_a, k_b),
                   "replication_A": r_a, "replication_B": r_b,
                   "replication_B_minus_A": diff(r_a, r_b),
                   "spearman_A": s_a, "spearman_B": s_b, "spearman_B_minus_A": diff(s_a, s_b)})
    full = np.arange(len(w))
    est = {k: f(full) for k, f in {"kappa_A": k_a, "kappa_B": k_b, "replication_A": r_a,
                                   "replication_B": r_b, "spearman_A": s_a,
                                   "spearman_B": s_b}.items()}
    for s in ("kappa", "replication", "spearman"):
        est[f"{s}_B_minus_A"] = est[f"{s}_B"] - est[f"{s}_A"]
    improves = ci["kappa_B_minus_A"][0] is not None and ci["kappa_B_minus_A"][0] > 0
    return {
        "n_units": len(w), "n_combinations": int(w["COMBI_ID"].nunique()),
        "n_synergy_calls": {"A_one_plate": int((a == "synergy").sum()),
                            "B_mean_of_two": int((b == "synergy").sum()),
                            "held_out_plate": int((ref == "synergy").sum())},
        "estimates": est, "ci95_cluster": ci,
        "interpretation": ("averaging two replicates measurably improves the reliability of "
                           "synergy calls (kappa B - A CI excludes 0)" if improves else
                           "no measurable improvement from averaging two replicates was shown"),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--original", type=Path, required=True)
    ap.add_argument("--validation", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()

    o, _ = load(a.original)
    v, _ = load(a.validation)
    m = units(o).merge(units(v), on=UNIT, suffixes=("_orig", "_val"))
    m = m[m["library_conc_orig"] == m["library_conc_val"]].reset_index(drop=True)

    result = {
        "protocol": "docs/validation_protocol.md#addendum-d",
        "software_version": __version__, "python": platform.python_version(),
        "run_at": datetime.now(UTC).isoformat(),
        "inputs": {a.original.name: sha256_file(a.original),
                   a.validation.name: sha256_file(a.validation)},
        "seed": SEED, "bootstrap_resamples": N_BOOT,
        "V9_threshold_calibration": v9(m),
        "V10_replicates": v10(o),
        "caveats": ["V9 inherits the V8 selection caveat (validation combinations chosen from "
                    "the original screen)",
                    "V10 plates of one unit may share a batch or run date: plate-to-plate, not "
                    "fully independent, reliability"],
    }
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "thresholds_validation.json").write_text(json.dumps(result, indent=2))
    print(json.dumps({"V9_decision": result["V9_threshold_calibration"]["decision"],
                      "V10": result["V10_replicates"]["interpretation"]}, indent=2))


if __name__ == "__main__":
    main()
