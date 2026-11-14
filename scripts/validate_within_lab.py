"""V8 — within-laboratory replication: Sanger original vs validation anchored screen.

Pre-specified in docs/validation_protocol.md, Addendum C (committed before this script was
written or run). Inputs are the figshare files of Jaaks et al. 2022 (project 117084); they
are not redistributed. Usage:

    python scripts/validate_within_lab.py --original "<original fitted csv>" \
        --validation "<validation fitted csv>"
"""

from __future__ import annotations

import argparse
import json
import platform
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from combotrans import __version__
from combotrans.core.provenance import sha256_file
from combotrans.reproducibility.heterogeneity import direction

SEED = 20261114
N_BOOT = 2000
THRESHOLD = 10.0
CATS = ("antagonism", "additive", "synergy")
UNIT = ["COMBI_ID", "SIDM", "anchor_conc"]
COLS = ["BARCODE", "COMBI_ID", "Tissue", "CELL_LINE_NAME", "SIDM", "ANCHOR_ID", "ANCHOR_NAME",
        "ANCHOR_CONC", "LIBRARY_ID", "LIBRARY_NAME", "LIBRARY_CONC", "SYNERGY_DELTA_EMAX",
        "SYNERGY_DELTA_XMID", "Synergy"]
OUT = Path(__file__).resolve().parents[1] / "validation" / "results"


# ----------------------------------------------------------------------- statistics
def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float | None, float | None]:
    if n == 0:
        return None, None
    p = k / n
    den = 1 + z ** 2 / n
    centre = (p + z ** 2 / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return float(centre - half), float(centre + half)


def kappa(a: np.ndarray, b: np.ndarray, cats: tuple = CATS) -> float | None:
    n = len(a)
    if n == 0:
        return None
    po = float(np.mean(a == b))
    pe = float(sum(np.mean(a == c) * np.mean(b == c) for c in cats))
    return None if pe == 1 else (po - pe) / (1 - pe)


def rho(x: np.ndarray, y: np.ndarray) -> float | None:
    if len(x) < 3:
        return None
    r = spearmanr(x, y).statistic
    return None if not np.isfinite(r) else float(r)


def replication(a: np.ndarray, b: np.ndarray) -> float | None:
    """Among units synergistic in a, the share synergistic in b."""
    m = a == "synergy"
    return float(np.mean(b[m] == "synergy")) if m.any() else None


def cluster_bootstrap(clusters: np.ndarray, stat, n: int = N_BOOT,
                      seed: int = SEED) -> list[float | None]:
    """Percentile 95 % CI of stat(row_index) resampling whole clusters with replacement.

    ``clusters`` labels each row (here: COMBI_ID); ``stat`` takes an integer index array.
    """
    rng = np.random.default_rng(seed)
    _, inverse = np.unique(clusters, return_inverse=True)
    members = [np.flatnonzero(inverse == g) for g in range(inverse.max() + 1)]
    vals = []
    for _ in range(n):
        pick = rng.integers(0, len(members), len(members))
        v = stat(np.concatenate([members[i] for i in pick]))
        if v is not None and np.isfinite(v):
            vals.append(v)
    if len(vals) < n * 0.9:
        return [None, None]
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def agreement(df: pd.DataFrame, x: str, y: str, boot: bool = True) -> dict:
    """Endpoints 1-3 for two effect columns (pp) of one unit table."""
    dx = np.array([direction(v, THRESHOLD) for v in df[x]])
    dy = np.array([direction(v, THRESHOLD) for v in df[y]])
    vx, vy, cl = df[x].to_numpy(), df[y].to_numpy(), df["COMBI_ID"].to_numpy()
    table = pd.crosstab(pd.Categorical(dx, CATS), pd.Categorical(dy, CATS), dropna=False)
    k_xy, n_xy = int(((dx == "synergy") & (dy == "synergy")).sum()), int((dx == "synergy").sum())
    n_yx = int((dy == "synergy").sum())
    out = {
        "n_units": len(df), "n_combinations": int(df["COMBI_ID"].nunique()),
        "n_cell_lines": int(df["SIDM"].nunique()),
        "spearman": rho(df[x].to_numpy(), df[y].to_numpy()),
        "direction_table": {r: {c: int(table.loc[r, c]) for c in CATS} for r in CATS},
        "percent_agreement": float(np.mean(dx == dy)),
        "cohen_kappa": kappa(dx, dy),
        "replication_first_in_second": {"k": k_xy, "n": n_xy,
                                        "rate": k_xy / n_xy if n_xy else None,
                                        "wilson95": wilson(k_xy, n_xy)},
        "replication_second_in_first": {"k": k_xy, "n": n_yx,
                                        "rate": k_xy / n_yx if n_yx else None,
                                        "wilson95": wilson(k_xy, n_yx)},
    }
    if boot:  # each statistic uses the same seed, hence the same cluster resamples
        out["spearman_ci95_cluster"] = cluster_bootstrap(cl, lambda i: rho(vx[i], vy[i]))
        out["kappa_ci95_cluster"] = cluster_bootstrap(cl, lambda i: kappa(dx[i], dy[i]))
        out["replication_first_in_second"]["ci95_cluster"] = cluster_bootstrap(
            cl, lambda i: replication(dx[i], dy[i]))
        out["replication_second_in_first"]["ci95_cluster"] = cluster_bootstrap(
            cl, lambda i: replication(dy[i], dx[i]))
    return out


# ----------------------------------------------------------------------- data
def load(path: Path) -> tuple[pd.DataFrame, dict]:
    raw = pd.read_csv(path, usecols=COLS, dtype={"ANCHOR_ID": str, "LIBRARY_ID": str,
                                                 "ANCHOR_CONC": str, "BARCODE": str})
    n0 = len(raw)
    multi = raw["ANCHOR_ID"].str.contains("|", regex=False) | \
        raw["LIBRARY_ID"].str.contains("|", regex=False)
    d = raw[~multi].copy()
    missing = d["SYNERGY_DELTA_EMAX"].isna()
    d = d[~missing].copy()
    d["anchor_conc"] = pd.to_numeric(d["ANCHOR_CONC"]).round(6)
    d["library_conc"] = pd.to_numeric(d["LIBRARY_CONC"]).round(6)
    d["demax_pp"] = d["SYNERGY_DELTA_EMAX"] * 100.0
    d["flag"] = d["Synergy"].astype(float)
    return d, {"rows": n0, "excluded_multi_drug": int(multi.sum()),
               "excluded_missing_delta_emax": int(missing.sum()), "rows_used": len(d)}


def units(d: pd.DataFrame) -> pd.DataFrame:
    return (d.groupby(UNIT, sort=True)
            .agg(demax_pp=("demax_pp", "mean"), dxmid=("SYNERGY_DELTA_XMID", "mean"),
                 flag_share=("flag", "mean"), n_plates=("BARCODE", "nunique"),
                 library_conc=("library_conc", lambda s: tuple(sorted(set(s)))),
                 tissue=("Tissue", "first"), anchor=("ANCHOR_NAME", "first"),
                 library=("LIBRARY_NAME", "first"), cell_line=("CELL_LINE_NAME", "first"))
            .reset_index())


def replicate_split(d: pd.DataFrame) -> pd.DataFrame:
    """Endpoint 6: first vs second plate (sorted barcode) of units with >= 2 plates."""
    per_plate = d.groupby([*UNIT, "BARCODE"], sort=True)["demax_pp"].mean().reset_index()
    per_plate = per_plate.sort_values([*UNIT, "BARCODE"])
    per_plate["rank"] = per_plate.groupby(UNIT).cumcount()
    two = per_plate[per_plate["rank"] < 2].pivot_table(index=UNIT, columns="rank",
                                                       values="demax_pp")
    return two.dropna().rename(columns={0: "plate_1", 1: "plate_2"}).reset_index()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--original", type=Path, required=True)
    ap.add_argument("--validation", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()

    o, o_counts = load(a.original)
    v, v_counts = load(a.validation)
    uo, uv = units(o), units(v)
    m = uo.merge(uv, on=UNIT, suffixes=("_orig", "_val"))
    same_lib = m["library_conc_orig"] == m["library_conc_val"]
    excluded_lib = int((~same_lib).sum())
    m = m[same_lib].reset_index(drop=True)

    primary = agreement(m, "demax_pp_orig", "demax_pp_val")

    fo, fv = (m["flag_share_orig"] > 0.5), (m["flag_share_val"] > 0.5)
    flag_o = np.where(fo, "synergy", "not_synergy")
    flag_v = np.where(fv, "synergy", "not_synergy")
    sanger_flag = {"percent_agreement": float(np.mean(flag_o == flag_v)),
                   "cohen_kappa": kappa(flag_o, flag_v, ("synergy", "not_synergy")),
                   "flagged_original": int(fo.sum()), "flagged_validation": int(fv.sum()),
                   "flagged_both": int((fo & fv).sum())}
    xm = m.dropna(subset=["dxmid_orig", "dxmid_val"])
    dxmid = {"n_units": len(xm), "spearman": rho(xm["dxmid_orig"].to_numpy(),
                                                 xm["dxmid_val"].to_numpy())}

    split = replicate_split(o)
    noise = agreement(split, "plate_1", "plate_2")

    v5 = json.loads((OUT / "cross_screen_validation.json").read_text())
    v7 = json.loads((OUT / "drugcombdb_validation.json").read_text())
    v7_block = v7["V7"]
    comparison = {
        "V5_almanac_vs_sanger": {"spearman": v5["spearman_top"]["rho"],
                                 "cohen_kappa": v5["cohen_kappa"]},
        "V7_almanac_vs_oneil": {"spearman": v7_block["spearman"]["rho"],
                                "cohen_kappa": v7_block["cohen_kappa"]},
        "V8_within_lab": {"spearman": primary["spearman"],
                          "spearman_ci95": primary["spearman_ci95_cluster"],
                          "cohen_kappa": primary["cohen_kappa"],
                          "kappa_ci95": primary["kappa_ci95_cluster"]},
    }
    lo = primary["kappa_ci95_cluster"][0]
    cross = [x for x in (comparison["V5_almanac_vs_sanger"]["cohen_kappa"],
                         comparison["V7_almanac_vs_oneil"]["cohen_kappa"]) if x is not None]
    rule = ("lower 95% bound of V8 kappa exceeds the V5 and V7 kappa point estimates: "
            "low cross-laboratory agreement reported as mainly due to between-laboratory "
            "differences" if lo is not None and cross and lo > max(cross) else
            "V8 kappa lower bound does not exceed the cross-laboratory estimates: synergy calls "
            "reported as noisy even within one laboratory")

    result = {
        "protocol": "docs/validation_protocol.md#addendum-c",
        "software_version": __version__, "python": platform.python_version(),
        "run_at": datetime.now(UTC).isoformat(),
        "inputs": {a.original.name: sha256_file(a.original),
                   a.validation.name: sha256_file(a.validation)},
        "seed": SEED, "bootstrap_resamples": N_BOOT, "threshold_pp": THRESHOLD,
        "rows": {"original": o_counts, "validation": v_counts},
        "units": {"original": len(uo), "validation": len(uv),
                  "matched": len(m) + excluded_lib,
                  "excluded_library_conc_differs": excluded_lib, "analysed": len(m)},
        "primary_delta_emax": primary,
        "secondary_sanger_flag": sanger_flag,
        "secondary_delta_ic50": dxmid,
        "replicate_noise_original_split_plates": noise,
        "comparison": comparison,
        "interpretation_rule_outcome": rule,
        "caveats": ["validation combinations were selected from the original screen "
                    "(regression to the mean; replication of original synergy biased down)",
                    "AUC metrics unused: glossary descriptions of EXP/OBS AUC appear swapped"],
    }
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "within_lab_validation.json").write_text(json.dumps(result, indent=2))
    m.drop(columns=["library_conc_orig", "library_conc_val"]).to_csv(
        a.out / "within_lab_units.csv", index=False)
    print(json.dumps({k: result[k] for k in ("units", "comparison",
                                             "interpretation_rule_outcome")}, indent=2))


if __name__ == "__main__":
    main()
