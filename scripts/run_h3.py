"""Formal H3 (docs/research_protocol.md; pre-specified in docs/validation_protocol.md Addendum F).

Are single-laboratory synergy calls reproduced in an independent laboratory? Units are drug
pair x cell line tested by >= 2 DrugCombDB sources. Effects are DrugCombDB's published
block Bliss (the dose-level file was not available), averaged over a source's replicate
blocks, with variances from the pooled within-source replicate variance.

    python scripts/run_h3.py --scored drugcombs_scored.csv \
        --v7 validation/results/drugcombdb_v7_units.csv --out validation/results/h3
"""

from __future__ import annotations

import argparse
import json
import platform
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans import __version__
from combotrans.config import evidence_rules
from combotrans.core.provenance import sha256_file
from combotrans.harmonization.cell_line_normalization import cell_line_key
from combotrans.harmonization.drug_normalization import normalize_name
from combotrans.reproducibility.agreement import cluster_bootstrap, spearman, wilson
from combotrans.reproducibility.heterogeneity import direction
from combotrans.reproducibility.meta_analysis import random_effects

SEED = 20261215
N_BOOT = 2000
THRESHOLD = 10.0
# Contiguous ID ranges of drugcombs_scored.csv (Addendum F; verified against Addendum B counts)
SOURCE_BOUNDS = [(1, 92_208, "ONEIL"), (92_209, 132_368, "CLOUD"),
                 (132_369, 443_972, "ALMANAC"), (443_973, 10 ** 9, "OTHER")]
EXPECTED_BLOCKS = {"ONEIL": 92_208, "CLOUD": 40_160, "ALMANAC": 311_604}


def assign_source(ids: pd.Series) -> pd.Series:
    out = pd.Series(pd.NA, index=ids.index, dtype="string")
    for lo, hi, name in SOURCE_BOUNDS:
        out[(ids >= lo) & (ids <= hi)] = name
    return out


def load_blocks(path: str) -> pd.DataFrame:
    d = pd.read_csv(path)
    d["source"] = assign_source(d["ID"])
    counts = d["source"].value_counts().to_dict()
    for src, n in EXPECTED_BLOCKS.items():
        if counts.get(src) != n:
            raise SystemExit(f"{src}: {counts.get(src)} blocks, expected {n}; wrong file?")
    k1, k2 = d["Drug1"].map(normalize_name), d["Drug2"].map(normalize_name)
    d["pair"] = [" | ".join(sorted([str(a), str(b)])) for a, b in zip(k1, k2, strict=True)]
    d["cell_line"] = d["Cell line"].map(cell_line_key)
    return d


def pooled_replicate_variance(d: pd.DataFrame) -> dict[str, dict]:
    """Within-unit replicate variance per source, pooled over units with >= 2 blocks."""
    out = {}
    for src, g in d.groupby("source"):
        s = g.groupby(["pair", "cell_line"])["Bliss"].agg(["var", "count"])
        s = s[(s["count"] >= 2) & s["var"].notna()]
        df = (s["count"] - 1).sum()
        out[src] = {"pooled_var": float(((s["count"] - 1) * s["var"]).sum() / df) if df else None,
                    "df": int(df), "n_units_with_replicates": int(len(s))}
    return out


def unit_table(d: pd.DataFrame, pooled: dict) -> pd.DataFrame:
    per = d.groupby(["pair", "cell_line"])["source"].agg(lambda s: sorted(set(s)))
    multi = per[per.map(len) >= 2]
    sub = d.set_index(["pair", "cell_line"]).loc[multi.index].reset_index()
    s = (sub.groupby(["pair", "cell_line", "source"])["Bliss"]
         .agg(effect="mean", n_blocks="count", rep_var="var").reset_index())
    s["v_pooled"] = [pooled[src]["pooled_var"] / n for src, n in
                     zip(s["source"], s["n_blocks"], strict=True)]
    s["v_unit"] = np.where(s["n_blocks"] >= 3, s["rep_var"] / s["n_blocks"], s["v_pooled"])
    # avoid zero variance (identical replicates) in the sensitivity analysis
    s["v_unit"] = np.where(s["v_unit"] > 0, s["v_unit"], s["v_pooled"])
    return s, multi


def wide(s: pd.DataFrame, a: str, b: str) -> pd.DataFrame:
    w = s.pivot_table(index=["pair", "cell_line"], columns="source",
                      values=["effect", "n_blocks", "v_pooled", "v_unit"])
    w.columns = [f"{v}_{src}" for v, src in w.columns]
    w = w.dropna(subset=[f"effect_{a}", f"effect_{b}"]).reset_index()
    for src in (a, b):
        w[f"call_{src}"] = [direction(x, THRESHOLD) for x in w[f"effect_{src}"]]
    return w


def concordance(w: pd.DataFrame, disc: str, held: str, call: str | None) -> dict:
    dc, hc = w[f"call_{disc}"].to_numpy(), w[f"call_{held}"].to_numpy()
    m = (dc != "additive") if call is None else (dc == call)
    n, k = int(m.sum()), int((dc[m] == hc[m]).sum())

    def stat(idx: np.ndarray) -> float | None:
        mm = m[idx]
        return float(np.mean(dc[idx][mm] == hc[idx][mm])) if mm.any() else None

    return {"k": k, "n": n, "proportion": k / n if n else None, "wilson95": list(wilson(k, n)),
            "cluster_bootstrap95": cluster_bootstrap(w["pair"].to_numpy(), stat, seed=SEED,
                                                     n=N_BOOT)}


def heterogeneity(w: pd.DataFrame, a: str, b: str, var: str, i2_high: float) -> dict:
    i2 = []
    for r in w.itertuples(index=False):
        rr = random_effects([getattr(r, f"effect_{a}"), getattr(r, f"effect_{b}")],
                            [getattr(r, f"{var}_{a}"), getattr(r, f"{var}_{b}")])
        i2.append(rr.i2)
    i2 = np.asarray(i2)
    diff = (w[f"effect_{b}"] - w[f"effect_{a}"]).to_numpy()
    dv = (w[f"{var}_{a}"] + w[f"{var}_{b}"]).to_numpy()
    across = random_effects(diff, dv)
    return {"per_unit_i2": {"median": float(np.median(i2)),
                            "q25": float(np.quantile(i2, 0.25)),
                            "q75": float(np.quantile(i2, 0.75)),
                            "n_ge_i2_high": int((i2 >= i2_high).sum()),
                            "proportion_ge_i2_high": float(np.mean(i2 >= i2_high)),
                            "i2_high": i2_high},
            "across_units_difference": {"definition": f"{b} - {a}", **across.to_dict()},
            "_i2": i2}


def exploratory_precise(w: pd.DataFrame, disc: str, held: str) -> dict:
    y, v = w[f"effect_{disc}"].to_numpy(), w[f"v_pooled_{disc}"].to_numpy()
    syn = w[f"call_{disc}"].to_numpy() == "synergy"
    precise = syn & (y - 1.959964 * np.sqrt(v) > THRESHOLD)
    loose = syn & ~precise
    hs = w[f"call_{held}"].to_numpy() == "synergy"

    def rate(mask):
        return lambda idx: float(np.mean(hs[idx][mask[idx]])) if mask[idx].any() else None

    def diff(idx):
        p, q = rate(precise)(idx), rate(loose)(idx)
        return None if p is None or q is None else p - q

    ci = cluster_bootstrap(w["pair"].to_numpy(), {"precise": rate(precise), "point_only":
                                                   rate(loose), "difference": diff},
                           seed=SEED, n=N_BOOT)
    out = {}
    for name, mask in (("precise", precise), ("point_only", loose)):
        n, k = int(mask.sum()), int((hs & mask).sum())
        out[name] = {"k": k, "n": n, "proportion": k / n if n else None,
                     "wilson95": list(wilson(k, n)), "cluster_bootstrap95": ci[name]}
    pp, pl = out["precise"]["proportion"], out["point_only"]["proportion"]
    out["difference"] = {"estimate": None if pp is None or pl is None else pp - pl,
                         "cluster_bootstrap95": ci["difference"]}
    return out


def v7_check(w: pd.DataFrame, v7_path: str | None) -> dict | None:
    if not v7_path or not Path(v7_path).exists():
        return None
    v7 = pd.read_csv(v7_path)
    out = {}
    m = w.merge(v7, on=["pair", "cell_line"], how="inner")
    for src in ("ALMANAC", "ONEIL"):
        x = np.where(m["source_1"] == src, m["effect_1"], m["effect_2"])
        out[src] = {"n_units": int(len(m)), "spearman": spearman(m[f"effect_{src}"].to_numpy(), x),
                    "mean_diff_db_minus_v7": float(np.mean(m[f"effect_{src}"] - x))}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scored", required=True)
    ap.add_argument("--v7", default="validation/results/drugcombdb_v7_units.csv")
    ap.add_argument("--out", default="validation/results/h3")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    i2_high = float(evidence_rules()["reproducibility"]["i2_high"])

    d = load_blocks(a.scored)
    pooled = pooled_replicate_variance(d)
    s, multi = unit_table(d, pooled)
    combos = multi.map("+".join).value_counts().to_dict()
    n_ge3 = int((multi.map(len) >= 3).sum())
    A, B = "ALMANAC", "ONEIL"
    w = wide(s, A, B)

    report: dict = {
        "protocol": "docs/validation_protocol.md#addendum-f", "software_version": __version__,
        "python": platform.python_version(), "run_at": datetime.now(UTC).isoformat(),
        "inputs": {Path(a.scored).name: sha256_file(a.scored)},
        "effect": "DrugCombDB published block Bliss (pp), mean over a source's blocks",
        "threshold_pp": THRESHOLD, "seed": SEED, "n_boot": N_BOOT,
        "source_blocks": d["source"].value_counts().to_dict(),
        "pooled_replicate_variance": pooled,
        "units_with_ge2_sources": int(len(multi)), "source_combinations": combos,
        "units_with_ge3_sources": n_ge3, "n_units_analysed": int(len(w)),
        "direction_table": pd.crosstab(w[f"call_{A}"], w[f"call_{B}"]).to_dict(orient="index"),
    }
    conc = {}
    for disc, held in ((A, B), (B, A)):
        conc[f"{disc}_to_{held}"] = {c or "non_additive": concordance(w, disc, held, c)
                                     for c in ("synergy", "antagonism", None)}
    report["E1_heldout_concordance"] = conc
    het = heterogeneity(w, A, B, "v_pooled", i2_high)
    w["i2_pooled_var"] = het.pop("_i2")
    het_s = heterogeneity(w, A, B, "v_unit", i2_high)
    w["i2_unit_var"] = het_s.pop("_i2")
    report["E2_heterogeneity"] = {"primary_pooled_variance": het,
                                  "sensitivity_unit_variance": het_s}
    report["E3_single_vs_replicated"] = {
        "status": "not estimable" if n_ge3 == 0 else "estimable",
        "reason": f"{n_ge3} units have >= 3 independent sources (two to replicate, one held "
                  "out); not replaced by a within-laboratory proxy (Addendum F)"}
    report["E4_exploratory_precise_vs_point"] = {f"{disc}_to_{held}": exploratory_precise(
        w, disc, held) for disc, held in ((A, B), (B, A))}
    report["E5_check_vs_v7"] = v7_check(w, a.v7)

    syn_upper = [conc[k]["synergy"]["wilson95"][1] for k in conc]
    i2_all = het["across_units_difference"]["i2"]
    report["interpretation"] = {
        "premise_supported": bool(all(u is not None and u < 0.5 for u in syn_upper)),
        "between_lab_dominant": bool(i2_all >= i2_high),
        "h3_proper": "untested (no unit with >= 3 independent sources)" if n_ge3 == 0
        else "see E3",
    }
    w.to_csv(out / "h3_units.csv", index=False)
    (out / "h3_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(json.dumps({k: v for k, v in report.items() if k != "direction_table"}, indent=2,
                     default=str))


if __name__ == "__main__":
    main()
