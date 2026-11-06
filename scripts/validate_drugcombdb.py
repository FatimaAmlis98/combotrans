"""V6 and V7 of docs/validation_protocol.md (Addendum B) on DrugCombDB.

    python scripts/validate_drugcombdb.py --response drugcombs_response.csv \
        --scored drugcombs_scored.csv --out validation/results

Pre-analysis clarification (recorded before effects were computed): units are matched across
sources by ComboTrans' exact keys — drugs by ``normalize_name`` (case/space/hyphen-insensitive)
and cell lines by ``cell_line_key`` (case/punctuation-insensitive); no fuzzy matching.
"""

from __future__ import annotations

import argparse
import json
import platform
import warnings
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from combotrans import __version__
from combotrans.core.exceptions import CurveFitError, InsufficientDataError
from combotrans.core.provenance import sha256_file
from combotrans.efficacy.engine import run_efficacy
from combotrans.harmonization.cell_line_normalization import cell_line_key
from combotrans.harmonization.deduplication import orient_pairs
from combotrans.harmonization.drug_normalization import normalize_name
from combotrans.ingestion.drugcombdb import (
    harmonize_drugcombdb,
    read_response,
    read_scored,
    source_vehicle_checks,
)
from combotrans.reproducibility.engine import assess_reproducibility
from combotrans.reproducibility.heterogeneity import direction

SEED = 20261103
THRESHOLD = 10.0


def wilson(k: int, n: int, z: float = 1.959964):
    if n == 0:
        return None, None
    p = k / n
    den = 1 + z ** 2 / n
    c = (p + z ** 2 / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return float(c - h), float(c + h)


def kappa(a: list[str], b: list[str]) -> float | None:
    n = len(a)
    if not n:
        return None
    po = np.mean([x == y for x, y in zip(a, b, strict=True)])
    pe = sum((a.count(c) / n) * (b.count(c) / n) for c in set(a) | set(b))
    return None if pe == 1 else float((po - pe) / (1 - pe))


def block_table(resp: pd.DataFrame, scored: pd.DataFrame) -> pd.DataFrame:
    first = resp.groupby("BlockID").agg(source=("source", "first"), drug_row=("DrugRow", "first"),
                                        drug_col=("DrugCol", "first")).reset_index()
    b = first.merge(scored[["BlockID", "cell_line", "ZIP", "Bliss", "Loewe", "HSA"]],
                    on="BlockID", how="left")
    k1, k2 = b["drug_row"].map(normalize_name), b["drug_col"].map(normalize_name)
    b["pair_key"] = [" | ".join(sorted([x, y])) for x, y in zip(k1, k2, strict=True)]
    b["cell_key"] = b["cell_line"].map(cell_line_key)
    return b


def v6(resp: pd.DataFrame, scored: pd.DataFrame, blocks: pd.DataFrame, n: int = 500) -> dict:
    rng = np.random.default_rng(SEED)
    oneil = blocks[blocks["source"] == "ONEIL"]
    pick = oneil.iloc[rng.choice(len(oneil), size=min(n, len(oneil)), replace=False)]
    sub = resp[resp["BlockID"].isin(set(pick["BlockID"]))]
    imp = harmonize_drugcombdb(sub, scored)
    d = imp.result.data
    rows = []
    for b in pick.to_dict("records"):
        exp = f"drugcombdb::{b['BlockID']}"
        g = d[d["experiment_id"] == exp]
        nz = g[g["control_type"] == "none"]
        if nz.empty:
            continue
        a, c = sorted([nz["drug_a"].iloc[0], nz["drug_b"].iloc[0]])
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = run_efficacy(g, a, c, nz["cell_line"].iloc[0], bootstrap=False)
        except (InsufficientDataError, CurveFitError):
            continue
        s = r.synergy_summary
        rows.append({"BlockID": b["BlockID"], "cell_line": b["cell_line"], "drug_a": a,
                     "drug_b": c, **{f"ct_{k}": (s.get(k) or {}).get("mean")
                                     for k in ("bliss", "hsa", "loewe", "zip")},
                     "db_Bliss": b["Bliss"], "db_HSA": b["HSA"], "db_Loewe": b["Loewe"],
                     "db_ZIP": b["ZIP"]})
    t = pd.DataFrame(rows)
    out = {"n_blocks": int(len(t))}
    for ct, db in (("ct_bliss", "db_Bliss"), ("ct_hsa", "db_HSA"), ("ct_loewe", "db_Loewe"),
                   ("ct_zip", "db_ZIP")):
        ok = t[ct].notna() & t[db].notna()
        diff = (t.loc[ok, ct] - t.loc[ok, db])
        out[ct.removeprefix("ct_")] = {
            "n": int(ok.sum()), "spearman": float(spearmanr(t.loc[ok, ct], t.loc[ok, db])
                                                  .statistic),
            "mean_abs_diff": float(diff.abs().mean()), "median_abs_diff":
                float(diff.abs().median()), "mean_diff_ct_minus_db": float(diff.mean())}
    return out, t


def v7(resp: pd.DataFrame, scored: pd.DataFrame, blocks: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    per = blocks.groupby(["pair_key", "cell_key"])["source"].agg(lambda s: sorted(set(s)))
    multi = per[per.map(len) >= 2]
    report: dict = {"n_units": int(len(multi)),
                    "source_combinations": multi.map(lambda s: "+".join(s)).value_counts()
                    .to_dict()}
    if len(multi) < 20:
        report["status"] = "insufficient (< 20 units)"
        return report, pd.DataFrame()
    keep = blocks.set_index(["pair_key", "cell_key"]).loc[multi.index].reset_index()
    sub = resp[resp["BlockID"].isin(set(keep["BlockID"]))]
    imp = harmonize_drugcombdb(sub, scored)
    d = imp.result.data
    d["cell_key"] = d["cell_line"].map(cell_line_key)
    d["drug_a_key"] = d["drug_a"].map(normalize_name)
    d["drug_b_key"] = d["drug_b"].map(normalize_name)
    # make names consistent across sources: use the normalised keys as names for matching
    d["cell_line"] = d["cell_key"]
    d["drug_a"], d["drug_b"] = d["drug_a_key"], d["drug_b_key"]
    d = orient_pairs(d)
    rows, statuses = [], []
    for (pair, cell), srcs in multi.items():
        a, b = pair.split(" | ")
        # vehicle rows carry the drug names in this format, so the pair match includes them
        g = d[(d["cell_line"] == cell) & (((d["drug_a"] == a) & (d["drug_b"] == b)) |
                                         ((d["drug_a"] == b) & (d["drug_b"] == a)))]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rep = assess_reproducibility(g, a, b, n_resamples=20)
        statuses.append(rep.status.value)
        eff = {}
        for u in rep.units:
            for src in u["studies"].split("|"):
                eff.setdefault(src, u["effect"])
        s1, s2 = srcs[0], srcs[1]
        if s1 in eff and s2 in eff:
            rows.append({"pair": pair, "cell_line": cell, "source_1": s1, "source_2": s2,
                         "effect_1": eff[s1], "effect_2": eff[s2], "status": rep.status.value,
                         "n_sources": len(srcs)})
    t = pd.DataFrame(rows)
    report["engine_status_distribution"] = pd.Series(statuses).value_counts().to_dict()
    if len(t) < 20:
        report["status"] = "insufficient (< 20 units with effects)"
        return report, t
    x, y = t["effect_1"].to_numpy(), t["effect_2"].to_numpy()
    rng = np.random.default_rng(SEED)
    boots = []
    for _ in range(2000):
        i = rng.integers(0, len(x), len(x))
        if np.std(x[i]) > 0 and np.std(y[i]) > 0:
            boots.append(spearmanr(x[i], y[i]).statistic)
    da = [direction(v, THRESHOLD) for v in x]
    db = [direction(v, THRESHOLD) for v in y]
    s1 = [i for i, v in enumerate(da) if v == "synergy"]
    s2 = [i for i, v in enumerate(db) if v == "synergy"]
    k1 = sum(db[i] == "synergy" for i in s1)
    k2 = sum(da[i] == "synergy" for i in s2)
    report.update({
        "n_units_compared": int(len(t)),
        "pairs_of_sources_compared": (t["source_1"] + "+" + t["source_2"]).value_counts().to_dict(),
        "spearman": {"rho": float(spearmanr(x, y).statistic),
                     "ci95": [float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))]},
        "direction_table": pd.crosstab(pd.Series(da, name="source_1"),
                                       pd.Series(db, name="source_2")).to_dict(orient="index"),
        "percent_agreement": float(np.mean([p == q for p, q in zip(da, db, strict=True)])),
        "cohen_kappa": kappa(da, db),
        "replication_source1_synergy_in_source2": {"k": k1, "n": len(s1), "ci95": wilson(k1, len(s1))},
        "replication_source2_synergy_in_source1": {"k": k2, "n": len(s2), "ci95": wilson(k2, len(s2))},
    })
    return report, t


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--response", required=True)
    ap.add_argument("--scored", required=True)
    ap.add_argument("--out", default="validation/results")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    resp = read_response(a.response)
    scored = read_scored(a.scored)
    blocks = block_table(resp, scored)
    checks = source_vehicle_checks(resp)
    r6, t6 = v6(resp, scored, blocks)
    t6.to_csv(out / "drugcombdb_v6_blocks.csv", index=False)
    r7, t7 = v7(resp, scored, blocks)
    t7.to_csv(out / "drugcombdb_v7_units.csv", index=False)
    report = {"protocol": "docs/validation_protocol.md#addendum-b", "software_version": __version__,
              "python": platform.python_version(), "run_at": datetime.now(UTC).isoformat(),
              "inputs": {Path(p).name: sha256_file(p) for p in (a.response, a.scored)},
              "source_checks": checks.to_dict("records"), "V6": r6, "V7": r7}
    (out / "drugcombdb_validation.json").write_text(json.dumps(report, indent=2, default=str))
    print(json.dumps({"source_checks": report["source_checks"], "V6": r6, "V7": r7}, indent=2,
                     default=str))


if __name__ == "__main__":
    main()
