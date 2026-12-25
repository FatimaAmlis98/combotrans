"""V5: cross-screen reproducibility of Bliss synergy (NCI-ALMANAC vs Sanger anchored screen).

Implements Addendum A of docs/validation_protocol.md exactly.

    python scripts/validate_cross_screen.py \
        --almanac data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv \
        --names data/raw/nci_almanac/ComboCompoundNames_small.txt \
        --sanger data/raw/sanger_anchor/breast_anchor_combo.csv.gz --out validation/results
"""

from __future__ import annotations

import argparse
import json
import platform
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

from combotrans import __version__
from combotrans.core.exceptions import InsufficientDataError
from combotrans.core.provenance import sha256_content_rows, sha256_file
from combotrans.efficacy.bliss import bliss_matrix
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.ingestion.nci_almanac import harmonize_almanac, read_almanac
from combotrans.ingestion.sanger_anchor import name_key, pair_cell_effects, read_anchor_summary
from combotrans.reproducibility.heterogeneity import direction

SEED = 20261103
THRESHOLD = 10.0
# explicit cell-line map (Sanger name key -> ALMANAC CELLNAME)
CELL_MAP = {"mcf7": "MCF7", "t47d": "T-47D", "mdamb231": "MDA-MB-231/ATCC", "bt549": "BT-549",
            "hs578t": "HS 578T", "mdamb468": "MDA-MB-468"}


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float | None, float | None]:
    if n == 0:
        return None, None
    p = k / n
    den = 1 + z ** 2 / n
    centre = (p + z ** 2 / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return float(centre - half), float(centre + half)


def cohen_kappa(a: list[str], b: list[str]) -> float | None:
    cats = sorted(set(a) | set(b))
    n = len(a)
    if n == 0:
        return None
    po = sum(x == y for x, y in zip(a, b, strict=True)) / n
    pe = sum((a.count(c) / n) * (b.count(c) / n) for c in cats)
    return None if pe == 1 else float((po - pe) / (1 - pe))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--almanac", required=True)
    ap.add_argument("--names", required=True)
    ap.add_argument("--sanger", required=True)
    ap.add_argument("--out", default="validation/results")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    names = pd.read_csv(a.names, sep="\t", header=None, names=["nsc", "name"], dtype=str)
    nsc_by_key: dict[str, set[str]] = {}
    for nsc, nm in zip(names["nsc"], names["name"], strict=True):
        nsc_by_key.setdefault(name_key(nm), set()).add(f"NSC{nsc}")

    sanger = read_anchor_summary(a.sanger)
    sanger = sanger[sanger["anchor"].map(name_key).isin(nsc_by_key) &
                    sanger["library"].map(name_key).isin(nsc_by_key) &
                    sanger["cell_line"].map(name_key).isin(CELL_MAP)]
    s_eff = pair_cell_effects(sanger)

    ambiguous = {k: v for k, v in nsc_by_key.items() if len(v) > 1 and k in
                 {name_key(x) for x in pd.concat([s_eff["drug_1"], s_eff["drug_2"]])}}
    nscs = set().union(*(nsc_by_key[name_key(d)] for d in
                         pd.concat([s_eff["drug_1"], s_eff["drug_2"]]).unique()))
    raw = read_almanac(a.almanac, panels=["Breast Cancer"],
                       nsc=[x.removeprefix("NSC") for x in nscs])
    alm, _, _ = harmonize_almanac(raw)

    rows = []
    for r in s_eff.to_dict("records"):
        cl = CELL_MAP[name_key(r["cell_line"])]
        best = None
        for n1 in nsc_by_key[name_key(r["drug_1"])]:
            for n2 in nsc_by_key[name_key(r["drug_2"])]:
                da, db = sorted([n1, n2])
                try:
                    m = build_dose_matrix(alm, da, db, cl)
                except InsufficientDataError:
                    continue
                syn, _ = bliss_matrix(m)
                sub = syn[1:, 1:]
                if not np.isfinite(sub).any():
                    continue
                best = dict(almanac_drug_a=da, almanac_drug_b=db,
                            almanac_bliss_top_pp=float(syn[-1, -1]),
                            almanac_bliss_mean_pp=float(np.nanmean(sub)),
                            almanac_grid=f"{len(m.conc_a) - 1}x{len(m.conc_b) - 1}",
                            almanac_max_conc_a_um=float(m.conc_a[-1]),
                            almanac_max_conc_b_um=float(m.conc_b[-1]))
        if best is None:
            continue
        rows.append({"drug_1": r["drug_1"], "drug_2": r["drug_2"], "cell_line_sanger":
                     r["cell_line"], "cell_line_almanac": cl, **best,
                     "sanger_bliss_excess_pp": r["sanger_bliss_excess_pp"],
                     "sanger_n_curves": r["n_curves"],
                     "sanger_synergy_flag_any": int(r["sanger_synergy_flag_any"])})
    units = pd.DataFrame(rows)
    units.to_csv(out / "cross_screen_units.csv", index=False)

    x = units["almanac_bliss_top_pp"].to_numpy()
    y = units["sanger_bliss_excess_pp"].to_numpy()
    rng = np.random.default_rng(SEED)
    rho = float(spearmanr(x, y).statistic)
    boots = []
    for _ in range(2000):
        i = rng.integers(0, len(x), len(x))
        if np.std(x[i]) > 0 and np.std(y[i]) > 0:
            boots.append(spearmanr(x[i], y[i]).statistic)
    rho_mean = float(spearmanr(units["almanac_bliss_mean_pp"], y).statistic)
    da = [direction(v, THRESHOLD) for v in x]
    ds = [direction(v, THRESHOLD) for v in y]
    table = pd.crosstab(pd.Series(da, name="almanac"), pd.Series(ds, name="sanger"))
    syn_a = [i for i, d in enumerate(da) if d == "synergy"]
    syn_s = [i for i, d in enumerate(ds) if d == "synergy"]
    rep_a = sum(ds[i] == "synergy" for i in syn_a)
    rep_s = sum(da[i] == "synergy" for i in syn_s)
    report = {
        "protocol": "docs/validation_protocol.md#addendum-a", "software_version": __version__,
        "python": platform.python_version(), "run_at": datetime.now(UTC).isoformat(),
        "inputs": {Path(p).name: sha256_file(p) for p in (a.almanac, a.names, a.sanger)},
        # the portal generates the Sanger download on request, so its bytes differ between
        # identical exports; this digest covers the CSV content (see sha256_content_rows)
        "input_content_sha256": {Path(a.sanger).name: sha256_content_rows(a.sanger)},
        "n_units": int(len(units)), "n_pairs": int(units[["drug_1", "drug_2"]].drop_duplicates()
                                                   .shape[0]),
        "ambiguous_name_keys": {k: sorted(v) for k, v in ambiguous.items()},
        "almanac_grids": units["almanac_grid"].value_counts().to_dict(),
        "spearman_top": {"rho": rho, "ci95": [float(np.quantile(boots, 0.025)),
                                             float(np.quantile(boots, 0.975))],
                         "p_value_normal_approx": float(2 * norm.sf(abs(rho) * np.sqrt(
                             len(x) - 1)))},
        "spearman_secondary_mean_bliss": rho_mean,
        "direction_table": {str(k): {str(kk): int(vv) for kk, vv in v.items()}
                            for k, v in table.to_dict(orient="index").items()},
        "percent_agreement": float(np.mean([p == q for p, q in zip(da, ds, strict=True)])),
        "cohen_kappa": cohen_kappa(da, ds),
        "replication_almanac_synergy_in_sanger": {"k": rep_a, "n": len(syn_a),
                                                  "ci95": wilson(rep_a, len(syn_a))},
        "replication_sanger_synergy_in_almanac": {"k": rep_s, "n": len(syn_s),
                                                  "ci95": wilson(rep_s, len(syn_s))},
        "summary_effects": {"almanac_top_median": float(np.median(x)),
                            "sanger_median": float(np.median(y))},
    }
    (out / "cross_screen_validation.json").write_text(json.dumps(report, indent=2))
    print(json.dumps({k: report[k] for k in report if k not in ("inputs",)}, indent=2))


if __name__ == "__main__":
    main()
