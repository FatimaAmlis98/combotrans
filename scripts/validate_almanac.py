"""Independent validation on NCI-ALMANAC (see docs/validation_protocol.md).

Usage:
    python scripts/validate_almanac.py --file data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv \
        --out validation/results

Outputs (JSON + CSV) are written to --out together with the input checksum and software
version. Endpoint definitions and acceptance criteria are fixed in the protocol.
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
from combotrans.core.provenance import sha256_file
from combotrans.efficacy.bliss import bliss_expected, bliss_matrix
from combotrans.efficacy.matrix import build_dose_matrix, list_blocks
from combotrans.ingestion.nci_almanac import harmonize_almanac, read_almanac
from combotrans.quality.dose_matrix_qc import assess_matrix
from combotrans.reproducibility.experiment_independence import independent_units
from combotrans.reproducibility.study_matching import experiments_for_pair

SEED = 20261103
PANEL = "Breast Cancer"


def metrics(ours: np.ndarray, ref: np.ndarray) -> dict:
    d = np.abs(ours - ref)
    return {"n": int(len(d)), "mean_abs_diff": float(d.mean()),
            "p99_abs_diff": float(np.quantile(d, 0.99)), "max_abs_diff": float(d.max()),
            "fraction_within_0.01": float((d <= 0.01).mean()),
            "pearson_r": float(np.corrcoef(ours, ref)[0, 1]),
            "acceptance_met": bool((d <= 0.01).mean() >= 0.99 and
                                   np.corrcoef(ours, ref)[0, 1] > 0.9999)}


def v1_well_level(d: pd.DataFrame, side: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    keys = ["study_id", "bio_replicate", "plate"]
    mono = d[d["drug_b"] == ""]
    m = mono.groupby(keys + ["drug_a", "conc_a_um"])["inhibition"].mean()
    combo = d[d["drug_b"] != ""].merge(side, on="measurement_id")
    ea = combo.join(m.rename("E_a"), on=keys + ["drug_a", "conc_a_um"])["E_a"]
    m_b = m.copy()
    m_b.index = m_b.index.set_names(keys + ["drug_b", "conc_b_um"])
    eb = combo.join(m_b.rename("E_b"), on=keys + ["drug_b", "conc_b_um"])["E_b"]
    combo = combo.assign(E_a=ea.to_numpy(), E_b=eb.to_numpy())
    n_all = len(combo)
    combo = combo.dropna(subset=["E_a", "E_b", "nci_expected_growth"])
    n_matched = len(combo)
    # both single-agent PG > 0  <=>  inhibition < 1
    combo = combo[(combo["E_a"] < 1) & (combo["E_b"] < 1)]
    e = bliss_expected(np.clip(combo["E_a"], 0, 1), np.clip(combo["E_b"], 0, 1))
    combo = combo.assign(combotrans_expected_growth=100 * (1 - e))
    res = metrics(combo["combotrans_expected_growth"].to_numpy(),
                  combo["nci_expected_growth"].to_numpy())
    res.update(n_combination_wells=n_all, n_with_matched_monotherapy=n_matched)
    return res, combo


def v2_plate_level(d: pd.DataFrame, side: pd.DataFrame, n_plates: int = 200) -> dict:
    rng = np.random.default_rng(SEED)
    combo = d[d["drug_b"] != ""]
    plate_keys = combo[["study_id", "bio_replicate", "plate", "cell_line", "drug_a",
                        "drug_b"]].drop_duplicates()
    pick = plate_keys.iloc[rng.choice(len(plate_keys), size=min(n_plates, len(plate_keys)),
                                      replace=False)]
    sidex = side.set_index("measurement_id")["nci_expected_growth"]
    ours, ref, failed = [], [], 0
    for p in pick.to_dict("records"):
        sub = d[(d["study_id"] == p["study_id"]) & (d["bio_replicate"] == p["bio_replicate"]) &
                (d["plate"] == p["plate"])]
        try:
            m = build_dose_matrix(sub, p["drug_a"], p["drug_b"], p["cell_line"])
        except Exception:  # noqa: BLE001 - counted
            failed += 1
            continue
        _, info = bliss_matrix(m)
        exp = info["expected"]
        cells = sub[(sub["drug_a"] == p["drug_a"]) & (sub["drug_b"] == p["drug_b"])]
        ia = {v: i for i, v in enumerate(m.conc_a)}
        ib = {v: j for j, v in enumerate(m.conc_b)}
        for r in cells.to_dict("records"):
            i = ia.get(float(f"{r['conc_a_um']:.10g}"))
            j = ib.get(float(f"{r['conc_b_um']:.10g}"))
            if i is None or j is None:
                continue
            if not (m.mean[i, 0] < 1 and m.mean[0, j] < 1):
                continue
            nci = sidex.get(r["measurement_id"])
            if nci is None or not np.isfinite(nci) or not np.isfinite(exp[i, j]):
                continue
            ours.append(100 * (1 - exp[i, j]))
            ref.append(nci)
    res = metrics(np.array(ours), np.array(ref)) if ours else {"n": 0}
    res.update(n_plates_sampled=int(len(pick)), n_plates_failed=failed)
    return res


def v3_coverage(d: pd.DataFrame) -> dict:
    rng = np.random.default_rng(SEED)
    blocks = list_blocks(d)
    out: dict = {"n_records": int(len(d)), "n_cell_lines": int(d["cell_line"].nunique()),
                 "n_drugs": int(pd.unique(pd.concat([d["drug_a"], d["drug_b"]])).size - 1),
                 "n_pairs": int(blocks[["drug_a", "drug_b"]].drop_duplicates().shape[0]),
                 "n_blocks_pair_cell_line": int(len(blocks))}
    sample = blocks.iloc[rng.choice(len(blocks), size=min(300, len(blocks)), replace=False)]
    designs, lz, mono_pts, conc = [], [], [], []
    for b in sample.to_dict("records"):
        m = build_dose_matrix(d, b["drug_a"], b["drug_b"], b["cell_line"])
        q = assess_matrix(m)
        designs.append(q.design.value)
        lz.append(q.status("zip").value)
        mono_pts.append(min(q.mono_a_points, q.mono_b_points))
        conc.append(f"{q.n_conc_a}x{q.n_conc_b}")
    out["qc_sample_size"] = len(sample)
    out["design_distribution"] = pd.Series(designs).value_counts().to_dict()
    out["zip_loewe_suitability"] = pd.Series(lz).value_counts().to_dict()
    out["combination_grid_distribution"] = pd.Series(conc).value_counts().head(5).to_dict()
    out["median_min_monotherapy_points"] = float(np.median(mono_pts))
    out["normal_models_available"] = int((d["model_type"] == "normal").sum() > 0)
    out["drugs_with_curated_pk"] = 0
    pairs = blocks[["drug_a", "drug_b"]].drop_duplicates()
    psample = pairs.iloc[rng.choice(len(pairs), size=min(200, len(pairs)), replace=False)]
    units_per = []
    for p in psample.to_dict("records"):
        ex = experiments_for_pair(d, p["drug_a"], p["drug_b"])
        ex, _ = independent_units(ex)
        for _, g in ex.groupby("cell_line"):
            units_per.append(g["unit_id"].nunique())
    s = pd.Series(units_per)
    out["independent_units_per_pair_cell_line"] = {
        "n": int(len(s)), "median": float(s.median()),
        "fraction_with_ge2_units": float((s >= 2).mean())}
    out["note_units"] = ("All ALMANAC records share one publication; the independence rules "
                         "therefore link them (same_publication) — within ALMANAC replicate "
                         "runs are not independent studies.")
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--out", default="validation/results")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    raw = read_almanac(a.file, panels=[PANEL])
    d, side, rejected = harmonize_almanac(raw)
    v1, wells = v1_well_level(d, side)
    v2 = v2_plate_level(d, side)
    v3 = v3_coverage(d)
    v4 = {
        "H1_exposure": "Not testable with ALMANAC alone: no curated human PK records are "
                       "shipped; every combination is INSUFFICIENT_PK_EVIDENCE.",
        "H2_selectivity": "Not testable: NCI-60 contains no non-malignant models.",
        "H3_reproducibility": "Within-ALMANAC repeats share one publication and are not "
                              "independent studies; H3 requires a second independent "
                              "dataset (e.g. DrugComb non-ALMANAC studies).",
        "H4_prioritisation": "Not testable until exposure and selectivity evidence exist.",
    }
    report = {"protocol": "docs/validation_protocol.md", "software_version": __version__,
              "python": platform.python_version(),
              "run_at": datetime.now(UTC).isoformat(), "input_file": Path(a.file).name,
              "input_sha256": sha256_file(a.file), "panel": PANEL,
              "n_raw_rows": int(len(raw)), "n_rejected_rows": int(len(rejected)),
              "V1_well_level": v1, "V2_plate_level": v2, "V3_coverage": v3,
              "V4_hypotheses": v4}
    (out / "almanac_validation.json").write_text(json.dumps(report, indent=2, default=str))
    wells.sample(n=min(2000, len(wells)), random_state=SEED)[
        ["measurement_id", "cell_line", "drug_a", "drug_b", "conc_a_um", "conc_b_um", "E_a",
         "E_b", "combotrans_expected_growth", "nci_expected_growth"]].to_csv(
        out / "almanac_v1_sample_wells.csv", index=False)
    print(json.dumps({k: report[k] for k in ("V1_well_level", "V2_plate_level")}, indent=2))


if __name__ == "__main__":
    main()
