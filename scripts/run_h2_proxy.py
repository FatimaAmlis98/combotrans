"""H2-proxy (pre-specified in docs/validation_protocol.md Addendum G).

H2 itself needs matched normal-model dose matrices and is NOT run: no public source screens
drug pairs on non-malignant cells. This script runs the weaker substitute defined in
Addendum G: single-drug potency on non-malignant human cell lines (ChEMBL snapshot in
``data/reference/normal_cell_toxicity_proxy.csv``) against pooled NCI-ALMANAC monotherapy
IC50s, i.e. a *monotherapy* window. It is a PROXY: it says nothing about combination
selectivity and nothing about clinical safety.

    python scripts/run_h2_proxy.py --dataset nci_almanac --out validation/results/h2_proxy
"""

from __future__ import annotations

import argparse
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from combotrans import __version__
from combotrans.config import analysis_defaults, data_dir, evidence_rules
from combotrans.core.exceptions import CurveFitError
from combotrans.efficacy.dose_response import fit_hill
from combotrans.workflow import Workspace

SEED = 20261215
N_BOOT = 2000
PROXY_FILE = "normal_cell_toxicity_proxy.csv"
MIN_R2 = 0.8
PROXY_LABEL = ("PROXY: single-drug potency on non-malignant cell lines from heterogeneous "
               "published assays; not a combination selectivity measurement")


def load_proxy(path: Path) -> pd.DataFrame:
    """Per-drug proxy toxicity concentration (geometric mean of kept ChEMBL activities)."""
    raw = pd.read_csv(path, comment="#")
    raw["conc_um"] = raw["standard_value_nm"].astype(float) / 1000.0
    rows = []
    for drug, g in raw.groupby("drug"):
        v = g["conc_um"].to_numpy(dtype=float)
        rows.append({
            "drug": drug,
            "proxy_ic50_um": float(np.exp(np.mean(np.log(v)))),
            "n_activities": int(len(v)),
            "min_um": float(v.min()), "max_um": float(v.max()),
            "n_cell_lines": int(g["cell_line"].nunique()),
            "cell_lines": "|".join(sorted(g["cell_line"].unique())),
            "n_documents": int(g["document_chembl_id"].nunique()),
            "standard_types": "|".join(sorted(g["standard_type"].unique())),
        })
    return pd.DataFrame(rows)


def interpolated_ic50(conc: np.ndarray, response: np.ndarray) -> tuple[float | None, str]:
    """Addendum H: first 50 % crossing of the median curve, log-linear between dose levels.

    Returns ``(value, qualifier)`` with qualifier '=' for a crossing inside the tested range,
    '>' when the median never reaches 50 %, '<' when it already exceeds 50 % at the lowest
    tested concentration, and '' when there are too few dose levels.
    """
    frame = pd.DataFrame({"conc": conc, "response": response})
    frame = frame[frame["conc"] > 0]
    medians = frame.groupby("conc")["response"].median().sort_index()
    if len(medians) < 3:
        return None, ""
    x, y = np.log10(medians.index.to_numpy(dtype=float)), medians.to_numpy(dtype=float)
    if y[0] >= 0.5:
        return float(10.0 ** x[0]), "<"
    above = np.flatnonzero(y >= 0.5)
    if above.size == 0:
        return float(10.0 ** x[-1]), ">"
    i = int(above[0])
    x0, x1, y0, y1 = x[i - 1], x[i], y[i - 1], y[i]
    crossing = x1 if y1 == y0 else x0 + (0.5 - y0) * (x1 - x0) / (y1 - y0)
    return float(10.0 ** crossing), "="


def _monotone(conc: np.ndarray, response: np.ndarray) -> bool:
    frame = pd.DataFrame({"conc": conc, "response": response})
    medians = frame[frame["conc"] > 0].groupby("conc")["response"].median().sort_index()
    return bool((np.diff(medians.to_numpy(dtype=float)) >= 0).all())


def cancer_ic50s(ws: Workspace, potency: str = "hill4") -> pd.DataFrame:
    """Pooled monotherapy IC50 per drug x cancer cell line from the screen's own wells.

    ``potency='hill4'`` is the Addendum G definition (4PL fit, R² >= 0.8);
    ``potency='interpolated'`` is the Addendum H definition (model-free 50 % crossing).
    """
    df = ws.data
    df = df[(df["model_type"] == "cancer") & (df["control_type"] == "none")]
    mono_a = df[(df["conc_a_um"] > 0) & (df["conc_b_um"] == 0)][
        ["drug_a", "cell_line", "conc_a_um", "inhibition"]].rename(
        columns={"drug_a": "drug", "conc_a_um": "conc_um"})
    mono_b = df[(df["conc_b_um"] > 0) & (df["conc_a_um"] == 0)][
        ["drug_b", "cell_line", "conc_b_um", "inhibition"]].rename(
        columns={"drug_b": "drug", "conc_b_um": "conc_um"})
    mono = pd.concat([mono_a, mono_b], ignore_index=True).dropna(subset=["inhibition"])
    rows = []
    for (drug, cell), g in mono.groupby(["drug", "cell_line"]):
        rec = {"drug": drug, "cell_line": cell, "n_wells": int(len(g)),
               "n_concentrations": int(g["conc_um"].nunique()),
               "ic50_um": None, "r2": None, "status": "", "qualifier": ""}
        if potency == "interpolated":
            value, qualifier = interpolated_ic50(g["conc_um"].to_numpy(),
                                                 g["inhibition"].to_numpy())
            rec["qualifier"] = qualifier
            rec["monotone_median"] = _monotone(g["conc_um"].to_numpy(),
                                               g["inhibition"].to_numpy())
            if qualifier == "=":
                rec["status"], rec["ic50_um"] = "ok", value
            elif qualifier == "":
                rec["status"] = "too_few_dose_levels"
            else:
                rec["status"] = f"censored_{qualifier}"
            rows.append(rec)
            continue
        try:
            fit = fit_hill(g["conc_um"].to_numpy(), g["inhibition"].to_numpy())
        except CurveFitError as exc:
            rec["status"] = f"fit_failed: {exc}"
            rows.append(rec)
            continue
        value, qualifier = fit.absolute_ic(0.5)
        rec["r2"], rec["qualifier"] = float(fit.r2), qualifier
        if not fit.is_acceptable(MIN_R2):
            rec["status"] = "poor_fit"
        elif qualifier != "=" or value is None:
            rec["status"] = f"censored_{qualifier}"
        else:
            rec["status"], rec["ic50_um"] = "ok", float(value)
        rows.append(rec)
    return pd.DataFrame(rows)


def _rho(df: pd.DataFrame, column: str) -> float | None:
    if len(df) < 3 or df[column].nunique() < 2 or df["bliss_mean"].nunique() < 2:
        return None
    r = spearmanr(df["bliss_mean"], df[column]).statistic
    return None if pd.isna(r) else float(r)


def _bootstrap(df: pd.DataFrame, column: str) -> tuple[list[float] | None, int]:
    pairs = df[["drug_a", "drug_b"]].drop_duplicates().to_numpy()
    groups = {tuple(p): g for p, g in df.groupby(["drug_a", "drug_b"])}
    rng = np.random.default_rng(SEED)
    boots = []
    for _ in range(N_BOOT):
        pick = pairs[rng.integers(0, len(pairs), len(pairs))]
        r = _rho(pd.concat([groups[tuple(p)] for p in pick], ignore_index=True), column)
        if r is not None:
            boots.append(r)
    if not boots:
        return None, 0
    return [float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))], len(boots)


def endpoint(df: pd.DataFrame, column: str) -> dict:
    rho = _rho(df, column)
    ci, n_boot = _bootstrap(df, column) if rho is not None else (None, 0)
    excludes_zero = ci is not None and (ci[0] > 0 or ci[1] < 0)
    return {"window_measure": column, "spearman_rho": rho,
            "cluster_bootstrap95": ci, "n_bootstrap_estimable": n_boot,
            "ci_excludes_zero": excludes_zero,
            "direction": None if not excludes_zero else ("positive" if ci[0] > 0 else "negative")}


def windows(cancer: pd.DataFrame, proxy: pd.DataFrame) -> pd.DataFrame:
    usable = cancer[cancer["status"] == "ok"].merge(proxy[["drug", "proxy_ic50_um"]], on="drug")
    usable["window"] = usable["proxy_ic50_um"] / usable["ic50_um"]
    usable["log10_window"] = np.log10(usable["window"])
    return usable


def build_matrices(ws: Workspace, usable: pd.DataFrame, bliss: dict) -> pd.DataFrame:
    """Matrices whose two drugs both have a window in that cell line, with mean Bliss."""
    combos = ws.combinations()[["combination_id", "drug_a", "drug_b", "cell_line"]]
    w = usable.set_index(["drug", "cell_line"])["log10_window"]
    rows = []
    for r in combos.itertuples(index=False):
        ka, kb = (r.drug_a, r.cell_line), (r.drug_b, r.cell_line)
        if ka not in w.index or kb not in w.index:
            continue
        rows.append({"combination_id": r.combination_id, "drug_a": r.drug_a,
                     "drug_b": r.drug_b, "cell_line": r.cell_line,
                     "log10_window_a": float(w.loc[ka]), "log10_window_b": float(w.loc[kb]),
                     "min_log10_window": float(min(w.loc[ka], w.loc[kb])),
                     "mean_log10_window": float((w.loc[ka] + w.loc[kb]) / 2)})
    matrices = pd.DataFrame(rows)
    if matrices.empty:
        return matrices
    from combotrans.efficacy.engine import run_efficacy
    for r in matrices.itertuples(index=False):
        key = (r.drug_a, r.drug_b, r.cell_line)
        if key not in bliss:
            eff = run_efficacy(ws.data, r.drug_a, r.drug_b, r.cell_line, bootstrap=False,
                               methods=("bliss",))
            bliss[key] = (eff.synergy_summary.get("bliss") or {}).get("mean")
    matrices["bliss_mean"] = [bliss[(r.drug_a, r.drug_b, r.cell_line)]
                              for r in matrices.itertuples(index=False)]
    return matrices[matrices["bliss_mean"].notna()]


def _estimable(matrices: pd.DataFrame) -> bool:
    if len(matrices) < 10:
        return False
    return len(matrices[["drug_a", "drug_b"]].drop_duplicates()) >= 2


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="nci_almanac")
    ap.add_argument("--out", default="validation/results/h2_proxy")
    ap.add_argument("--potency", choices=("hill4", "interpolated"), default="hill4",
                    help="hill4: Addendum G (4PL, R2 >= 0.8). "
                         "interpolated: Addendum H (model-free 50 %% crossing).")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    ws = Workspace.load([a.dataset])
    proxy = load_proxy(data_dir() / "reference" / PROXY_FILE)
    proxy.to_csv(out / "proxy_by_drug.csv", index=False)

    cancer = cancer_ic50s(ws, a.potency)
    cancer.to_csv(out / "cancer_monotherapy_ic50.csv", index=False)
    usable = windows(cancer, proxy)
    usable.to_csv(out / "proxy_windows.csv", index=False)

    bliss: dict = {}
    matrices = build_matrices(ws, usable, bliss)
    matrices.to_csv(out / "h2_proxy_matrices.csv", index=False)

    sensitivity = None
    if a.potency == "interpolated":
        other = cancer_ic50s(ws, "hill4")
        other_matrices = build_matrices(ws, windows(other, proxy), bliss)
        other_matrices.to_csv(out / "h2_proxy_matrices_hill4.csv", index=False)
        sensitivity = {
            "potency": "hill4 (Addendum G definition)",
            "n_matrices": int(len(other_matrices)),
            "endpoints_estimable": bool(_estimable(other_matrices)),
            "primary_min_window": endpoint(other_matrices, "min_log10_window")
            if _estimable(other_matrices) else None,
        }

    estimable = _estimable(matrices)
    report = {
        "hypothesis": "H2-proxy (H2 itself not run: no normal-model combination matrices)",
        "proxy_warning": PROXY_LABEL,
        "pre_specification": ("docs/validation_protocol.md Addendum G"
                              if a.potency == "hill4"
                              else "docs/validation_protocol.md Addenda G and H"),
        "cancer_potency_definition": (
            "4PL fit, R2 >= 0.8 (Addendum G)" if a.potency == "hill4"
            else "model-free 50 % crossing, log-linear interpolation (Addendum H)"),
        "dataset": a.dataset, "software_version": __version__,
        "rule_set_version": evidence_rules()["rule_set_version"],
        "synergy_threshold_pp": analysis_defaults()["efficacy"]["synergy_threshold"],
        "run_timestamp": datetime.now(UTC).isoformat(),
        "proxy_source": {"file": f"data/reference/{PROXY_FILE}",
                         "n_activities": int(proxy["n_activities"].sum()),
                         "drugs_with_proxy": sorted(proxy["drug"]),
                         "drugs_without_proxy": sorted(
                             set(ws.data["drug_a"].unique()) - set(proxy["drug"]) - {""})},
        "coverage": {
            "n_drug_cell_fits": int(len(cancer)),
            "fit_status_counts": cancer["status"].str.split(":").str[0].value_counts().to_dict(),
            "n_drug_cell_usable": int(len(usable)),
            "n_matrices_both_drugs": int(len(matrices)),
            "n_pairs": int(len(matrices[["drug_a", "drug_b"]].drop_duplicates()))
            if len(matrices) else 0,
            "non_monotone_median_curves": int((~cancer["monotone_median"]).sum())
            if "monotone_median" in cancer else None,
        },
        "sensitivity_other_potency_definition": sensitivity,
        "per_drug_proxy": proxy.to_dict("records"),
        "endpoints_estimable": bool(estimable),
        "primary_min_window": endpoint(matrices, "min_log10_window") if estimable else None,
        "secondary_mean_window": endpoint(matrices, "mean_log10_window") if estimable else None,
    }
    (out / "h2_proxy_report.json").write_text(json.dumps(report, indent=2, default=str))
    print(json.dumps({k: report[k] for k in
                      ("coverage", "endpoints_estimable", "primary_min_window",
                       "secondary_mean_window")}, indent=2, default=str))
    print(proxy.to_string(index=False))


if __name__ == "__main__":
    main()
