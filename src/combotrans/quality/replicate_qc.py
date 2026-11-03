"""Replicate consistency and outlier detection.

* Technical replicates (same biological replicate, same dose cell) are first averaged; they
  are never treated as independent experiments.
* Within each dose cell, variability of biological replicates is summarised by SD and the
  coefficient of variation of **viability** (1 - inhibition). CV of inhibition is unstable
  near 0 inhibition, which is why viability is used.
* Replicate agreement: Pearson correlation of biological replicates across dose cells
  within an experiment (pairwise, averaged).
* Outliers: modified z-score (Iglewicz & Hoaglin 1993) within each dose-cell replicate
  group of >= 3 raw measurements: M = 0.6745 (x - median) / MAD; |M| > 3.5 flagged.
  Outliers are flagged, never removed automatically.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

from combotrans.config import quality_rules
from combotrans.core.enums import Severity
from combotrans.quality.models import QCWarning

CELL_KEYS = ["experiment_id", "conc_a_um", "conc_b_um"]


def _bio_unit(df: pd.DataFrame) -> pd.Series:
    b = df["bio_replicate"].astype(str).str.strip()
    return b.where(b != "", "1")


def modified_z(values: np.ndarray) -> np.ndarray:
    v = np.asarray(values, dtype=float)
    med = np.nanmedian(v)
    mad = np.nanmedian(np.abs(v - med))
    if mad == 0 or not np.isfinite(mad):
        return np.zeros_like(v)
    return 0.6745 * (v - med) / mad


def flag_outliers(df: pd.DataFrame, threshold: float | None = None) -> pd.Series:
    thr = threshold or quality_rules()["outliers"]["robust_z_threshold"]
    flags = pd.Series(False, index=df.index)
    treated = df[df["control_type"] == "none"]
    for _, g in treated.groupby(CELL_KEYS):
        if len(g) >= 3:
            z = modified_z(g["inhibition"].to_numpy())
            flags.loc[g.index] = np.abs(z) > thr
    return flags


def replicate_statistics(df: pd.DataFrame) -> pd.DataFrame:
    """Per dose-cell statistics over biological replicates (after technical averaging)."""
    d = df[df["control_type"] == "none"].copy()
    if d.empty:
        return pd.DataFrame()
    d["bio_unit"] = _bio_unit(d)
    tech_n = d.groupby(CELL_KEYS + ["bio_unit"])["inhibition"].size().rename("n_technical")
    bio = d.groupby(CELL_KEYS + ["bio_unit"])["inhibition"].mean().reset_index()
    bio["viability"] = 1 - bio["inhibition"]
    g = bio.groupby(CELL_KEYS)
    out = g.agg(n_bio=("inhibition", "size"), mean_inhibition=("inhibition", "mean"),
                sd_inhibition=("inhibition", "std"), mean_viability=("viability", "mean"),
                sd_viability=("viability", "std")).reset_index()
    out["cv_viability"] = out["sd_viability"] / out["mean_viability"].abs().where(
        out["mean_viability"].abs() > 0.05)
    max_tech = tech_n.groupby(CELL_KEYS).max().rename("max_technical_per_bio").reset_index()
    return out.merge(max_tech, on=CELL_KEYS, how="left")


def replicate_correlations(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    d = df[df["control_type"] == "none"].copy()
    d["bio_unit"] = _bio_unit(d)
    for exp, g in d.groupby("experiment_id"):
        piv = g.pivot_table(index=["conc_a_um", "conc_b_um"], columns="bio_unit",
                            values="inhibition", aggfunc="mean")
        if piv.shape[1] < 2:
            continue
        rs = []
        for a, b in combinations(piv.columns, 2):
            x, y = piv[a], piv[b]
            ok = x.notna() & y.notna()
            if ok.sum() >= 3 and x[ok].std() > 0 and y[ok].std() > 0:
                rs.append(float(np.corrcoef(x[ok], y[ok])[0, 1]))
        rows.append(dict(experiment_id=exp, n_bio=piv.shape[1],
                         mean_pairwise_r=float(np.mean(rs)) if rs else np.nan,
                         min_pairwise_r=float(np.min(rs)) if rs else np.nan))
    return pd.DataFrame(rows, columns=["experiment_id", "n_bio", "mean_pairwise_r",
                                       "min_pairwise_r"])


def replicate_warnings(df: pd.DataFrame, scope: str) -> tuple[list[QCWarning], dict]:
    rules = quality_rules()["replicates"]
    warns: list[QCWarning] = []
    stats = replicate_statistics(df)
    corr = replicate_correlations(df)
    summary: dict = {"n_cells": int(len(stats))}
    if stats.empty:
        return warns, summary
    multi = stats[stats["n_bio"] >= 2]
    summary.update(
        n_cells_with_bio_replicates=int(len(multi)),
        median_cv_viability=float(multi["cv_viability"].median()) if len(multi) else None,
        n_cells_cv_above_warn=int((multi["cv_viability"] > rules["cv_warn"]).sum()),
        n_cells_cv_above_critical=int((multi["cv_viability"] > rules["cv_critical"]).sum()),
        technical_only_cells=int(((stats["n_bio"] == 1) &
                                  (stats["max_technical_per_bio"] > 1)).sum()),
        replicate_correlations=corr.to_dict("records"),
    )
    hi = multi[multi["cv_viability"] > rules["cv_warn"]]
    if len(hi):
        sev = Severity.CRITICAL if (multi["cv_viability"] > rules["cv_critical"]).mean() > 0.25 \
            else Severity.WARNING
        warns.append(QCWarning(
            code="HIGH_REPLICATE_VARIABILITY", severity=sev, scope=scope,
            detected=f"{len(hi)} of {len(multi)} dose cells have biological-replicate CV of "
                     f"viability > {rules['cv_warn']:.0%}.",
            why_it_matters="High replicate variability widens uncertainty of synergy scores and "
                           "can create apparent synergy/antagonism by chance.",
            affected_analyses=["bliss", "hsa", "loewe", "zip", "bootstrap_uncertainty"],
            correction="Inspect plate maps and cell seeding; repeat noisy dose cells.",
            n_affected=int(len(hi)),
            details={"experiments": sorted(hi["experiment_id"].astype(str).unique())[:20]}))
    if summary["technical_only_cells"]:
        warns.append(QCWarning(
            code="TECHNICAL_REPLICATES_ONLY", severity=Severity.INFO, scope=scope,
            detected=f"{summary['technical_only_cells']} dose cells have technical but no "
                     "biological replicates.",
            why_it_matters="Technical replicates capture pipetting/readout noise only; they do "
                           "not represent independent biological experiments.",
            affected_analyses=["bootstrap_uncertainty", "reproducibility"],
            correction="Label biological replicates explicitly or add independent repeats.",
            n_affected=summary["technical_only_cells"]))
    low = corr[corr["mean_pairwise_r"] < rules["min_replicate_correlation"]]
    if len(low):
        warns.append(QCWarning(
            code="LOW_REPLICATE_CORRELATION", severity=Severity.WARNING, scope=scope,
            detected=f"{len(low)} experiment(s) with mean biological-replicate correlation < "
                     f"{rules['min_replicate_correlation']}.",
            why_it_matters="Replicates that do not reproduce the dose-response pattern indicate "
                           "assay or handling problems.",
            affected_analyses=["bliss", "hsa", "loewe", "zip", "reproducibility"],
            correction="Review the affected experiments before interpreting synergy.",
            n_affected=int(len(low)),
            details={"experiments": low["experiment_id"].astype(str).tolist()[:20]}))
    return warns, summary
