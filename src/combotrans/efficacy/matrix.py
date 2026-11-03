"""Extraction of a combination dose matrix from the canonical measurement table.

A *block* is the set of measurements for one drug pair (A, B) in one cell line under one
schedule/duration, together with the matched monotherapy measurements. Two common source
representations are handled:

* matrix style (DrugComb): monotherapies are rows of the pair with the other drug at 0;
* separate style (NCI-ALMANAC): monotherapies are separate rows with ``drug_b`` empty.

When several studies tested the same block, they are pooled with biological-replicate labels
scoped by study (``study:replicate``); records re-distributed by aggregators
(``parent_dataset`` set) are excluded when the original records are present.

Monotherapy rows are taken **only from the same studies** as the combination rows so that
expected (null) responses are never computed from a different experiment.

Technical replicates are averaged within each biological replicate; biological replicates
are kept separately for uncertainty estimation.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from combotrans.core.exceptions import InsufficientDataError


@dataclass
class DoseMatrix:
    drug_a: str
    drug_b: str
    cell_line: str
    conc_a: np.ndarray  # sorted unique concentrations incl. 0 (µM)
    conc_b: np.ndarray
    mean: np.ndarray  # shape (len(conc_a), len(conc_b)); NaN where untested
    sd: np.ndarray
    n_bio: np.ndarray  # number of biological replicates per cell
    replicates: pd.DataFrame  # columns conc_a_um, conc_b_um, bio_unit, inhibition
    measurement_ids: list[str] = field(default_factory=list)
    experiment_ids: list[str] = field(default_factory=list)
    study_ids: list[str] = field(default_factory=list)
    dataset_ids: list[str] = field(default_factory=list)
    schedule: str = "unknown"
    duration_h: float | None = None
    model_type: str = "unknown"
    assay: str = ""
    response_types: list[str] = field(default_factory=list)
    is_synthetic: bool = False
    notes: list[str] = field(default_factory=list)

    @property
    def mono_a(self) -> np.ndarray:
        """Mean inhibition of drug A alone at each conc_a (index 0 = vehicle)."""
        return self.mean[:, 0]

    @property
    def mono_b(self) -> np.ndarray:
        return self.mean[0, :]

    @property
    def combo_mask(self) -> np.ndarray:
        m = np.zeros_like(self.mean, dtype=bool)
        m[1:, 1:] = True
        return m & np.isfinite(self.mean)

    @property
    def bio_units(self) -> list[str]:
        return sorted(self.replicates["bio_unit"].unique())

    def unit_matrices(self) -> tuple[list[str], np.ndarray]:
        """Per-biological-unit mean matrices, shape (n_units, n_a, n_b) (cached)."""
        cache = getattr(self, "_unit_cache", None)
        if cache is None:
            units = self.bio_units
            mats = np.stack([
                _to_matrix(self.replicates[self.replicates["bio_unit"] == u], self.conc_a,
                           self.conc_b)[0] for u in units])
            cache = (units, mats)
            self._unit_cache = cache
        return cache

    def matrix_for_units(self, units: list[str]) -> np.ndarray:
        """Mean matrix computed from a (possibly repeated) list of biological units."""
        names, mats = self.unit_matrices()
        idx = [names.index(u) for u in units]
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                return np.nanmean(mats[idx], axis=0)

    def to_long(self) -> pd.DataFrame:
        rows = []
        for i, a in enumerate(self.conc_a):
            for j, b in enumerate(self.conc_b):
                rows.append(dict(conc_a_um=a, conc_b_um=b, inhibition=self.mean[i, j],
                                 sd=self.sd[i, j], n_bio=int(self.n_bio[i, j])))
        return pd.DataFrame(rows)


def _to_matrix(rep: pd.DataFrame, ca: np.ndarray, cb: np.ndarray):
    mean = np.full((len(ca), len(cb)), np.nan)
    sd = np.full_like(mean, np.nan)
    n = np.zeros_like(mean, dtype=int)
    ia = {v: i for i, v in enumerate(ca)}
    ib = {v: j for j, v in enumerate(cb)}
    g = rep.groupby(["conc_a_um", "conc_b_um"])["inhibition"]
    for (a, b), vals in g:
        i, j = ia[a], ib[b]
        mean[i, j] = vals.mean()
        sd[i, j] = vals.std(ddof=1) if len(vals) > 1 else np.nan
        n[i, j] = len(vals)
    return mean, sd, n


def _round_conc(s: pd.Series) -> pd.Series:
    # concentrations are compared after rounding to 10 significant digits
    return s.astype(float).map(lambda v: float(f"{v:.10g}"))


def select_block_rows(
    df: pd.DataFrame,
    drug_a: str,
    drug_b: str,
    cell_line: str,
    schedule: str | None = None,
    duration_h: float | None = None,
    study_ids: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return (combination rows, monotherapy-A rows, monotherapy-B rows), oriented as A/B."""
    d = df[(df["cell_line"] == cell_line) & (df["control_type"] == "none")]
    if "is_duplicate" in d:
        d = d[~d["is_duplicate"].astype(bool)]
    a_, b_ = drug_a, drug_b
    combo = d[(((d["drug_a"] == a_) & (d["drug_b"] == b_)) |
               ((d["drug_a"] == b_) & (d["drug_b"] == a_))) &
              (d["conc_a_um"] > 0) & (d["conc_b_um"] > 0)].copy()
    # orient
    flip = combo["drug_a"] == b_
    if flip.any():
        combo.loc[flip, ["conc_a_um", "conc_b_um"]] = combo.loc[flip, ["conc_b_um", "conc_a_um"]].to_numpy()
    if schedule is not None:
        combo = combo[combo["schedule"] == schedule]
    if duration_h is not None:
        combo = combo[np.isclose(combo["duration_h"].astype(float), duration_h)]
    if study_ids is not None:
        combo = combo[combo["study_id"].isin(study_ids)]
    elif "parent_dataset" in combo:
        # exclude re-distributed (derived) copies when original records are present
        original = combo["parent_dataset"].astype(str).str.strip().isin(["", "nan"])
        if original.any() and not original.all():
            combo = combo[original]
    if combo.empty:
        raise InsufficientDataError(
            f"No combination measurements for {drug_a} + {drug_b} in {cell_line}")
    studies = study_ids or sorted(combo["study_id"].unique())
    d = d[d["study_id"].isin(studies)]
    if duration_h is not None:
        d = d[np.isclose(d["duration_h"].astype(float), duration_h) | d["duration_h"].isna()]

    def mono(drug: str, other: str) -> pd.DataFrame:
        # matrix style: pair row with other drug at 0; separate style: drug alone
        m1 = d[(d["drug_a"] == drug) & (d["drug_b"].isin([other, ""])) & (d["conc_a_um"] > 0)
               & (d["conc_b_um"] == 0)]
        m2 = d[(d["drug_b"] == drug) & (d["drug_a"] == other) & (d["conc_b_um"] > 0)
               & (d["conc_a_um"] == 0)].copy()
        m2["conc_a_um"] = m2["conc_b_um"]
        out = pd.concat([m1, m2])
        out = out.assign(conc_b_um=0.0)
        return out

    mono_a = mono(a_, b_)
    mono_b = mono(b_, a_)
    mono_b = mono_b.assign(conc_b_um=mono_b["conc_a_um"], conc_a_um=0.0)
    return combo, mono_a, mono_b


def build_dose_matrix(
    df: pd.DataFrame,
    drug_a: str,
    drug_b: str,
    cell_line: str,
    schedule: str | None = None,
    duration_h: float | None = None,
    study_ids: list[str] | None = None,
) -> DoseMatrix:
    combo, mono_a, mono_b = select_block_rows(df, drug_a, drug_b, cell_line, schedule,
                                              duration_h, study_ids)
    notes: list[str] = []
    rows = pd.concat([combo, mono_a, mono_b], ignore_index=True)
    rows["conc_a_um"] = _round_conc(rows["conc_a_um"])
    rows["conc_b_um"] = _round_conc(rows["conc_b_um"])
    bio = rows["bio_replicate"].astype(str).str.strip() if "bio_replicate" in rows else \
        pd.Series("", index=rows.index)
    # biological replicate labels are only meaningful within a study
    rows["bio_unit"] = rows["study_id"].astype(str) + ":" + np.where(bio == "", "1", bio)
    # average technical replicates within biological replicate
    rep = (rows.groupby(["conc_a_um", "conc_b_um", "bio_unit"], as_index=False)["inhibition"]
           .mean())
    # vehicle: normalised data have 0 inhibition at (0,0) by definition
    units = rep["bio_unit"].unique()
    zero = pd.DataFrame(dict(conc_a_um=0.0, conc_b_um=0.0, bio_unit=units, inhibition=0.0))
    rep = pd.concat([rep, zero], ignore_index=True)
    notes.append("Vehicle cell (0,0) set to 0 inhibition (responses are vehicle-normalised).")
    ca = np.array(sorted(rep["conc_a_um"].unique()))
    cb = np.array(sorted(rep["conc_b_um"].unique()))
    mean, sd, n = _to_matrix(rep, ca, cb)
    if mono_a.empty:
        notes.append(f"No monotherapy measurements for {drug_a} in the same study.")
    if mono_b.empty:
        notes.append(f"No monotherapy measurements for {drug_b} in the same study.")
    schedules = sorted(combo["schedule"].unique())
    durations = sorted(combo["duration_h"].dropna().unique())
    if len(schedules) > 1:
        notes.append(f"Multiple schedules pooled: {schedules}. Stratify by schedule.")
    if len(durations) > 1:
        notes.append(f"Multiple exposure durations pooled: {durations}.")
    return DoseMatrix(
        drug_a=drug_a, drug_b=drug_b, cell_line=cell_line, conc_a=ca, conc_b=cb,
        mean=mean, sd=sd, n_bio=n, replicates=rep,
        measurement_ids=rows["measurement_id"].astype(str).tolist(),
        experiment_ids=sorted(combo["experiment_id"].astype(str).unique()),
        study_ids=sorted(combo["study_id"].astype(str).unique()),
        dataset_ids=sorted(rows["dataset_id"].astype(str).unique()),
        schedule=schedules[0] if len(schedules) == 1 else "mixed",
        duration_h=float(durations[0]) if len(durations) == 1 else None,
        model_type=str(combo["model_type"].iloc[0]),
        assay=str(combo["assay"].iloc[0]) if "assay" in combo else "",
        response_types=sorted(rows["response_type"].astype(str).unique()),
        is_synthetic=bool(rows["is_synthetic"].astype(bool).any()),
        notes=notes,
    )


def list_blocks(df: pd.DataFrame) -> pd.DataFrame:
    """Enumerate available combination blocks (pair x cell line x schedule x duration)."""
    d = df[(df["control_type"] == "none") & (df["drug_a"] != "") & (df["drug_b"] != "") &
           (df["conc_a_um"] > 0) & (df["conc_b_um"] > 0)]
    if d.empty:
        return pd.DataFrame(columns=["drug_a", "drug_b", "cell_line", "model_type", "schedule",
                                     "duration_h", "n_measurements", "studies"])
    g = d.groupby(["drug_a", "drug_b", "cell_line", "model_type", "schedule", "duration_h"],
                  dropna=False)
    out = g.agg(n_measurements=("inhibition", "size"),
                studies=("study_id", lambda s: "|".join(sorted(set(map(str, s))))))
    return out.reset_index()
