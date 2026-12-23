"""Melanoma monotherapy + combination screen (Ayuda-Durán P, Hanes R et al.) adapter.

Source: Zenodo deposit 18962045 ("Supplementary Data"), the raw-data deposit of
Ayuda-Durán P, Hanes R, Rønneberg L, Alver TN, Øy GF, Hauge S, *et al.*
*Systematic interrogation of drug sensitivities in melanoma reveals potent synergistic and
antagonistic drug combinations with translational potential.* *Commun Med* 2026;6(1).
doi:10.1038/s43856-026-01583-w, PMID 42062484.

Why this dataset is registered
------------------------------
It is the only public screen that puts a cancer panel and a **tissue-matched** non-malignant
panel of the same lineage through the same assay in the same laboratory: 61 drugs across 23
melanoma cell lines and 2 immortalised non-malignant melanocyte lines (Hermes 3C, Hermes 4C).
It is therefore the measurement that tests the assumption ComboTrans dropped in Phase B —
that a *tissue-matched* normal model is the right comparator for a selectivity estimate.
``scripts/run_tissue_matching.py`` runs that test.

What the deposit does and does not contain (verified against the files, 2026-12-23)
-----------------------------------------------------------------------------------
* ``Suppl Data 09.zip`` → ``Drug Activity Range.csv``: ED10/ED50/ED90 in µM for **all 25
  cell lines × 61 drugs** (1,525 rows). Complete; this is the monotherapy sensitivity table.
* ``Suppl Data 11.zip`` → ``AUCs.csv``: dose-response AUC for 23 lines × 60 drugs. It omits
  MM382 and MM388 and one drug, and it contains negative values, so it is read but used only
  as a rank-level robustness check, never as a ratio.
* ``Suppl Data 12.zip`` → ``data.csv``: well-level viability for the **combination** screen,
  1,299,594 rows over 22 cell lines. It includes **only one of the two melanocyte lines**
  (Hermes 4); Hermes 3 was not run in combination. Monotherapy arms are present as
  single-drug wells, so a null model is computable for Hermes 4 but there is no second
  matched normal line to check it against.
* ``Suppl Data 01.xlsx``: cell-line annotation with Cellosaurus IDs, disease and site.

The ED values in ``Drug Activity Range.csv`` are **curve extrapolations** and are routinely
outside the tested concentration range (ED50 values up to 1e59 µM appear for drugs that
never reached 50 % effect). :func:`censor_to_tested_range` clips them to the concentrations
actually tested and returns the repo's censoring qualifier (``=``, ``<``, ``>``), the same
vocabulary ``selectivity/selectivity_index.py`` uses. Uncensored ED values must not be used.

The files use ``;`` as the field separator and ``,`` as the decimal separator.
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

DATASET_ID = "melanoma_ayuda_duran_2026"
PUBLICATION = "doi:10.1038/s43856-026-01583-w"

#: The two non-malignant comparator lines, as named in the deposit's data files.
#: Both are hTERT/CDK4R24C-immortalised neonatal foreskin melanocytes — non-malignant but
#: **not primary**; the transformation-status objection the repository records against HaCaT
#: applies here too.
MELANOCYTE_LINES: dict[str, str] = {"Hermes 3": "CVCL_VS12", "Hermes 4": "CVCL_VS21"}

#: Melanoma lines present in the ED table but absent from the AUC table.
AUC_MISSING_LINES = ("MM382", "MM388")

ACTIVITY_COLUMNS = {
    "Cell Line": "cell_line", "Drug": "drug", "ED10": "ed10_um", "ED50": "ed50_um",
    "ED90": "ed90_um", "Unit": "unit",
}

WELL_COLUMNS = {
    "Sample": "cell_line", "Combination ID": "combination_id", "Drug": "drug",
    "Drug Concentration": "conc_um", "Unit": "unit", "Plate Number": "plate",
    "Destination Plate Barcode": "plate_barcode", "Destination Well": "well",
    "Viability": "viability", "Inhibition": "inhibition",
}


def _read_text(path: str | Path, member: str | None = None) -> str:
    """Read a deposit file, transparently reaching inside a single-member zip."""
    path = Path(path)
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as z:
            names = [n for n in z.namelist() if not n.endswith("/")]
            if member is None:
                if len(names) != 1:
                    raise ValueError(
                        f"{path.name} holds {len(names)} members; name one explicitly")
                member = names[0]
            return z.read(member).decode("utf-8")
    return path.read_text(encoding="utf-8")


def _to_float(series: pd.Series) -> pd.Series:
    """Parse the deposit's comma-decimal numbers. Blank and non-numeric become NaN."""
    return pd.to_numeric(series.astype(str).str.strip().str.replace(",", ".", regex=False),
                         errors="coerce")


def read_activity_range(path: str | Path) -> pd.DataFrame:
    """``Drug Activity Range.csv`` → one row per cell line × drug.

    Returns ``cell_line, drug, ed10_um, ed50_um, ed90_um, unit, is_melanocyte,
    cellosaurus_id, model_type``. ED values are the deposit's raw curve estimates and are
    **not** yet censored — call :func:`censor_to_tested_range`.
    """
    df = pd.read_csv(io.StringIO(_read_text(path, "Drug Activity Range.csv")), sep=";",
                     dtype=str)
    df.columns = [c.strip() for c in df.columns]
    missing = [c for c in ACTIVITY_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"Melanoma activity-range file missing columns: {missing}")
    out = df[list(ACTIVITY_COLUMNS)].rename(columns=ACTIVITY_COLUMNS)
    for c in ("ed10_um", "ed50_um", "ed90_um"):
        out[c] = _to_float(out[c])
    for c in ("cell_line", "drug", "unit"):
        out[c] = out[c].astype(str).str.strip()
    units = set(out["unit"].unique())
    if units != {"µM"} and units != {"μM"}:  # noqa: RUF001 — two distinct Unicode mu signs
        raise ValueError(f"Expected micromolar ED values throughout, found units {units}")
    out["is_melanocyte"] = out["cell_line"].isin(MELANOCYTE_LINES)
    out["cellosaurus_id"] = out["cell_line"].map(MELANOCYTE_LINES)
    out["model_type"] = np.where(out["is_melanocyte"], "normal", "cancer")
    out["dataset_id"] = DATASET_ID
    out["publication"] = PUBLICATION
    return out


def read_auc(path: str | Path) -> pd.DataFrame:
    """``AUCs.csv`` (drugs × cell lines, wide) → long ``drug, cell_line, auc``.

    The deposit's AUC values include negatives, so they are a relative, rank-level measure
    only: never form a ratio of them.
    """
    df = pd.read_csv(io.StringIO(_read_text(path, "AUCs.csv")), dtype=str)
    df = df.rename(columns={df.columns[0]: "drug"})
    long = df.melt(id_vars="drug", var_name="cell_line", value_name="auc")
    long["auc"] = _to_float(long["auc"])
    long["cell_line"] = long["cell_line"].str.strip()
    long["drug"] = long["drug"].str.strip()
    long["is_melanocyte"] = long["cell_line"].isin(MELANOCYTE_LINES)
    return long


def read_combination_wells(path: str | Path, usecols: bool = True) -> pd.DataFrame:
    """``data.csv`` from ``Suppl Data 12.zip`` → well-level combination measurements.

    One row per drug *per well*, so a 2-drug well appears twice. ``n_drugs_in_well`` marks
    which wells are monotherapy arms (1) and which are combination wells (2).
    """
    text = _read_text(path, "data.csv")
    df = pd.read_csv(io.StringIO(text), dtype=str,
                     usecols=list(WELL_COLUMNS) if usecols else None)
    df = df.rename(columns=WELL_COLUMNS)
    for c in ("conc_um", "viability", "inhibition"):
        df[c] = _to_float(df[c])
    key = ["cell_line", "plate_barcode", "well", "combination_id"]
    df["n_drugs_in_well"] = df.groupby(key)["drug"].transform("size")
    df["arm"] = np.where(df["n_drugs_in_well"] == 1, "monotherapy", "combination")
    df["is_melanocyte"] = df["cell_line"].isin(MELANOCYTE_LINES)
    df["dataset_id"] = DATASET_ID
    return df


def concentration_ranges_tested(wells: pd.DataFrame) -> pd.DataFrame:
    """Per-drug minimum and maximum concentration actually placed on a plate.

    This is the censoring boundary for the extrapolated ED values: a reported ED50 outside
    ``[conc_min_um, conc_max_um]`` was never observed, it was fitted beyond the data.

    **The bounds come from a different screen from the ED values.** The deposit publishes no
    well-level file for the monotherapy screen that produced ``Drug Activity Range.csv``, so
    the only concentrations this repository can see are those of the *combination* screen
    (``Suppl Data 12.zip``, 22 cell lines, 63 drug names, against the ED table's 25 lines and
    61 drugs). Where the combination screen's top concentration for a drug is lower than the
    monotherapy screen's, that drug's ED50s are over-censored and its ``>`` count inflated;
    where it is higher, they are under-censored. This is an approximation, recorded as a
    limitation in ``docs/tissue_matching.md``, not an equivalence.
    """
    g = wells.groupby("drug")["conc_um"]
    return pd.DataFrame({"conc_min_um": g.min(), "conc_max_um": g.max(),
                         "n_levels": g.nunique()})


def censor_to_tested_range(activity: pd.DataFrame, ranges: pd.DataFrame,
                           column: str = "ed50_um") -> pd.DataFrame:
    """Clip an ED column to the tested range and record the censoring qualifier.

    Adds ``<column>_censored`` (clipped value) and ``<column>_qualifier`` with the repo's
    vocabulary: ``=`` observed within the tested range, ``<`` below the lowest tested
    concentration, ``>`` not reached within the tested range. Drugs with no recorded range
    get qualifier ``?`` and a NaN censored value — they are excluded, not guessed at.
    """
    out = activity.merge(ranges, left_on="drug", right_index=True, how="left")
    value, lo, hi = out[column], out["conc_min_um"], out["conc_max_um"]
    known = lo.notna() & hi.notna() & value.notna()
    qualifier = np.where(~known, "?", np.where(value < lo, "<", np.where(value > hi, ">", "=")))
    out[f"{column}_qualifier"] = qualifier
    out[f"{column}_censored"] = np.where(known, value.clip(lower=lo, upper=hi), np.nan)
    return out
