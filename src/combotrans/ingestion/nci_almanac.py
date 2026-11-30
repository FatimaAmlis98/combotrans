"""NCI-ALMANAC adapter (ComboDrugGrowth_Nov2017.csv).

Source: NCI DTP, https://dtp.cancer.gov/ncialmanac/ ; Holbeck SL et al. Cancer Res 2017;
77(13):3564-3576. The public file (~3.7 M rows, 615 MB uncompressed) is downloaded by
``combotrans datasets download nci_almanac`` and verified against the SHA-256 recorded in
``configs/datasets.yaml``.

Column mapping (file columns → canonical schema):

* ``NSC1``/``NSC2`` → drug identifiers ``NSC<id>`` (NSC2 empty = monotherapy row)
* ``CONC1``/``CONC2`` with ``CONCUNIT1``/``CONCUNIT2`` (molar, "M") → µM
* ``PERCENTGROWTH`` → ``response_type = nci_percent_growth`` (inhibition = 1 − PG/100; PG < 0
  means net cell kill, so inhibition > 1 is possible)
* ``CELLNAME`` → cell line; ``PANEL`` → tissue/cancer type; all NCI-60 lines are cancer models
* ``SCREENER`` → laboratory (screening centre code); ``STUDY`` → study; ``PLATE`` → plate;
  ``TESTDATE`` → biological replicate and batch (separate test dates are separate runs)
* rows with ``VALID != 'Y'`` are rejected (counted in the manifest)
* ``EXPECTEDGROWTH`` and ``SCORE`` (NCI's own expectation and ComboScore) are kept in a
  side table for validation, not used by the ComboTrans engine.

Not inferred: exposure duration and schedule are not stored per row in this file.
Schedule is set to ``simultaneous`` (ALMANAC co-treated both agents, Holbeck 2017);
duration is left missing unless supplied (``duration_h``) — the QC engine reports it.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd

from combotrans.config import data_dir
from combotrans.core.models import MEASUREMENT_COLUMNS
from combotrans.core.provenance import ProcessingStep, sha256_file
from combotrans.harmonization.deduplication import find_exact_duplicates, orient_pairs
from combotrans.harmonization.text import clean_identifiers
from combotrans.harmonization.units import to_micromolar

USECOLS = ["COMBODRUGSEQ", "SCREENER", "STUDY", "TESTDATE", "PLATE", "NSC1", "CONC1",
           "CONCUNIT1", "NSC2", "CONC2", "CONCUNIT2", "PERCENTGROWTH", "EXPECTEDGROWTH",
           "SCORE", "VALID", "PANEL", "CELLNAME"]
DATASET_ID = "nci_almanac"


def read_almanac(path: str | Path, panels: Iterable[str] | None = None,
                 cell_lines: Iterable[str] | None = None, nsc: Iterable[str] | None = None,
                 max_rows: int | None = None, chunksize: int = 500_000) -> pd.DataFrame:
    """Stream the file in chunks, keeping only rows matching the optional filters."""
    panels = set(panels) if panels else None
    cells = set(cell_lines) if cell_lines else None
    nscs = {str(x) for x in nsc} if nsc else None
    keep = []
    n = 0
    for chunk in pd.read_csv(path, usecols=USECOLS, chunksize=chunksize,
                             dtype={"NSC1": str, "NSC2": str, "STUDY": str, "PLATE": str,
                                    "SCREENER": str, "TESTDATE": str}):
        if panels is not None:
            chunk = chunk[chunk["PANEL"].isin(panels)]
        if cells is not None:
            chunk = chunk[chunk["CELLNAME"].isin(cells)]
        if nscs is not None:
            chunk = chunk[chunk["NSC1"].isin(nscs) & (chunk["NSC2"].isna() |
                                                      chunk["NSC2"].isin(nscs))]
        keep.append(chunk)
        n += len(chunk)
        if max_rows is not None and n >= max_rows:
            break
    out = pd.concat(keep, ignore_index=True) if keep else pd.DataFrame(columns=USECOLS)
    return out.head(max_rows) if max_rows is not None else out


def _conc_um(values: pd.Series, units: pd.Series) -> np.ndarray:
    out = np.zeros(len(values))
    v = pd.to_numeric(values, errors="coerce").to_numpy()
    u = units.fillna("").astype(str).to_numpy()
    cache: dict[str, float] = {}
    for i, (val, unit) in enumerate(zip(v, u, strict=True)):
        if not np.isfinite(val):
            out[i] = 0.0 if unit == "" else np.nan
            continue
        if unit not in cache:
            cache[unit] = to_micromolar(1.0, unit)
        out[i] = val * cache[unit]
    return out


def harmonize_almanac(raw: pd.DataFrame, duration_h: float | None = None
                      ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return (canonical measurements, side table with NCI expectations, rejected rows)."""
    valid = raw["VALID"].astype(str) == "Y"
    rejected = raw.loc[~valid].assign(rejection_reason="VALID != 'Y' in source")
    r = raw.loc[valid].reset_index(drop=True)
    mono = r["NSC2"].isna() | (r["NSC2"].astype(str).str.strip() == "")
    out = pd.DataFrame({
        "measurement_id": [f"{DATASET_ID}:{x}" for x in r["COMBODRUGSEQ"]],
        "dataset_id": DATASET_ID,
        "study_id": r["STUDY"].astype(str),
        "publication": "doi:10.1158/0008-5472.CAN-17-0489",
        "laboratory": r["SCREENER"].astype(str),
        "parent_dataset": "",
        "bio_replicate": r["TESTDATE"].astype(str),
        "tech_replicate": r["PLATE"].astype(str),
        "plate": r["PLATE"].astype(str),
        "batch": r["TESTDATE"].astype(str),
        "assay": "NCI-60 growth (screening centre " + r["SCREENER"].astype(str) + ")",
        "cell_line": clean_identifiers(r["CELLNAME"].astype(str))[0],
        "cell_line_original": r["CELLNAME"].astype(str),
        "model_type": "cancer",
        "tissue": r["PANEL"].astype(str),
        "cancer_type": r["PANEL"].astype(str),
        "drug_a": "NSC" + r["NSC1"].astype(str),
        "drug_a_original": r["NSC1"].astype(str),
        "drug_b": np.where(mono, "", "NSC" + r["NSC2"].astype(object).where(r["NSC2"].notna(), "")
                           .astype(str)),
        "drug_b_original": r["NSC2"].astype(object).where(r["NSC2"].notna(), "").astype(str),
        "conc_a_um": _conc_um(r["CONC1"], r["CONCUNIT1"]),
        "conc_b_um": np.where(mono, 0.0, _conc_um(r["CONC2"], r["CONCUNIT2"])),
        "conc_a_original": r["CONC1"].astype(str) + " " + r["CONCUNIT1"].astype(str),
        "conc_b_original": r["CONC2"].astype(object).where(r["CONC2"].notna(), "").astype(str)
        + " " + r["CONCUNIT2"].astype(object).where(r["CONCUNIT2"].notna(), "").astype(str),
        "schedule": "simultaneous",
        "duration_h": duration_h if duration_h is not None else np.nan,
        "response_type": "nci_percent_growth",
        "response_original": pd.to_numeric(r["PERCENTGROWTH"], errors="coerce"),
        "inhibition": 1.0 - pd.to_numeric(r["PERCENTGROWTH"], errors="coerce") / 100.0,
        "control_type": "none",
        "is_synthetic": False,
    })
    side = pd.DataFrame({"measurement_id": out["measurement_id"],
                         "nci_expected_growth": pd.to_numeric(r["EXPECTEDGROWTH"],
                                                              errors="coerce"),
                         "nci_score": pd.to_numeric(r["SCORE"], errors="coerce")})
    out = orient_pairs(out)
    out["experiment_id"] = (DATASET_ID + "::" + out["study_id"] + "::" + out["cell_line"] + "::"
                            + out["drug_a"] + "+" + out["drug_b"])
    out = out[MEASUREMENT_COLUMNS]
    out["is_duplicate"] = find_exact_duplicates(out).to_numpy()
    return out, side, rejected


def import_almanac(path: str | Path, dataset_id: str = DATASET_ID, duration_h: float | None = None,
                   **filters) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read (with optional filters), harmonise and write processed outputs + manifest."""
    from combotrans.ingestion.manifest import new_manifest, save_manifest

    path = Path(path)
    raw = read_almanac(path, **filters)
    data, side, rejected = harmonize_almanac(raw, duration_h)
    data["dataset_id"] = dataset_id
    proc = data_dir() / "processed"
    proc.mkdir(parents=True, exist_ok=True)
    data.to_csv(proc / f"{dataset_id}.csv", index=False)
    interim = data_dir() / "interim" / dataset_id
    interim.mkdir(parents=True, exist_ok=True)
    side.to_csv(interim / "nci_expectations.csv", index=False)
    rejected.to_csv(interim / "rejected_rows.csv", index=False)
    m = new_manifest(dataset_id, "nci_almanac")
    m.raw_files = {path.name: sha256_file(path)}
    m.records_imported, m.records_rejected = len(data), len(rejected)
    m.processing_history = [ProcessingStep(
        step="nci_almanac_import", description="Filtered, harmonised NCI-ALMANAC",
        parameters={k: (sorted(v) if isinstance(v, (set, list, tuple)) else v)
                    for k, v in filters.items()},
        records_in=len(raw), records_out=len(data)).model_dump(mode="json")]
    save_manifest(m)
    return data, side
