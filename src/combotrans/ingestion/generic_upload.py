"""Generic CSV / TSV / Excel ingestion.

``import_file`` is the single entry point used by the CLI, the API upload endpoint and the
dashboard. It:

1. detects the file format (extension, then delimiter sniffing),
2. copies the raw file into ``data/raw/<dataset_id>/`` (never overwriting an existing file
   with different content) and records its SHA-256,
3. harmonises it (see :mod:`combotrans.harmonization.pipeline`),
4. writes interim outputs (rejected rows, mapping reports) and the processed parquet/CSV,
5. writes a dataset manifest.
"""

from __future__ import annotations

import csv
import io
import shutil
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from combotrans.config import data_dir
from combotrans.core.enums import ResponseType
from combotrans.core.exceptions import SchemaValidationError
from combotrans.core.models import DatasetManifestEntry
from combotrans.core.provenance import ProcessingStep, sha256_file
from combotrans.harmonization.cell_line_normalization import CellLineRegistry
from combotrans.harmonization.drug_normalization import DrugRegistry
from combotrans.harmonization.pipeline import ColumnMapping, HarmonizationResult, harmonize
from combotrans.ingestion.manifest import new_manifest, save_manifest

SUPPORTED_EXTENSIONS = {".csv", ".tsv", ".txt", ".xlsx"}


def detect_format(path: str | Path) -> str:
    p = Path(path)
    ext = p.suffix.lower()
    if ext == ".xlsx":
        return "xlsx"
    if ext not in SUPPORTED_EXTENSIONS:
        raise SchemaValidationError(f"Unsupported file type {ext!r}; use CSV, TSV or XLSX")
    with open(p, newline="", encoding="utf-8-sig") as fh:
        sample = fh.read(8192)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        return {"\t": "tsv", ",": "csv", ";": "csv_semicolon"}[dialect.delimiter]
    except csv.Error:
        return "tsv" if ext == ".tsv" else "csv"


def read_table(path: str | Path) -> pd.DataFrame:
    fmt = detect_format(path)
    if fmt == "xlsx":
        return pd.read_excel(path, dtype=object)
    sep = {"csv": ",", "tsv": "\t", "csv_semicolon": ";"}[fmt]
    return pd.read_csv(path, sep=sep, dtype=object, keep_default_na=True,
                       encoding="utf-8-sig")


def read_bytes(content: bytes, filename: str) -> pd.DataFrame:
    ext = Path(filename).suffix.lower()
    if ext == ".xlsx":
        return pd.read_excel(io.BytesIO(content), dtype=object)
    text = content.decode("utf-8-sig")
    sep = "\t" if ext == ".tsv" or text.split("\n", 1)[0].count("\t") > 0 else ","
    return pd.read_csv(io.StringIO(text), sep=sep, dtype=object)


@dataclass
class ImportResult:
    dataset_id: str
    harmonization: HarmonizationResult
    manifest: DatasetManifestEntry
    processed_path: Path


def _store_raw(path: Path, dataset_id: str) -> Path:
    dest_dir = data_dir() / "raw" / dataset_id
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / path.name
    if dest.exists():
        if sha256_file(dest) != sha256_file(path):
            raise FileExistsError(
                f"Raw file {dest} already exists with different content; raw data are never "
                "overwritten. Use a new dataset_id or file name.")
        return dest
    if path.resolve() != dest.resolve():
        shutil.copy2(path, dest)
    return dest


def processed_path(dataset_id: str) -> Path:
    return data_dir() / "processed" / f"{dataset_id}.csv"


def import_file(
    path: str | Path,
    dataset_id: str,
    mapping: ColumnMapping | None = None,
    source_key: str | None = None,
    drug_registry: DrugRegistry | None = None,
    cell_registry: CellLineRegistry | None = None,
    is_synthetic: bool = False,
    default_response_type: ResponseType | str | None = None,
    raw: pd.DataFrame | None = None,
    store_raw: bool = True,
) -> ImportResult:
    path = Path(path)
    stored = _store_raw(path, dataset_id) if store_raw else path
    checksum = sha256_file(stored)
    table = raw if raw is not None else read_table(stored)
    res = harmonize(table, dataset_id, mapping, drug_registry, cell_registry, is_synthetic,
                    default_response_type)

    interim = data_dir() / "interim" / dataset_id
    interim.mkdir(parents=True, exist_ok=True)
    res.rejected.to_csv(interim / "rejected_rows.csv", index=False)
    res.drug_mapping.to_csv(interim / "drug_mapping_report.csv", index=False)
    res.cell_line_mapping.to_csv(interim / "cell_line_mapping_report.csv", index=False)

    out = processed_path(dataset_id)
    out.parent.mkdir(parents=True, exist_ok=True)
    res.data.to_csv(out, index=False)

    manifest = new_manifest(dataset_id, source_key, is_synthetic=is_synthetic)
    manifest.raw_files = {stored.name: checksum}
    manifest.records_imported = res.n_imported
    manifest.records_rejected = res.n_rejected
    steps = [ProcessingStep(step="raw_storage", description=f"Stored raw file {stored.name}",
                            parameters={"sha256": checksum})] + res.steps
    manifest.processing_history = [s.model_dump(mode="json") for s in steps]
    save_manifest(manifest)
    return ImportResult(dataset_id, res, manifest, out)


def load_processed(dataset_id: str) -> pd.DataFrame:
    path = processed_path(dataset_id)
    if not path.exists():
        raise FileNotFoundError(f"No processed data for dataset {dataset_id!r} ({path})")
    return read_processed_csv(path)


def read_processed_csv(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, keep_default_na=False, na_values=[""],
                     dtype={"drug_a": str, "drug_b": str, "bio_replicate": str,
                            "tech_replicate": str, "plate": str, "batch": str})
    for c in ("drug_a", "drug_b", "bio_replicate", "tech_replicate", "plate", "batch", "assay",
              "publication", "laboratory", "parent_dataset", "tissue", "cancer_type",
              "drug_a_original", "drug_b_original"):
        if c in df:
            df[c] = df[c].astype(object).where(df[c].notna(), "").astype(str)
    return df
