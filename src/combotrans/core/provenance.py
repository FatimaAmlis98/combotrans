"""Provenance utilities: checksums, processing steps and analysis records.

Every analysis result produced by the engine carries an :class:`AnalysisProvenance` that
records the inputs (dataset ids + measurement ids), method, parameters, software version and
timestamp, satisfying the "transparent calculations" rule.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import platform
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

from combotrans import __version__


def sha256_file(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """Return the SHA-256 hex digest of a file, streaming in chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(chunk_size):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_content_rows(path: str | Path) -> str:
    """SHA-256 of a CSV's *content*, independent of compression and of row order.

    Some providers (the GDSC combinations portal) generate the download on request, so the
    gzip header timestamp and the order of the data rows change between identical exports and
    a byte checksum of the download rejects unchanged data. This digest covers the header line
    followed by the data rows in sorted order, so it changes if and only if a value, a column
    or a row changes. Gzipped files (``.gz``) are decompressed first; other files are read as
    text. Line endings are normalised; the file must fit in memory.
    """
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as fh:  # type: ignore[operator]
        lines = fh.read().splitlines()
    if not lines:
        return hashlib.sha256(b"").hexdigest()
    h = hashlib.sha256()
    h.update((lines[0] + "\n").encode())
    for line in sorted(lines[1:]):
        h.update((line + "\n").encode())
    return h.hexdigest()


def stable_hash(obj: Any) -> str:
    """Deterministic short hash of a JSON-serialisable object (used for ids)."""
    payload = json.dumps(obj, sort_keys=True, default=str).encode()
    return hashlib.sha256(payload).hexdigest()[:16]


def utc_now() -> datetime:
    return datetime.now(UTC)


class ProcessingStep(BaseModel):
    step: str
    description: str
    timestamp: datetime = Field(default_factory=utc_now)
    parameters: dict[str, Any] = Field(default_factory=dict)
    records_in: int | None = None
    records_out: int | None = None
    software_version: str = __version__


class AnalysisProvenance(BaseModel):
    analysis: str
    method: str
    parameters: dict[str, Any] = Field(default_factory=dict)
    dataset_ids: list[str] = Field(default_factory=list)
    experiment_ids: list[str] = Field(default_factory=list)
    n_input_records: int = 0
    input_fingerprint: str | None = None
    software_version: str = __version__
    python_version: str = Field(default_factory=platform.python_version)
    timestamp: datetime = Field(default_factory=utc_now)
    contains_synthetic_data: bool = False


def provenance_for(
    analysis: str,
    method: str,
    data: Any | None = None,
    parameters: dict[str, Any] | None = None,
) -> AnalysisProvenance:
    """Build an :class:`AnalysisProvenance` from a measurement DataFrame (if given)."""
    prov = AnalysisProvenance(analysis=analysis, method=method, parameters=parameters or {})
    if data is not None and len(data) > 0:
        prov.n_input_records = int(len(data))
        if "dataset_id" in data:
            prov.dataset_ids = sorted({str(x) for x in data["dataset_id"].unique()})
        if "experiment_id" in data:
            prov.experiment_ids = sorted({str(x) for x in data["experiment_id"].unique()})
        if "measurement_id" in data:
            prov.input_fingerprint = stable_hash(sorted(map(str, data["measurement_id"])))
        if "is_synthetic" in data:
            prov.contains_synthetic_data = bool(data["is_synthetic"].astype(bool).any())
    return prov
