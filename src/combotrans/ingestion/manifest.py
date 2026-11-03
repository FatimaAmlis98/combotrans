"""Dataset manifest: one JSON file per dataset under ``data/manifests/``.

The manifest records name, provider, URL, access date, version, publication, licence,
SHA-256 of every raw file, import/rejection counts, schema version and the full processing
history, satisfying the provenance requirements in the project specification.
"""

from __future__ import annotations

import json
from datetime import date
from pathlib import Path

from combotrans.config import data_dir, load_config
from combotrans.core.models import DatasetManifestEntry


def manifests_dir() -> Path:
    d = data_dir() / "manifests"
    d.mkdir(parents=True, exist_ok=True)
    return d


def registry_entry(dataset_key: str) -> dict:
    reg = load_config("datasets").get("datasets", {})
    return dict(reg.get(dataset_key, {}))


def new_manifest(dataset_id: str, source_key: str | None = None, **overrides) -> DatasetManifestEntry:
    """Create a manifest pre-filled from ``configs/datasets.yaml`` when ``source_key`` is known."""
    info = registry_entry(source_key) if source_key else {}
    fields = dict(
        dataset_id=dataset_id,
        name=info.get("name", dataset_id),
        provider=info.get("provider", "user upload"),
        official_url=info.get("official_url"),
        access_date=date.today(),
        version=info.get("version"),
        publication=info.get("publication"),
        license=info.get("license"),
    )
    fields.update(overrides)
    return DatasetManifestEntry(**fields)


def save_manifest(m: DatasetManifestEntry, directory: Path | None = None) -> Path:
    path = (directory or manifests_dir()) / f"{m.dataset_id}.json"
    path.write_text(m.model_dump_json(indent=2))
    return path


def load_manifest(dataset_id: str, directory: Path | None = None) -> DatasetManifestEntry:
    path = (directory or manifests_dir()) / f"{dataset_id}.json"
    return DatasetManifestEntry.model_validate_json(path.read_text())


def list_manifests(directory: Path | None = None) -> list[DatasetManifestEntry]:
    d = directory or manifests_dir()
    return [DatasetManifestEntry.model_validate(json.loads(p.read_text()))
            for p in sorted(d.glob("*.json"))]
