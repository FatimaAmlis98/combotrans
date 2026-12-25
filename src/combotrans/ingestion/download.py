"""Reproducible downloads for datasets with ``access: automatic`` in configs/datasets.yaml.

* Streams the file to ``data/raw/<dataset_id>/`` (never overwriting an existing file).
* Computes SHA-256 and compares it with ``expected_sha256`` when recorded; a mismatch is an
  error (the release changed or the download is corrupt) — it is never silently accepted.
* For sources generated on request, whose bytes differ between identical exports, the registry
  records ``expected_content_sha256`` instead: the digest of the CSV content, independent of
  compression and row order (:func:`combotrans.core.provenance.sha256_content_rows`). A
  mismatch is the same error; the byte digest of the download is still recorded in the
  manifest. An entry carries one of the two, never both.
* Writes/updates the dataset manifest with URL, access date and checksum.

Datasets with ``access: manual`` raise :class:`DataSourceUnavailableError` carrying the
documented manual-import instructions instead of pretending to download.
"""

from __future__ import annotations

import zipfile
from pathlib import Path

import httpx

from combotrans import __version__
from combotrans.config import data_dir
from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.core.provenance import ProcessingStep, sha256_content_rows, sha256_file
from combotrans.ingestion.manifest import new_manifest, registry_entry, save_manifest


def download_dataset(key: str, force: bool = False, timeout: float = 600.0) -> Path:
    info = registry_entry(key)
    if not info:
        raise KeyError(f"Unknown dataset {key!r}")
    if info.get("access") != "automatic":
        raise DataSourceUnavailableError(
            f"{info.get('name', key)} requires manual download: "
            f"{info.get('manual_instructions', 'see docs/data_sources.md')}")
    url = info["download_url"]
    dest_dir = data_dir() / "raw" / key
    dest_dir.mkdir(parents=True, exist_ok=True)
    # registry `filename` names files whose URL ends in an opaque id (e.g. figshare downloads)
    dest = dest_dir / info.get("filename", url.rsplit("/", 1)[-1])
    if not dest.exists() or force:
        tmp = dest.with_suffix(dest.suffix + ".part")
        try:
            with httpx.stream("GET", url, timeout=timeout, follow_redirects=True,
                              headers={"User-Agent": f"ComboTrans/{__version__}"}) as r:
                r.raise_for_status()
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_bytes(1 << 20):
                        fh.write(chunk)
        except httpx.HTTPError as exc:
            tmp.unlink(missing_ok=True)
            raise DataSourceUnavailableError(f"Download failed for {key}: {exc}") from exc
        tmp.rename(dest)
    digest = sha256_file(dest)
    expected = info.get("expected_sha256")
    if expected and digest != expected:
        raise DataSourceUnavailableError(
            f"Checksum mismatch for {dest.name}: expected {expected}, got {digest}. The source "
            "release may have changed; verify before use.")
    expected_content = info.get("expected_content_sha256")
    content_digest = None
    if expected_content:
        content_digest = sha256_content_rows(dest)
        if content_digest != expected_content:
            raise DataSourceUnavailableError(
                f"Content checksum mismatch for {dest.name}: expected {expected_content}, got "
                f"{content_digest}. The source release may have changed; verify before use. "
                "(This digest ignores compression and row order, so a value, column or row "
                "has changed.)")
    if dest.suffix == ".zip":
        with zipfile.ZipFile(dest) as z:
            for name in z.namelist():
                target = dest_dir / name
                if not target.exists():
                    z.extract(name, dest_dir)
    m = new_manifest(key, key)
    m.raw_files = {dest.name: digest}
    parameters: dict[str, str] = {"sha256": digest}
    if content_digest:
        parameters["content_sha256"] = content_digest
    m.processing_history = [ProcessingStep(step="download", description=f"Downloaded {url}",
                                           parameters=parameters).model_dump(mode="json")]
    save_manifest(m)
    return dest
