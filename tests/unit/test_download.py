"""Registry downloads: file naming, checksum verification, manual sources (HTTP mocked)."""

from __future__ import annotations

import contextlib
import gzip
import hashlib

import httpx
import pytest

from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.core.provenance import sha256_content_rows
from combotrans.ingestion import download
from combotrans.ingestion.manifest import registry_entry

BODY = b"COMBI_ID,SIDM\n1:2,SIDM001\n"


def _write_gz(path, body):
    path.write_bytes(body)
    return path


@pytest.fixture
def fake_http(monkeypatch):
    calls = []

    @contextlib.contextmanager
    def stream(method, url, **kwargs):
        calls.append(url)
        yield httpx.Response(200, content=BODY, request=httpx.Request(method, url))

    monkeypatch.setattr(download.httpx, "stream", stream)
    return calls


def _entry(monkeypatch, **extra):
    info = {"name": "test", "access": "automatic",
            "download_url": "https://ndownloader.figshare.com/files/34006655", **extra}
    monkeypatch.setattr(download, "registry_entry", lambda key: dict(info))


def test_registry_filename_names_opaque_downloads(fake_http, monkeypatch):
    _entry(monkeypatch, filename="original_fitted.csv",
           expected_sha256=hashlib.sha256(BODY).hexdigest())
    path = download.download_dataset("sanger_test")
    assert path.name == "original_fitted.csv" and path.read_bytes() == BODY
    assert fake_http == ["https://ndownloader.figshare.com/files/34006655"]
    download.download_dataset("sanger_test")  # present: verified again, not re-downloaded
    assert len(fake_http) == 1


def test_url_basename_is_the_default_name(fake_http, monkeypatch):
    _entry(monkeypatch)
    assert download.download_dataset("sanger_test").name == "34006655"


def test_checksum_mismatch_is_an_error(fake_http, monkeypatch):
    _entry(monkeypatch, filename="f.csv", expected_sha256="0" * 64)
    with pytest.raises(DataSourceUnavailableError, match="Checksum mismatch"):
        download.download_dataset("sanger_test")


def test_manual_sources_are_not_downloaded(fake_http, monkeypatch):
    monkeypatch.setattr(download, "registry_entry",
                        lambda key: {"name": "DrugComb", "access": "manual"})
    with pytest.raises(DataSourceUnavailableError, match="manual download"):
        download.download_dataset("drugcomb")
    assert fake_http == []


@pytest.mark.parametrize("key", ["sanger_jaaks_original", "sanger_jaaks_validation"])
def test_figshare_entries_are_complete(key):
    e = registry_entry(key)
    assert e["access"] == "automatic" and e["filename"].endswith(".csv")
    assert len(e["expected_sha256"]) == 64 and "Jaaks" in e["publication"]
    assert "no resale" in e["license"]


def test_content_checksum_ignores_gzip_header_and_row_order(tmp_path):
    """The GDSC portal re-exports on request: same content, different bytes (see §V5)."""
    header, rows = b"a,b\n", [b"1,2\n", b"3,4\n"]
    first = tmp_path / "first.csv.gz"
    second = tmp_path / "second.csv.gz"
    with gzip.GzipFile(first, "wb", mtime=1000) as fh:
        fh.write(header + b"".join(rows))
    with gzip.GzipFile(second, "wb", mtime=2_000_000) as fh:
        fh.write(header + b"".join(reversed(rows)))
    assert first.read_bytes() != second.read_bytes()
    assert sha256_content_rows(first) == sha256_content_rows(second)
    # a changed value is not ignored
    changed = tmp_path / "changed.csv.gz"
    with gzip.GzipFile(changed, "wb", mtime=1000) as fh:
        fh.write(header + b"1,2\n3,5\n")
    assert sha256_content_rows(changed) != sha256_content_rows(first)
    # the header line keeps its place rather than being sorted among the rows
    plain = tmp_path / "plain.csv"
    plain.write_bytes(header + b"".join(rows))
    assert sha256_content_rows(plain) == sha256_content_rows(first)


def test_content_checksum_mismatch_is_an_error(monkeypatch, tmp_path):
    body = gzip.compress(b"a,b\n1,2\n")

    @contextlib.contextmanager
    def stream(method, url, **kwargs):
        yield httpx.Response(200, content=body, request=httpx.Request(method, url))

    monkeypatch.setattr(download.httpx, "stream", stream)
    _entry(monkeypatch, filename="f.csv.gz", expected_content_sha256="0" * 64)
    with pytest.raises(DataSourceUnavailableError, match="Content checksum mismatch"):
        download.download_dataset("sanger_test")
    _entry(monkeypatch, filename="g.csv.gz",
           expected_content_sha256=sha256_content_rows(
               _write_gz(tmp_path / "ref.csv.gz", body)))
    assert download.download_dataset("sanger_test").name == "g.csv.gz"


def test_sanger_breast_entry_is_pinned_by_content(tmp_path):
    e = registry_entry("sanger_anchor_breast")
    # the byte hash of a download generated on request is not a usable pin
    assert "expected_sha256" not in e
    assert len(e["expected_content_sha256"]) == 64
    assert e["filename"] == "breast_anchor_combo.csv.gz" and e["version"]
