"""Registry downloads: file naming, checksum verification, manual sources (HTTP mocked)."""

from __future__ import annotations

import contextlib
import hashlib

import httpx
import pytest

from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.ingestion import download
from combotrans.ingestion.manifest import registry_entry

BODY = b"COMBI_ID,SIDM\n1:2,SIDM001\n"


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
