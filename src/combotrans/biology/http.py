"""Polite, cached HTTP access to public REST APIs (ChEMBL, Reactome, ClinicalTrials.gov,
PubChem).

* Responses are cached as JSON under ``data/external/cache/<source>/`` together with the
  request URL and access timestamp (provenance), so analyses are reproducible offline.
* A minimum interval between requests per host is enforced (rate limiting).
* No credentials are used or required. A generic User-Agent identifies the client.
* Errors raise :class:`DataSourceUnavailableError`; callers report the source as
  unavailable rather than inventing data.
"""

from __future__ import annotations

import json
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx

from combotrans import __version__
from combotrans.config import data_dir
from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.core.provenance import stable_hash

_LAST_CALL: dict[str, float] = {}
MIN_INTERVAL_S = 0.34  # ≤ 3 requests / second / host


class CachedClient:
    def __init__(self, source: str, transport: httpx.BaseTransport | None = None,
                 cache: bool = True, timeout: float = 30.0) -> None:
        self.source = source
        self.cache = cache
        self._client = httpx.Client(
            transport=transport, timeout=timeout, follow_redirects=True,
            headers={"User-Agent": f"ComboTrans/{__version__} (research software)",
                     "Accept": "application/json"})

    def _cache_path(self, url: str, params: dict | None) -> Path:
        d = data_dir() / "external" / "cache" / self.source
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{stable_hash([url, params or {}])}.json"

    def get_json(self, url: str, params: dict | None = None, as_text: bool = False
                 ) -> tuple[Any, dict]:
        """Return (payload, provenance). Provenance has url, params, accessed, from_cache.

        With ``as_text`` the response body is returned as a string (e.g. XML documents).
        """
        path = self._cache_path(url, params)
        if self.cache and path.exists():
            blob = json.loads(path.read_text())
            return blob["payload"], {**blob["provenance"], "from_cache": True}
        host = httpx.URL(url).host
        wait = MIN_INTERVAL_S - (time.monotonic() - _LAST_CALL.get(host, 0.0))
        if wait > 0:
            time.sleep(wait)
        try:
            r = self._client.get(url, params=params)
            _LAST_CALL[host] = time.monotonic()
        except httpx.HTTPError as exc:
            raise DataSourceUnavailableError(f"{self.source} unreachable: {exc}") from exc
        if r.status_code == 404:
            payload = None
        elif r.status_code >= 400:
            raise DataSourceUnavailableError(f"{self.source} returned HTTP {r.status_code}")
        elif as_text:
            payload = r.text
        else:
            try:
                payload = r.json()
            except ValueError as exc:
                raise DataSourceUnavailableError(f"{self.source}: non-JSON response") from exc
        prov = {"source": self.source, "url": str(r.request.url), "params": params or {},
                "accessed": datetime.now(UTC).isoformat(), "http_status": r.status_code}
        if self.cache:
            path.write_text(json.dumps({"payload": payload, "provenance": prov}))
        return payload, {**prov, "from_cache": False}
