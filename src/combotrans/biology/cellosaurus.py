"""Cell-line identity via Cellosaurus (SIB, https://api.cellosaurus.org/).

Resolves a cell-line name to its Cellosaurus accession (the RRID, e.g. ``CVCL_0465``) so that
data sources using different names for the same line can be joined safely, e.g. NCI-60
``OVCAR-3`` and DepMap ``NIH:OVCAR-3``.

Rules (conservative by design):

* only an **exact** match of the name to an entry's identifier or synonym counts, compared
  with :func:`cell_line_key` (case and punctuation ignored); the search API's fuzzy hits are
  discarded;
* human entries only;
* exactly one matching accession → ``resolved``; several → ``ambiguous`` (left unresolved);
  none → ``not_found``. Sublines have their own accessions in Cellosaurus (HL-60(TB) is
  ``CVCL_A794``, not HL-60 ``CVCL_0002``), so they are never merged with the parent line.

Lines that Cellosaurus marks as *problematic* (misidentified or contaminated, e.g.
MDA-MB-435, a melanoma M14 derivative) are flagged with the note, for reporting.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import httpx
import pandas as pd

from combotrans.biology.http import CachedClient
from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.harmonization.cell_line_normalization import cell_line_key

BASE = "https://api.cellosaurus.org"
# The search is fuzzy and ranks derivatives first: the exact MCF-7 entry is hit 606 of 632
# for "MCF7". All hits are therefore fetched (identifier fields only, so responses are small).
MAX_HITS = 5000
ATCC_SUFFIX = "/ATCC"


@dataclass
class CellLineIdentity:
    name: str
    status: str  # resolved | ambiguous | not_found | unavailable
    accession: str | None = None
    cellosaurus_name: str | None = None
    candidates: str = ""
    problematic: bool = False
    problem_note: str = ""
    note: str = ""


def _names(entry: dict) -> list[str]:
    return [n["value"] for n in entry.get("name-list", [])]


def _identifier(entry: dict) -> str:
    ids = [n["value"] for n in entry.get("name-list", []) if n.get("type") == "identifier"]
    return (ids or _names(entry))[0]


def _accession(entry: dict) -> str:
    acc = entry.get("accession-list", [])
    prim = [a["value"] for a in acc if a.get("type") == "primary"]
    return (prim or [a["value"] for a in acc])[0]


def _is_human(entry: dict) -> bool:
    return any("Homo sapiens" in str(s.get("label", "")) for s in entry.get("species-list", []))


class CellosaurusClient:
    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("cellosaurus", transport, cache)

    def _search(self, name: str) -> list[dict]:
        q = name.replace('"', " ")
        payload, _ = self.http.get_json(f"{BASE}/search/cell-line", params={
            "q": f'id:"{q}" OR sy:"{q}"', "fields": "ac,id,sy,ox", "format": "json",
            "rows": str(MAX_HITS)})
        return ((payload or {}).get("Cellosaurus") or {}).get("cell-line-list", [])

    def _problem(self, accession: str) -> str:
        payload, _ = self.http.get_json(f"{BASE}/cell-line/{accession}",
                                        params={"fields": "cc", "format": "json"})
        entries = ((payload or {}).get("Cellosaurus") or {}).get("cell-line-list", [])
        for e in entries:
            for c in e.get("comment-list", []):
                if c.get("category") == "Problematic cell line":
                    return str(c.get("value", ""))
        return ""

    def resolve(self, name: str) -> CellLineIdentity:
        ident = self._resolve_exact(name)
        if ident.status == "not_found" and name.upper().endswith(ATCC_SUFFIX):
            # NCI-60 marks the ATCC stock with a "/ATCC" suffix (A549/ATCC, MDA-MB-231/ATCC)
            retry = self._resolve_exact(name[: -len(ATCC_SUFFIX)])
            if retry.status == "resolved":
                retry.name = name
                retry.note = "resolved after removing the NCI '/ATCC' stock suffix"
                return retry
        return ident

    def _resolve_exact(self, name: str) -> CellLineIdentity:
        key = cell_line_key(name)
        try:
            raw = self._search(name)
            hits = [e for e in raw if _is_human(e)
                    and key in {cell_line_key(n) for n in _names(e)}]
        except DataSourceUnavailableError:
            return CellLineIdentity(name, "unavailable")
        accs = sorted({_accession(e) for e in hits})
        if not accs and len(raw) >= MAX_HITS:
            return CellLineIdentity(name, "unavailable", candidates="too many search hits")
        if not accs:
            return CellLineIdentity(name, "not_found")
        if len(accs) > 1:
            return CellLineIdentity(name, "ambiguous", candidates="|".join(accs))
        entry = next(e for e in hits if _accession(e) == accs[0])
        note = self._problem(accs[0])
        return CellLineIdentity(name, "resolved", accs[0], _identifier(entry),
                                problematic=bool(note), problem_note=note)


def resolve_cell_lines(names: list[str], client: CellosaurusClient | None = None
                       ) -> pd.DataFrame:
    """One row per distinct name: name, status, accession, cellosaurus_name, candidates,
    problematic, problem_note, note."""
    client = client or CellosaurusClient()
    rows = [asdict(client.resolve(n)) for n in dict.fromkeys(names)]
    return pd.DataFrame(rows, columns=list(CellLineIdentity.__dataclass_fields__))
