"""Reactome pathway context (Reactome ContentService).

For each UniProt accession, the lowest-level Reactome pathways containing it are retrieved
(``/data/mapping/UniProt/{acc}/pathways``). Shared pathways between the two drugs' targets
are reported as *context*: a shared pathway does not prove synergy or complementarity.
"""

from __future__ import annotations

import httpx

from combotrans.biology.http import CachedClient

BASE = "https://reactome.org/ContentService"


class ReactomeClient:
    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("reactome", transport, cache)
        self.provenance: list[dict] = []

    def pathways_for_uniprot(self, accession: str, species: str = "9606") -> list[dict]:
        payload, prov = self.http.get_json(
            f"{BASE}/data/mapping/UniProt/{accession}/pathways", {"species": species})
        self.provenance.append(prov)
        return [{"stId": p.get("stId"), "name": p.get("displayName"),
                 "is_in_disease": p.get("isInDisease")} for p in (payload or [])]


def pathway_overlap(pw_a: dict[str, list[dict]], pw_b: dict[str, list[dict]]) -> dict:
    """Given {accession: pathways} for drug A and B targets, summarise overlap."""
    ids_a = {p["stId"]: p["name"] for v in pw_a.values() for p in v}
    ids_b = {p["stId"]: p["name"] for v in pw_b.values() for p in v}
    shared = sorted(set(ids_a) & set(ids_b))
    union = set(ids_a) | set(ids_b)
    return {"n_pathways_a": len(ids_a), "n_pathways_b": len(ids_b),
            "shared": [{"stId": s, "name": ids_a[s]} for s in shared],
            "jaccard": len(shared) / len(union) if union else None,
            "interpretation": "Pathway overlap is descriptive context only; it neither "
                              "demonstrates nor predicts synergy."}
