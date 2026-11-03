"""ChEMBL integration (EMBL-EBI REST API, https://www.ebi.ac.uk/chembl/api/data/).

Retrieves, with provenance:

* molecule lookup by preferred name or synonym → ChEMBL ID, max phase, molecular weight;
* mechanisms of action → target ChEMBL IDs, action type, mechanism references;
* target components → UniProt accessions and gene symbols.

These are curated drug–target annotations, not evidence that the combination interacts.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import httpx

from combotrans.biology.http import CachedClient

BASE = "https://www.ebi.ac.uk/chembl/api/data"


@dataclass
class TargetAnnotation:
    target_chembl_id: str
    target_name: str | None
    target_type: str | None
    action_type: str | None
    mechanism_of_action: str | None
    uniprot_accessions: list[str] = field(default_factory=list)
    gene_symbols: list[str] = field(default_factory=list)
    references: list[str] = field(default_factory=list)


class ChEMBLClient:
    def __init__(self, transport: httpx.BaseTransport | None = None, cache: bool = True):
        self.http = CachedClient("chembl", transport, cache)
        self.provenance: list[dict] = []

    def _get(self, path: str, params: dict | None = None):
        payload, prov = self.http.get_json(f"{BASE}/{path}", params)
        self.provenance.append(prov)
        return payload

    def find_molecule(self, name: str) -> dict | None:
        p = self._get("molecule.json", {"pref_name__iexact": name, "limit": 5})
        mols = (p or {}).get("molecules", [])
        if not mols:
            p = self._get("molecule.json", {"molecule_synonyms__molecule_synonym__iexact": name,
                                            "limit": 5})
            mols = (p or {}).get("molecules", [])
        if not mols:
            return None
        if len(mols) > 1:
            parents = {m.get("molecule_hierarchy", {}).get("parent_chembl_id") or
                       m["molecule_chembl_id"] for m in mols}
            if len(parents) > 1:
                return {"ambiguous": True, "candidates": [m["molecule_chembl_id"] for m in mols]}
        m = mols[0]
        props = m.get("molecule_properties") or {}
        return {"ambiguous": False, "chembl_id": m["molecule_chembl_id"],
                "pref_name": m.get("pref_name"), "max_phase": m.get("max_phase"),
                "full_mwt": float(props["full_mwt"]) if props.get("full_mwt") else None,
                "parent_chembl_id": (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")}

    def mechanisms(self, chembl_id: str) -> list[TargetAnnotation]:
        p = self._get("mechanism.json", {"molecule_chembl_id": chembl_id, "limit": 100})
        mechs = (p or {}).get("mechanisms", [])
        if not mechs:
            # mechanisms are often recorded on a salt form whose parent is this molecule
            p = self._get("mechanism.json", {"parent_molecule_chembl_id": chembl_id,
                                             "limit": 100})
            mechs = (p or {}).get("mechanisms", [])
        out = []
        seen: set[tuple] = set()
        for mech in mechs:
            key = (mech.get("target_chembl_id"), mech.get("action_type"))
            if key in seen:
                continue
            seen.add(key)
            tid = mech.get("target_chembl_id")
            if not tid:
                continue
            t = self._get(f"target/{tid}.json") or {}
            acc, genes = [], []
            for comp in t.get("target_components", []) or []:
                if comp.get("accession"):
                    acc.append(comp["accession"])
                for syn in comp.get("target_component_synonyms", []) or []:
                    if syn.get("syn_type") == "GENE_SYMBOL":
                        genes.append(syn["component_synonym"])
            out.append(TargetAnnotation(
                target_chembl_id=tid, target_name=t.get("pref_name"),
                target_type=t.get("target_type"), action_type=mech.get("action_type"),
                mechanism_of_action=mech.get("mechanism_of_action"),
                uniprot_accessions=sorted(set(acc)), gene_symbols=sorted(set(genes)),
                references=[r.get("ref_url") or r.get("ref_id") for r in
                            mech.get("mechanism_refs", []) or []]))
        return out
