"""Drug identifier normalisation.

Rules (scientific integrity):

* Names are matched only by **exact** equality after a conservative normalisation
  (case-folding, whitespace/hyphen collapsing). There is **no fuzzy matching**: two drugs are
  never merged because their names look similar.
* A name that maps to more than one canonical drug is reported as ambiguous and not resolved.
* Salt forms are separate entries that point to their parent compound; whether a salt is
  merged with its parent for analysis is an explicit, recorded decision.
* The original source identifier is always preserved alongside the canonical one.
"""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from combotrans.core.exceptions import AmbiguousMappingError
from combotrans.core.models import Drug

_SPACE = re.compile(r"[\s_\-]+")


def normalize_name(name: str) -> str:
    """Conservative key: casefold, strip, collapse whitespace/underscores/hyphens to one space."""
    return _SPACE.sub(" ", str(name).strip().casefold()).strip()


@dataclass
class DrugMappingResult:
    original: str
    canonical: str | None
    status: str  # "mapped" | "unmapped" | "ambiguous"
    candidates: list[str] = field(default_factory=list)
    matched_on: str | None = None


class DrugRegistry:
    """In-memory registry of canonical drugs and their synonyms/identifiers."""

    def __init__(self, drugs: Iterable[Drug] = ()) -> None:
        self._drugs: dict[str, Drug] = {}
        self._index: dict[str, set[str]] = {}
        for d in drugs:
            self.add(d)

    # -- construction -----------------------------------------------------------------
    def add(self, drug: Drug) -> None:
        if drug.canonical_name in self._drugs:
            raise ValueError(f"Duplicate canonical drug: {drug.canonical_name}")
        self._drugs[drug.canonical_name] = drug
        keys = {drug.canonical_name, *drug.synonyms}
        for ident in (drug.chembl_id, drug.drugbank_id, drug.inchikey, drug.nsc_id):
            if ident:
                keys.add(str(ident))
        if drug.pubchem_cid is not None:
            keys.add(f"CID{drug.pubchem_cid}")
        for k in keys:
            self._index.setdefault(normalize_name(k), set()).add(drug.canonical_name)

    @classmethod
    def from_csv(cls, path: str | Path) -> DrugRegistry:
        df = pd.read_csv(path, dtype=str, keep_default_na=False)
        drugs = []
        for row in df.to_dict("records"):
            syn = [s.strip() for s in row.get("synonyms", "").split("|") if s.strip()]
            mw = row.get("molecular_weight") or None
            cid = row.get("pubchem_cid") or None
            drugs.append(
                Drug(
                    canonical_name=row["canonical_name"],
                    synonyms=syn,
                    chembl_id=row.get("chembl_id") or None,
                    pubchem_cid=int(cid) if cid else None,
                    drugbank_id=row.get("drugbank_id") or None,
                    nsc_id=row.get("nsc_id") or None,
                    salt_form=row.get("salt_form") or None,
                    parent_canonical_name=row.get("parent_canonical_name") or None,
                    inchikey=row.get("inchikey") or None,
                    molecular_weight=float(mw) if mw else None,
                    molecular_weight_source=row.get("molecular_weight_source") or None,
                    is_synthetic=str(row.get("is_synthetic", "")).lower() == "true",
                )
            )
        return cls(drugs)

    # -- lookup -----------------------------------------------------------------------
    def __contains__(self, name: str) -> bool:
        return name in self._drugs

    def __len__(self) -> int:
        return len(self._drugs)

    def get(self, canonical_name: str) -> Drug:
        return self._drugs[canonical_name]

    def all(self) -> list[Drug]:
        return list(self._drugs.values())

    def map(self, name: str) -> DrugMappingResult:
        if name is None or str(name).strip() == "":
            return DrugMappingResult(original=str(name), canonical=None, status="unmapped")
        cands = sorted(self._index.get(normalize_name(name), set()))
        if len(cands) == 1:
            return DrugMappingResult(str(name), cands[0], "mapped", cands, matched_on="exact_key")
        if len(cands) > 1:
            return DrugMappingResult(str(name), None, "ambiguous", cands)
        return DrugMappingResult(str(name), None, "unmapped")

    def resolve(self, name: str) -> str:
        """Return the canonical name or raise if ambiguous; unmapped names raise KeyError."""
        res = self.map(name)
        if res.status == "ambiguous":
            raise AmbiguousMappingError(f"{name!r} matches several drugs: {res.candidates}")
        if res.status == "unmapped":
            raise KeyError(name)
        assert res.canonical is not None
        return res.canonical

    def parent_of(self, canonical_name: str) -> str:
        d = self._drugs[canonical_name]
        return d.parent_canonical_name or d.canonical_name

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame([d.model_dump() for d in self._drugs.values()])


def map_drug_column(
    names: pd.Series, registry: DrugRegistry | None, allow_unmapped: bool = True
) -> tuple[pd.Series, pd.DataFrame]:
    """Map a column of source drug names to canonical names.

    Returns the canonical series and a mapping report (one row per distinct source name).
    Unmapped names keep their original string (flagged in the report) when
    ``allow_unmapped`` is True; ambiguous names are always set to NA and reported.
    """
    report_rows = []
    mapping: dict[str, str | None] = {}
    for name in pd.unique(names.dropna().astype(str)):
        if name == "":
            mapping[name] = ""
            continue
        if registry is None:
            mapping[name] = name.strip()
            report_rows.append(dict(original=name, canonical=name.strip(), status="no_registry"))
            continue
        res = registry.map(name)
        if res.status == "mapped":
            mapping[name] = res.canonical
        elif res.status == "ambiguous":
            mapping[name] = None
        else:
            mapping[name] = name.strip() if allow_unmapped else None
        report_rows.append(
            dict(original=name, canonical=mapping[name], status=res.status,
                 candidates="|".join(res.candidates))
        )
    out = names.astype("string").map(lambda x: mapping.get(x, x) if pd.notna(x) else x)
    return out, pd.DataFrame(report_rows, columns=["original", "canonical", "status", "candidates"])
