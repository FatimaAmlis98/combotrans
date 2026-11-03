"""Cell-line identifier normalisation.

Cell-line names vary in punctuation and case between sources (``MCF-7`` / ``MCF7`` /
``mcf 7``). The normalisation key removes punctuation and case, which is standard practice
(e.g. CCLE "stripped cell line name"), but because distinct lines can collide after
stripping, any key that maps to more than one registered line is reported as **ambiguous**
and left unresolved rather than silently choosing one.
"""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from combotrans.core.enums import ModelType
from combotrans.core.models import CellLine

_NON_ALNUM = re.compile(r"[^0-9a-z]")


def cell_line_key(name: str) -> str:
    return _NON_ALNUM.sub("", str(name).casefold())


@dataclass
class CellLineMappingResult:
    original: str
    canonical: str | None
    status: str
    candidates: list[str] = field(default_factory=list)


class CellLineRegistry:
    def __init__(self, lines: Iterable[CellLine] = ()) -> None:
        self._lines: dict[str, CellLine] = {}
        self._index: dict[str, set[str]] = {}
        for c in lines:
            self.add(c)

    def add(self, line: CellLine) -> None:
        if line.canonical_name in self._lines:
            raise ValueError(f"Duplicate canonical cell line: {line.canonical_name}")
        self._lines[line.canonical_name] = line
        for k in {line.canonical_name, *line.synonyms, line.depmap_id or "",
                  line.cellosaurus_accession or ""}:
            if k:
                self._index.setdefault(cell_line_key(k), set()).add(line.canonical_name)

    @classmethod
    def from_csv(cls, path: str | Path) -> CellLineRegistry:
        df = pd.read_csv(path, dtype=str, keep_default_na=False)
        lines = []
        for row in df.to_dict("records"):
            lines.append(
                CellLine(
                    canonical_name=row["canonical_name"],
                    synonyms=[s.strip() for s in row.get("synonyms", "").split("|") if s.strip()],
                    depmap_id=row.get("depmap_id") or None,
                    cellosaurus_accession=row.get("cellosaurus_accession") or None,
                    tissue=row.get("tissue") or None,
                    cancer_type=row.get("cancer_type") or None,
                    model_type=ModelType(row.get("model_type") or "unknown"),
                    is_synthetic=str(row.get("is_synthetic", "")).lower() == "true",
                )
            )
        return cls(lines)

    def __len__(self) -> int:
        return len(self._lines)

    def get(self, name: str) -> CellLine:
        return self._lines[name]

    def all(self) -> list[CellLine]:
        return list(self._lines.values())

    def map(self, name: str) -> CellLineMappingResult:
        cands = sorted(self._index.get(cell_line_key(name), set()))
        if len(cands) == 1:
            return CellLineMappingResult(str(name), cands[0], "mapped", cands)
        if len(cands) > 1:
            return CellLineMappingResult(str(name), None, "ambiguous", cands)
        return CellLineMappingResult(str(name), None, "unmapped")

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame([c.model_dump() for c in self._lines.values()])


def map_cell_line_column(
    names: pd.Series, registry: CellLineRegistry | None
) -> tuple[pd.Series, pd.DataFrame]:
    rows, mapping = [], {}
    for name in pd.unique(names.dropna().astype(str)):
        if registry is None:
            mapping[name] = name.strip()
            rows.append(dict(original=name, canonical=name.strip(), status="no_registry",
                             candidates=""))
            continue
        res = registry.map(name)
        mapping[name] = res.canonical if res.status == "mapped" else (
            None if res.status == "ambiguous" else name.strip())
        rows.append(dict(original=name, canonical=mapping[name], status=res.status,
                         candidates="|".join(res.candidates)))
    out = names.astype("string").map(lambda x: mapping.get(x, x) if pd.notna(x) else x)
    return out, pd.DataFrame(rows, columns=["original", "canonical", "status", "candidates"])
