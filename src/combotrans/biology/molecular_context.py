"""Biological context assembly for a combination in a cell line.

Every item is labelled with its evidence type:

* ``direct`` — curated drug-target annotation (ChEMBL mechanism / curated table) or a
  measured value for this cell line (DepMap gene effect);
* ``inferred`` — derived associations (shared pathways, target dependency → possible
  relevance).

The interpretation text is deliberately conservative: shared pathways do not prove synergy,
target overlap does not prove complementarity, dependency does not prove response, and
molecular associations do not establish mechanism.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from combotrans.biology.pathways import ReactomeClient, pathway_overlap
from combotrans.core.exceptions import DataSourceUnavailableError

INTERPRETATION_CAVEATS = [
    "Shared pathways do not prove synergy.",
    "Target overlap does not prove complementary activity.",
    "Gene dependency does not prove drug response or clinical benefit.",
    "Molecular associations do not establish a causal mechanism.",
]


@dataclass
class BiologicalContext:
    drug_a: str
    drug_b: str
    cell_line: str
    targets: list[dict]
    dependencies: list[dict]
    pathways: dict[str, Any]
    statements: list[dict]
    available: dict[str, bool]
    notes: list[str] = field(default_factory=list)
    provenance: list[dict] = field(default_factory=list)
    caveats: list[str] = field(default_factory=lambda: list(INTERPRETATION_CAVEATS))

    def to_dict(self) -> dict:
        return self.__dict__.copy()


def build_context(
    drug_a: str,
    drug_b: str,
    cell_line: str,
    targets: pd.DataFrame,
    gene_effects: pd.DataFrame | None = None,
    reactome: ReactomeClient | None = None,
    pathway_table: pd.DataFrame | None = None,
    cell_line_identity: pd.DataFrame | None = None,
) -> BiologicalContext:
    """Assemble context. ``pathway_table`` (columns uniprot, stId, name) can replace online
    Reactome queries for offline use."""
    t = targets[targets["drug"].isin([drug_a, drug_b])].copy()
    notes: list[str] = []
    statements: list[dict] = []
    for _, r in t.iterrows():
        statements.append(dict(type="direct", text=f"{r['drug']} targets {r['gene_symbol'] or r['uniprot']}"
                               f" ({r['action_type'] or 'action unspecified'}; {r['source']})."))
    for d in (drug_a, drug_b):
        if t[t["drug"] == d].empty:
            notes.append(f"No target annotation available for {d}.")
    if cell_line_identity is not None and not cell_line_identity.empty:
        hit = cell_line_identity[(cell_line_identity["name"] == cell_line) &
                                 cell_line_identity["problematic"].astype(str).str.lower()
                                 .isin({"true", "1"})]
        for _, r in hit.iterrows():
            notes.append(f"Cellosaurus flags {cell_line} ({r['accession']}) as a problematic "
                         f"cell line: {r['problem_note']} Results in this line may not "
                         "represent the stated tissue of origin.")
    deps: list[dict] = []
    if gene_effects is not None and not gene_effects.empty and not t.empty:
        genes = {g.upper() for x in t["gene_symbol"] for g in str(x).split("|")} - {""}
        sub = gene_effects[(gene_effects["cell_line"] == cell_line) &
                           (gene_effects["gene"].str.upper().isin(genes))]
        deps = sub.to_dict("records")
        for r in deps:
            statements.append(dict(type="direct", text=f"DepMap gene effect of {r['gene']} in "
                                   f"{cell_line}: {r['gene_effect']:.2f}"
                                   f"{' (dependency)' if r['is_dependency'] else ''}."))
            if r["is_dependency"]:
                statements.append(dict(type="inferred", text=f"{cell_line} depends on {r['gene']}"
                                       " (a drug target); this may be relevant to sensitivity "
                                       "but does not prove drug response."))
    elif gene_effects is None:
        notes.append("DepMap gene-effect data not loaded.")

    pw: dict[str, Any] = {}
    prov: list[dict] = []
    accs = {d: [a for x in t.loc[t["drug"] == d, "uniprot"] for a in str(x).split("|") if a]
            for d in (drug_a, drug_b)}
    if pathway_table is not None and not pathway_table.empty:
        def lookup(acc):
            g = pathway_table[pathway_table["uniprot"] == acc]
            return [{"stId": s, "name": n} for s, n in zip(g["stId"], g["name"], strict=True)]
        pa = {a: lookup(a) for a in accs[drug_a]}
        pb = {a: lookup(a) for a in accs[drug_b]}
        pw = pathway_overlap(pa, pb)
    elif reactome is not None and (accs[drug_a] or accs[drug_b]):
        try:
            pa = {a: reactome.pathways_for_uniprot(a) for a in accs[drug_a]}
            pb = {a: reactome.pathways_for_uniprot(a) for a in accs[drug_b]}
            pw = pathway_overlap(pa, pb)
            prov += reactome.provenance
        except DataSourceUnavailableError as exc:
            notes.append(f"Reactome unavailable: {exc}")
    else:
        notes.append("Pathway context not retrieved (offline and no pathway table).")
    if pw.get("shared"):
        statements.append(dict(type="inferred", text=f"Targets of {drug_a} and {drug_b} share "
                               f"{len(pw['shared'])} Reactome pathway(s); this is descriptive "
                               "context, not evidence of synergy."))
    return BiologicalContext(
        drug_a, drug_b, cell_line, t.to_dict("records"), deps, pw, statements,
        available={"targets": not t.empty, "dependency": bool(deps),
                   "pathways": bool(pw)}, notes=notes, provenance=prov)
