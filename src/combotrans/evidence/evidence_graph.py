"""Evidence provenance graph.

Directed graph connecting::

    Combination → Experiment → Dataset → Publication
                  Experiment → Cancer model (cell line) ; Experiment → Assay
                  Experiment → Result (efficacy / synergy summaries)
    Combination → Drug → PK evidence (each curated record, with citation)
    Combination → Clinical trial registration
    Combination → Assessment (dimension statuses) → Evidence gaps

Every node carries a ``kind`` and attributes; edges carry a ``relation``. Exported as
node-link JSON for the API and dashboard so the origin of every reported finding can be
traced.
"""

from __future__ import annotations

from typing import Any

import networkx as nx


def _add(g: nx.DiGraph, node: str, kind: str, **attrs: Any) -> str:
    if node not in g:
        g.add_node(node, kind=kind, **attrs)
    return node


def build_evidence_graph(
    combination_id: str,
    drug_a: str,
    drug_b: str,
    experiments: list[dict],
    efficacy_summary: dict | None = None,
    efficacy_experiments: list[str] | None = None,
    pk: dict[str, dict] | None = None,
    trials: list[dict] | None = None,
    assessment: dict | None = None,
    normal_comparisons: list[dict] | None = None,
) -> nx.DiGraph:
    g = nx.DiGraph()
    c = _add(g, f"combination:{combination_id}", "combination", drug_a=drug_a, drug_b=drug_b)
    for d in (drug_a, drug_b):
        _add(g, f"drug:{d}", "drug", name=d)
        g.add_edge(c, f"drug:{d}", relation="has_component")
    for e in experiments:
        en = _add(g, f"experiment:{e['experiment_id']}", "experiment",
                  schedule=e.get("schedule"), duration_h=e.get("duration_h"),
                  effect_bliss=e.get("effect"), is_synthetic=e.get("is_synthetic", False))
        g.add_edge(c, en, relation="tested_in")
        ds = _add(g, f"dataset:{e['dataset_id']}", "dataset", dataset_id=e["dataset_id"])
        g.add_edge(en, ds, relation="from_dataset")
        if e.get("parent_dataset"):
            pd_ = _add(g, f"dataset:{e['parent_dataset']}", "dataset",
                       dataset_id=e["parent_dataset"])
            g.add_edge(ds, pd_, relation="derived_from")
        if e.get("publication"):
            pub = _add(g, f"publication:{e['publication']}", "publication")
            g.add_edge(en, pub, relation="reported_in")
        cl = _add(g, f"model:{e['cell_line']}", "cancer_model", tissue=e.get("tissue"))
        g.add_edge(en, cl, relation="in_model")
        if e.get("assay"):
            a = _add(g, f"assay:{e['assay']}", "assay")
            g.add_edge(en, a, relation="measured_by")
        if e.get("unit_id"):
            u = _add(g, f"evidence_unit:{e['unit_id']}", "independent_evidence_unit")
            g.add_edge(en, u, relation="member_of")
    if efficacy_summary is not None:
        r = _add(g, f"result:efficacy:{combination_id}", "result", **{
            k: (v.get("mean") if isinstance(v, dict) else v)
            for k, v in efficacy_summary.items() if isinstance(v, dict)})
        for eid in efficacy_experiments or []:
            n = f"experiment:{eid}"
            if n in g:
                g.add_edge(n, r, relation="produced")
    for comp in normal_comparisons or []:
        nm = _add(g, f"model:{comp['normal_cell_line']}", "normal_model")
        g.add_edge(c, nm, relation="selectivity_compared_in", status=comp.get("status"))
    for drug, s in (pk or {}).items():
        for rec in s.get("records", []):
            n = _add(g, f"pk:{rec['record_id']}", "pk_evidence", parameter=rec["parameter"],
                     reported=rec["reported"], citation=rec["citation"],
                     is_synthetic=rec.get("is_synthetic", False))
            g.add_edge(f"drug:{drug}", n, relation="has_pk_evidence")
    for t in trials or []:
        n = _add(g, f"trial:{t['nct_id']}", "clinical_trial_registration",
                 status=t.get("overall_status"), phases=",".join(t.get("phases", [])),
                 has_results=t.get("has_results"))
        g.add_edge(c, n, relation="registered_in")
    if assessment is not None:
        a = _add(g, f"assessment:{combination_id}", "assessment",
                 category=assessment.get("category"))
        g.add_edge(c, a, relation="assessed_as")
        for k, dim in assessment.get("dimensions", {}).items():
            dn = _add(g, f"dimension:{combination_id}:{k}", "dimension", status=dim["status"],
                      direction=dim["direction"])
            g.add_edge(a, dn, relation="has_dimension")
            for rec in dim.get("supporting_records", []):
                if f"experiment:{rec}" in g:
                    g.add_edge(dn, f"experiment:{rec}", relation="supported_by")
        for i, gap in enumerate(assessment.get("gaps", [])):
            gn = _add(g, f"gap:{combination_id}:{i}", "evidence_gap",
                      category=gap["category"], recommendation=gap.get("recommendation", ""))
            g.add_edge(a, gn, relation="has_gap")
    return g


def graph_to_json(g: nx.DiGraph) -> dict:
    return nx.node_link_data(g, edges="edges")


def trace(g: nx.DiGraph, node: str) -> list[list[str]]:
    """All simple paths from the combination node to ``node`` (provenance trace)."""
    roots = [n for n, d in g.nodes(data=True) if d.get("kind") == "combination"]
    paths = []
    for r in roots:
        paths += [p for p in nx.all_simple_paths(g, r, node, cutoff=6)]
    return paths
