"""Experiment independence detection.

Two experiments are treated as **not independent** (linked) when any of the following holds:

* ``same_study`` — same dataset and study identifier (one screen; replicates or different
  cell lines within one study are not independent *studies*);
* ``derived_from`` — a record whose ``parent_dataset`` is another dataset (e.g. DrugCombDB
  re-distributing NCI-ALMANAC) is linked to ONE source experiment of that parent: the one
  with identical measurements, otherwise the first with the same cell line, schedule and
  duration (linking to all would wrongly merge independent parent studies);
* ``shared_parent`` — both derive from the same upstream dataset under the same condition;
* ``identical_measurements`` — identical measurement fingerprint (re-published copy);
* ``same_publication`` — same publication identifier (multiple analyses of one experiment).

Connected components of the resulting graph are *independent evidence units*. Only units —
never raw experiments or technical replicates — count toward independent replication.
"""

from __future__ import annotations

from itertools import combinations

import networkx as nx
import pandas as pd


def _nonblank(x) -> bool:
    return isinstance(x, str) and x.strip() not in ("", "nan")


def independence_graph(exps: pd.DataFrame) -> nx.Graph:
    g = nx.Graph()
    recs = exps.to_dict("records")
    for r in recs:
        g.add_node(r["experiment_id"], **{k: v for k, v in r.items() if k != "experiment_id"})
    for e1, e2 in combinations(recs, 2):
        reasons = []
        if e1["dataset_id"] == e2["dataset_id"] and e1["study_id"] == e2["study_id"]:
            reasons.append("same_study")
        p1, p2 = e1.get("parent_dataset", ""), e2.get("parent_dataset", "")
        if _nonblank(p1) and p1 == p2 and _same_condition(e1, e2):
            reasons.append("shared_parent")
        if e1["fingerprint"] == e2["fingerprint"]:
            reasons.append("identical_measurements")
        if _nonblank(e1.get("publication")) and e1.get("publication") == e2.get("publication"):
            reasons.append("same_publication")
        if reasons:
            g.add_edge(e1["experiment_id"], e2["experiment_id"], reasons=reasons)
    # derived records: link each to ONE source experiment in the parent dataset (identical
    # measurements preferred, otherwise same cell line / schedule / duration). Linking to a
    # single source avoids transitively merging independent studies of the parent dataset.
    for e in recs:
        parent = e.get("parent_dataset", "")
        if not _nonblank(parent):
            continue
        cands = [c for c in recs if c["dataset_id"] == parent and _same_condition(e, c)]
        exact = [c for c in cands if c["fingerprint"] == e["fingerprint"]]
        src = (exact or sorted(cands, key=lambda c: c["experiment_id"]))[:1]
        for c in src:
            why = "derived_from (identical measurements)" if exact else \
                "derived_from (matched on cell line, schedule and duration)"
            if g.has_edge(e["experiment_id"], c["experiment_id"]):
                g.edges[e["experiment_id"], c["experiment_id"]]["reasons"].append(why)
            else:
                g.add_edge(e["experiment_id"], c["experiment_id"], reasons=[why])
    return g


def _same_condition(e1: dict, e2: dict) -> bool:
    d1, d2 = e1.get("duration_h"), e2.get("duration_h")
    same_dur = (pd.isna(d1) and pd.isna(d2)) or (not pd.isna(d1) and not pd.isna(d2)
                                                 and abs(float(d1) - float(d2)) < 1e-6)
    return e1["cell_line"] == e2["cell_line"] and e1["schedule"] == e2["schedule"] and same_dur


def independent_units(exps: pd.DataFrame) -> tuple[pd.DataFrame, nx.Graph]:
    """Return (experiments with a ``unit_id`` column, independence graph)."""
    if exps.empty:
        return exps.assign(unit_id=pd.Series(dtype=str)), nx.Graph()
    g = independence_graph(exps)
    unit_of = {}
    for k, comp in enumerate(sorted(nx.connected_components(g), key=lambda c: sorted(c)[0])):
        for e in comp:
            unit_of[e] = f"U{k + 1}"
    out = exps.copy()
    out["unit_id"] = out["experiment_id"].map(unit_of)
    return out, g


def independence_edges(g: nx.Graph) -> list[dict]:
    return [dict(experiment_1=u, experiment_2=v, reasons=d["reasons"])
            for u, v, d in g.edges(data=True)]
