"""Build the unit reference the breadth metric needs (validation protocol Addendum I).

Breadth has two unit levels and each needs an annotation that ``drugcombs_scored.csv`` does
not carry:

* **ALMANAC, panel level** — the NCI-60 ``PANEL`` of each cell line. Addendum I records that
  the scored file does not carry this column; the ALMANAC source file supplies it, and this
  script reads it from there rather than from any hand-written list. The two files label the
  same lines slightly differently (``A549`` / ``A549/ATCC``), so labels are joined on
  :func:`~combotrans.harmonization.cell_line_normalization.cell_line_key` with the same
  ``/ATCC`` stock-suffix rule the Cellosaurus resolver already uses.

* **O'Neil, cell-line level** — the tissue of origin of each of the 39 lines, needed only for
  the ``min_tested_tissues`` gate and for the distinct-tissue count that Addendum I requires
  beside every cell-line-level fraction. Resolved through Cellosaurus, the repository's
  authority for cell-line identity, so every row carries an accession and a retrieval date.
  Lines Cellosaurus marks as problematic are flagged, not silently merged or dropped.

The output is one row per (screen, label) with its unit, tissue, source and retrieval date:

    uv run python scripts/build_breadth_reference.py \
        --scored drugcombs_scored.csv \
        --almanac data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv \
        --out data/reference/breadth_units.csv

Nothing in this script computes, reads or depends on a synergy value: it reads the ``ID``,
``Cell line`` columns of the scored file and the ``PANEL``/``CELLNAME`` columns of the
ALMANAC file, and no score column is loaded.
"""

from __future__ import annotations

import argparse
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

from combotrans.biology.cellosaurus import CellosaurusClient
from combotrans.core.provenance import sha256_file
from combotrans.harmonization.cell_line_normalization import cell_line_key

# Addendum F's contiguous ID ranges of drugcombs_scored.csv, as scripts/run_h3.py uses them.
ONEIL_IDS = (1, 92_208)
ALMANAC_IDS = (132_369, 443_972)
ATCC_SUFFIX = "/ATCC"

ALMANAC_PUBLICATION = ("Holbeck SL et al. Cancer Res 2017;77(13):3564-3576. "
                       "doi:10.1158/0008-5472.CAN-17-0489")
ONEIL_PUBLICATION = ("O'Neil J et al. Mol Cancer Ther 2016;15(6):1155-1162. "
                     "doi:10.1158/1535-7163.MCT-15-0843")

#: Cellosaurus reports a disease (NCIt) and a derived-from site; the tissue used by the
#: ``min_tested_tissues`` gate is the site, falling back to the disease when no site is
#: recorded. Both are written to the file so a reader can check the call.
FIELDS = "ac,id,di,derived-from-site,sx,ag"


def _key(name: str) -> str:
    """Normalisation key, with the NCI '/ATCC' stock suffix removed (as in cellosaurus.py)."""
    n = str(name)
    if n.upper().endswith(ATCC_SUFFIX):
        n = n[: -len(ATCC_SUFFIX)]
    return cell_line_key(n)


def scored_labels(scored: str) -> dict[str, list[str]]:
    """The distinct cell-line labels of each screen, from identifier columns only."""
    d = pd.read_csv(scored, usecols=["ID", "Cell line"])
    out = {}
    for name, (lo, hi) in {"oneil": ONEIL_IDS, "almanac": ALMANAC_IDS}.items():
        sub = d.loc[(d["ID"] >= lo) & (d["ID"] <= hi), "Cell line"]
        out[name] = sorted(sub.astype(str).unique())
    return out


def almanac_panels(path: str, chunksize: int = 1_000_000) -> dict[str, set[str]]:
    """``cell_line_key`` -> set of ``PANEL`` values in the ALMANAC source file."""
    panels: dict[str, set[str]] = {}
    for chunk in pd.read_csv(path, usecols=["PANEL", "CELLNAME"], chunksize=chunksize):
        for panel, cell in chunk.drop_duplicates().itertuples(index=False):
            if pd.isna(panel) or pd.isna(cell):
                continue
            # The 2017 file carries one row whose CELLNAME ends in a stray EOF byte.
            panels.setdefault(_key(str(cell).strip("\x1a")), set()).add(str(panel))
    return panels


def almanac_rows(labels: list[str], panels: dict[str, set[str]], source_id: str,
                 retrieved_on: str) -> list[dict]:
    rows = []
    for label in labels:
        hit = sorted(panels.get(_key(label), ()))
        rows.append({
            "screen": "almanac", "unit_type": "panel", "cell_line_label": label,
            "unit": hit[0] if len(hit) == 1 else "",
            "tissue": hit[0] if len(hit) == 1 else "",
            "status": "mapped" if len(hit) == 1 else (
                "ambiguous" if hit else "unmapped"),
            "candidates": "|".join(hit) if len(hit) != 1 else "",
            "accession": "", "cellosaurus_name": "", "problematic": "",
            "problem_note": "", "derived_from_site": "",
            "source": "NCI-ALMANAC ComboDrugGrowth_Nov2017.csv PANEL column",
            "source_id": source_id, "publication": ALMANAC_PUBLICATION,
            "retrieved_on": retrieved_on,
        })
    return rows


def oneil_rows(labels: list[str], retrieved_on: str,
               client: CellosaurusClient | None = None,
               panels: dict[str, set[str]] | None = None) -> list[dict]:
    """One row per O'Neil cell line.

    Cellosaurus is the primary source. Nine of the 39 lines are also NCI-60 lines, so the
    verified ALMANAC source file gives their panel independently; that is used as the
    fallback when Cellosaurus is unreachable, and the row records which source supplied the
    value. A line with neither is written with an empty ``tissue`` and a status saying so:
    the run script then reports the pair's distinct-tissue count as a **lower bound**, and
    never silently treats an unannotated line as a tissue of its own or as no tissue.
    """
    client = client or CellosaurusClient()
    panels = panels or {}
    rows = []
    for label in labels:
        ident = client.resolve(label)
        tissue, site, note = "", "", ""
        if ident.status == "resolved" and ident.accession:
            tissue, site, note = _tissue(client, ident.accession)
        source = f"Cellosaurus ({note})" if note else "Cellosaurus"
        if not tissue:
            hit = sorted(panels.get(_key(label), ()))
            if len(hit) == 1:
                tissue, source = hit[0], (
                    "NCI-ALMANAC ComboDrugGrowth_Nov2017.csv PANEL column "
                    "(this O'Neil line is also an NCI-60 line)")
        rows.append({
            "screen": "oneil", "unit_type": "cell_line", "cell_line_label": label,
            "unit": label, "tissue": tissue,
            "status": ident.status if tissue else (
                "tissue_not_found" if ident.status == "resolved" else ident.status),
            "candidates": ident.candidates,
            "accession": ident.accession or "",
            "cellosaurus_name": ident.cellosaurus_name or "",
            "problematic": str(bool(ident.problematic)).lower(),
            "problem_note": ident.problem_note,
            "derived_from_site": site,
            "source": source if tissue else "",
            "source_id": ident.accession or "", "publication": ONEIL_PUBLICATION,
            "retrieved_on": retrieved_on,
        })
    return rows


def _tissue(client: CellosaurusClient, accession: str) -> tuple[str, str, str]:
    """The NCIt **disease** term, plus the derived-from site for the reader.

    The disease, not the site: Cellosaurus records where the sample was *taken*, which for a
    metastatic line is not the tumour's tissue (NCI-H460 is a lung cancer taken from a
    pleural effusion, SW-620 a colon cancer taken from a lymph node). The distinct-"tissue"
    gate of Addendum I is about lineage, so the disease term is the closer reading, and the
    site is written to its own column rather than used.

    Returns ``(disease, site, field_note)``.
    """
    payload, _ = client.http.get_json(
        f"https://api.cellosaurus.org/cell-line/{accession}",
        params={"fields": FIELDS, "format": "json"})
    entries = ((payload or {}).get("Cellosaurus") or {}).get("cell-line-list", [])
    disease, site = "", ""
    for e in entries:
        for d in e.get("disease-list") or []:
            label = d.get("label") or d.get("value") or ""
            if label and not disease:
                disease = str(label)
        for s in e.get("derived-from-site-list") or []:
            label = s.get("site", s) if isinstance(s, dict) else s
            if isinstance(label, dict):
                label = label.get("value", "")
            if label and not site:
                site = str(label).replace("\n", " ").strip()
    note = "disease (NCIt)" if disease else ""
    return disease, site, note


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scored", required=True, help="drugcombs_scored.csv")
    ap.add_argument("--almanac", required=True,
                    help="ComboDrugGrowth_Nov2017.csv (PANEL column)")
    ap.add_argument("--out", default="data/reference/breadth_units.csv")
    a = ap.parse_args()

    retrieved_on = datetime.now(UTC).date().isoformat()
    labels = scored_labels(a.scored)
    panels = almanac_panels(a.almanac)
    rows = almanac_rows(labels["almanac"], panels, sha256_file(a.almanac), retrieved_on)
    rows += oneil_rows(labels["oneil"], retrieved_on, panels=panels)

    df = pd.DataFrame(rows)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)

    for screen, g in df.groupby("screen"):
        bad = g[g["status"] != ("mapped" if screen == "almanac" else "resolved")]
        print(f"{screen}: {len(g)} labels, {len(g) - len(bad)} resolved, {len(bad)} not")
        for row in bad.to_dict("records"):
            print(f"  ! {row['cell_line_label']}: {row['status']} {row['candidates']}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
