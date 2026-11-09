"""PK review package: draft PK rows and molecular weights for a human curator.

Builds, for a list of drugs:

* ``pk_curated_DRAFT.csv`` — at most one draft row per drug × parameter (Cmax, AUC,
  half-life, protein binding), chosen from openFDA label candidates by explicit rules, in the
  ``pk_curated.csv`` column layout plus ``curation_status = draft_unreviewed`` and the exact
  source sentence;
* ``drugs_DRAFT.csv`` — PubChem molecular weights (needed to convert mass units), flagged when
  the name maps to several compounds;
* ``REVIEW.md`` — a checklist for the curator.

**ComboTrans never reads the draft files.** Only ``data/reference/pk_curated.csv`` and
``drugs.csv`` are loaded, so nothing here affects an analysis until a curator has checked each
row against the label (population, regimen, fed/fasted state, parent vs salt form) and copied
it across.

Selection rules (per drug and parameter, in label order):
* Cmax / AUC: candidates not inside parentheses; prefer ``steady_state_hint``; then the first.
* half-life: not inside parentheses and unit in hours; prefer sentences mentioning
  "terminal" or "elimination"; then the first.
* protein binding: first candidate with a % unit that is not a range endpoint or ± spread
  (labels often state binding in parentheses, e.g. "highly bound (>99%)"; the qualifier is kept
  in notes).

"Unflagged" means not inside parentheses, not a range endpoint ("40 to 193 hours"), not a
spread after "±", and (for Cmax/AUC) not from a special-population sentence (paediatric,
hepatic or renal impairment). Body-surface dosing (mg/m²) is standard adult dosing for
cytotoxics and is not flagged. When every candidate for a parameter is flagged, no draft row is written
for it and the curator works from the candidate list.
"""

from __future__ import annotations

from datetime import date
from pathlib import Path

import httpx
import pandas as pd

from combotrans.biology.http import CachedClient
from combotrans.core.exceptions import DataSourceUnavailableError
from combotrans.ingestion.pharmacokinetics import PK_COLUMNS
from combotrans.pharmacokinetics.label_curation import OpenFDALabels, label_candidates

PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/property/"
           "MolecularWeight,InChIKey/JSON")
PARAMS = ("cmax_total", "auc_total", "half_life", "protein_binding_percent")


def pubchem_properties(name: str, transport: httpx.BaseTransport | None = None) -> dict:
    client = CachedClient("pubchem", transport)
    try:
        payload, prov = client.get_json(PUBCHEM.format(name))
    except DataSourceUnavailableError as exc:
        return {"drug": name, "error": str(exc)}
    props = (payload or {}).get("PropertyTable", {}).get("Properties", [])
    if not props:
        return {"drug": name, "error": "not found in PubChem"}
    p = props[0]
    return {"drug": name, "pubchem_cid": p.get("CID"),
            "molecular_weight": float(p["MolecularWeight"]) if p.get("MolecularWeight") else None,
            "inchikey": p.get("InChIKey"), "n_pubchem_matches": len(props),
            "molecular_weight_source": f"PubChem CID {p.get('CID')} (accessed {date.today()})",
            "review_flag": "several PubChem compounds match this name" if len(props) > 1 else ""}


def select_draft(cands: pd.DataFrame) -> dict[str, pd.Series]:
    out: dict[str, pd.Series] = {}
    clean = cands[cands["context_flag"] == ""]
    for param in ("cmax_total", "auc_total"):
        c = clean[clean["parameter_guess"] == param]
        if len(c):
            ss = c[c["steady_state_hint"]]
            out[param] = (ss if len(ss) else c).iloc[0]
    hl = clean[(clean["parameter_guess"] == "half_life") &
               clean["unit"].str.lower().str.startswith("h")]
    if len(hl):
        pref = hl[hl["sentence"].str.contains("terminal|elimination", case=False)]
        out["half_life"] = (pref if len(pref) else hl).iloc[0]
    # labels often state binding in parentheses ("highly bound (>99%)"), so for this parameter
    # only range endpoints and ± spreads disqualify a candidate
    pb = cands[(cands["parameter_guess"] == "protein_binding_percent") & (cands["unit"] == "%") &
               ~cands["context_flag"].str.contains("range endpoint|spread|clearance", regex=True)]
    if len(pb):
        out["protein_binding_percent"] = pb.iloc[0]
    return out


def draft_rows(drug: str, cands: pd.DataFrame) -> list[dict]:
    rows = []
    for param, c in select_draft(cands).items():
        unit = "%" if param == "protein_binding_percent" else c["unit"]
        note = f"DRAFT - UNREVIEWED. Source sentence: {c['sentence']}"
        if c["qualifier"]:
            note += f" | qualifier: {c['qualifier']}"
        rows.append({
            "record_id": f"DRAFT-{drug.upper()}-{param}", "drug": drug, "parameter": param,
            "value": c["value"], "unit": unit, "dose": c["dose_hint"], "route": "",
            "regimen": "steady state (per sentence)" if c["steady_state_hint"] else "",
            "dosing_interval_h": "", "steady_state": "true" if c["steady_state_hint"] else "",
            "population": "", "n_subjects": "", "variability_cv_percent": "",
            "matrix": "plasma", "active_metabolite": "", "source_type": "fda_label",
            "source_citation": (f"FDA label, {c['manufacturer'] or 'manufacturer not stated'}, "
                                f"set ID {c['set_id']}, effective {c['effective_time']}, "
                                f"section {c['section']}"),
            "source_url": c["label_url"], "accessed": str(date.today()), "is_synthetic": "false",
            "notes": note, "curation_status": "draft_unreviewed"})
    return rows


REVIEW_TEMPLATE = """# PK review package — DRAFT, UNREVIEWED

Generated {today} by `combotrans pk review-package`. **ComboTrans does not read these files.**

For each row in `pk_curated_DRAFT.csv`:

1. Open the `source_url` and find the sentence quoted in `notes`.
2. Check the value is the point estimate (not a CI bound, fold change or fed-state value).
3. Fill `population`, `route`, `dosing_interval_h` and `regimen` from the label.
4. Confirm the parameter refers to the parent drug, not a metabolite or salt, and to the
   formulation relevant to the experiments (e.g. albumin-bound vs conventional paclitaxel).
5. Delete `curation_status` and the "DRAFT" note, then copy the row to
   `data/reference/pk_curated.csv`.

For `drugs_DRAFT.csv`: confirm the PubChem compound is the parent drug the label values refer
to (rows flagged `review_flag` match several compounds), then copy into
`data/reference/drugs.csv`.

| Drug | Draft rows | Parameters missing | Notes |
|---|---|---|---|
{rows}
"""


def build_review_package(drugs: list[str], outdir: str | Path,
                         client: OpenFDALabels | None = None,
                         pubchem_transport: httpx.BaseTransport | None = None,
                         max_labels: int = 3) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows, mws, table = [], [], []
    for d in drugs:
        cands, notes = label_candidates(d, client, max_labels=max_labels)
        r = draft_rows(d, cands) if len(cands) else []
        rows += r
        mws.append(pubchem_properties(d, pubchem_transport))
        got = {x["parameter"] for x in r}
        table.append(f"| {d} | {len(r)} | {', '.join(p for p in PARAMS if p not in got) or '-'} "
                     f"| {'; '.join(n for n in notes if 'candidate values' not in n) or '-'} |")
    pk = pd.DataFrame(rows, columns=[*PK_COLUMNS, "curation_status"])
    pk.to_csv(out / "pk_curated_DRAFT.csv", index=False)
    pd.DataFrame(mws).to_csv(out / "drugs_DRAFT.csv", index=False)
    (out / "REVIEW.md").write_text(REVIEW_TEMPLATE.format(today=date.today(),
                                                          rows="\n".join(table)))
    return {"n_drugs": len(drugs), "n_draft_rows": len(pk), "outdir": str(out)}
