"""PK review package (mocked openFDA and PubChem)."""

import httpx
import pandas as pd

from combotrans.ingestion.pharmacokinetics import parse_pk_table
from combotrans.pharmacokinetics.label_curation import OpenFDALabels
from combotrans.pharmacokinetics.review_package import build_review_package, pubchem_properties

TEXT = ("Absorption: After a single 100 mg dose, C max was 0.5 mcg/mL. At the dose of 500 mg "
        "once daily, steady-state values of C max were 1.20 mcg/mL (0.80 to 1.90 mcg/mL) and AUC "
        "were 15.5 mcg.h/mL. Distribution: Drugzy is highly bound (greater than 98%) to albumin. "
        "Steady state is reached within 5 days. Elimination: The terminal half-life was 12.5 "
        "hours.")


def _fda():
    return OpenFDALabels(transport=httpx.MockTransport(lambda r: httpx.Response(200, json={
        "results": [{"set_id": "S1", "effective_time": "20250101", "pharmacokinetics": [TEXT],
                     "openfda": {"manufacturer_name": ["M"]}}]})), cache=False)


def _pubchem(n_matches=1):
    props = [{"CID": 1 + i, "MolecularWeight": "400.5", "InChIKey": "K"} for i in range(n_matches)]
    return httpx.MockTransport(lambda r: httpx.Response(200, json={"PropertyTable":
                                                                    {"Properties": props}}))


def test_draft_selection_rules(tmp_path):
    res = build_review_package(["drugzy"], tmp_path, _fda(), _pubchem())
    pk = pd.read_csv(tmp_path / "pk_curated_DRAFT.csv").set_index("parameter")
    assert res["n_draft_rows"] == 4
    assert pk.loc["cmax_total", "value"] == 1.2  # steady state preferred, CI bounds excluded
    assert pk.loc["auc_total", "value"] == 15.5
    assert pk.loc["half_life", "value"] == 12.5  # hours + "terminal"; "5 days" not chosen
    assert pk.loc["protein_binding_percent", "value"] == 98
    assert "greater than" in pk.loc["protein_binding_percent", "notes"]
    assert (pk["curation_status"] == "draft_unreviewed").all()
    assert pk["source_citation"].str.contains("set ID S1").all()
    assert "DRAFT" in (tmp_path / "REVIEW.md").read_text()


def test_draft_rows_parse_as_pk_records_once_reviewed(tmp_path):
    build_review_package(["drugzy"], tmp_path, _fda(), _pubchem())
    df = pd.read_csv(tmp_path / "pk_curated_DRAFT.csv", dtype=str).drop(columns="curation_status")
    recs, rejected = parse_pk_table(df)
    assert len(recs) == 4 and rejected.empty


def test_pubchem_ambiguity_flagged():
    p = pubchem_properties("x", _pubchem(n_matches=2))
    assert p["molecular_weight"] == 400.5 and p["review_flag"]


def test_clearance_sentence_not_taken_as_binding():
    from combotrans.pharmacokinetics.label_curation import extract_candidates
    from combotrans.pharmacokinetics.review_package import select_draft
    meta = {"drug": "d", "set_id": "S", "effective_time": "", "manufacturer": "", "label_url": ""}
    text = ("Clearance was larger (43%) for the protein-bound formulation. In vitro, between "
            "89 to 98% of drug is bound to serum proteins.")
    c = pd.DataFrame([x.__dict__ for x in extract_candidates(text, meta, "pk")])
    assert "protein_binding_percent" not in select_draft(c)  # 43% excluded; 98% is a range end
