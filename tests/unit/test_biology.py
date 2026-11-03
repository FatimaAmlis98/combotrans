"""External API clients tested against recorded-shape mock responses (no network)."""

import json

import httpx
import pandas as pd
import pytest

from combotrans.biology.chembl import ChEMBLClient
from combotrans.biology.clinical_trials import ClinicalTrialsClient, clinical_evidence_level
from combotrans.biology.depmap import load_gene_effects
from combotrans.biology.molecular_context import build_context
from combotrans.biology.pathways import ReactomeClient, pathway_overlap
from combotrans.biology.targets import targets_from_chembl
from combotrans.core.enums import EvidenceLevel
from combotrans.core.exceptions import DataSourceUnavailableError


def transport(routes):
    def handler(req: httpx.Request):
        for key, payload in routes.items():
            if key in str(req.url):
                return httpx.Response(200, json=payload)
        return httpx.Response(404, json={})
    return httpx.MockTransport(handler)


CHEMBL = {
    "molecule.json": {"molecules": [{"molecule_chembl_id": "CHEMBL1", "pref_name": "DRUGX",
                                     "max_phase": 4, "molecule_properties": {"full_mwt": "400.5"},
                                     "molecule_hierarchy": {"parent_chembl_id": "CHEMBL1"}}]},
    "mechanism.json": {"mechanisms": [{"target_chembl_id": "CHEMBL203", "action_type": "INHIBITOR",
                                       "mechanism_of_action": "EGFR inhibitor",
                                       "mechanism_refs": [{"ref_url": "http://x"}]}]},
    "target/CHEMBL203.json": {"pref_name": "Epidermal growth factor receptor erbB1",
                              "target_type": "SINGLE PROTEIN",
                              "target_components": [{"accession": "P00533",
                                                     "target_component_synonyms": [
                                                         {"syn_type": "GENE_SYMBOL",
                                                          "component_synonym": "EGFR"}]}]},
}


def test_chembl_targets_with_provenance():
    c = ChEMBLClient(transport=transport(CHEMBL), cache=False)
    t, notes = targets_from_chembl("drugx", c)
    assert t.iloc[0]["gene_symbol"] == "EGFR" and t.iloc[0]["uniprot"] == "P00533"
    assert c.provenance and all("accessed" in p for p in c.provenance)
    assert c.find_molecule("drugx")["full_mwt"] == pytest.approx(400.5)


def test_chembl_ambiguity_not_resolved():
    amb = {"molecule.json": {"molecules": [
        {"molecule_chembl_id": "C1", "molecule_hierarchy": {"parent_chembl_id": "C1"}},
        {"molecule_chembl_id": "C2", "molecule_hierarchy": {"parent_chembl_id": "C2"}}]}}
    t, notes = targets_from_chembl("x", ChEMBLClient(transport=transport(amb), cache=False))
    assert t.empty and "ambiguous" in notes[0]


def test_unreachable_source_reported():
    def boom(req):
        raise httpx.ConnectError("down")
    c = ChEMBLClient(transport=httpx.MockTransport(boom), cache=False)
    with pytest.raises(DataSourceUnavailableError):
        c.find_molecule("x")


def test_reactome_and_overlap():
    r = ReactomeClient(transport=transport({"UniProt/P1/pathways": [
        {"stId": "R-1", "displayName": "A"}, {"stId": "R-2", "displayName": "B"}],
        "UniProt/P2/pathways": [{"stId": "R-2", "displayName": "B"}]}), cache=False)
    ov = pathway_overlap({"P1": r.pathways_for_uniprot("P1")}, {"P2": r.pathways_for_uniprot("P2")})
    assert [s["stId"] for s in ov["shared"]] == ["R-2"] and ov["jaccard"] == 0.5
    assert "neither demonstrates nor predicts synergy" in ov["interpretation"]


def test_clinical_trials_requires_both_drugs_and_never_outcome(tmp_path):
    payload = {"studies": [
        {"protocolSection": {"identificationModule": {"nctId": "NCT1", "briefTitle": "t"},
                             "designModule": {"phases": ["PHASE2"]},
                             "statusModule": {"overallStatus": "COMPLETED"},
                             "armsInterventionsModule": {"interventions": [
                                 {"name": "Alpha"}, {"name": "Beta"}]}}, "hasResults": True},
        {"protocolSection": {"identificationModule": {"nctId": "NCT2", "briefTitle": "t"},
                             "armsInterventionsModule": {"interventions": [{"name": "Alpha"}]}}}]}
    c = ClinicalTrialsClient(transport=transport({"clinicaltrials.gov": payload}), cache=False)
    trials = c.search_combination("alpha", "beta")
    assert [t.nct_id for t in trials] == ["NCT1"]
    level, notes = clinical_evidence_level(trials)
    assert level == EvidenceLevel.CLINICAL_TRIAL_REGISTERED
    assert any("manual review" in n for n in notes)


def test_depmap_and_context(tmp_path):
    ge = tmp_path / "CRISPRGeneEffect.csv"
    pd.DataFrame({"ModelID": ["ACH-1", "ACH-2"], "EGFR (1956)": [-0.9, -0.1],
                  "TP53 (7157)": [0.1, 0.2]}).to_csv(ge, index=False)
    md = tmp_path / "Model.csv"
    pd.DataFrame({"ModelID": ["ACH-1", "ACH-2"], "CellLineName": ["MCF-7", "HeLa"],
                  "StrippedCellLineName": ["MCF7", "HELA"]}).to_csv(md, index=False)
    long = load_gene_effects(ge, md, ["EGFR"], ["MCF7"])
    assert len(long) == 1 and bool(long.iloc[0]["is_dependency"])
    targets = pd.DataFrame([{"drug": "X", "gene_symbol": "EGFR", "uniprot": "P00533",
                             "action_type": "INHIBITOR", "source": "t", "source_id": "",
                             "is_synthetic": False}])
    ctx = build_context("X", "Y", "MCF7", targets, long)
    types = {s["type"] for s in ctx.statements}
    assert types == {"direct", "inferred"}
    assert "No target annotation available for Y." in ctx.notes
    json.dumps(ctx.to_dict())


def test_chembl_mechanism_via_parent_salt_form():
    routes = dict(CHEMBL)
    routes = {"molecule.json": CHEMBL["molecule.json"],
              "parent_molecule_chembl_id": CHEMBL["mechanism.json"],
              "mechanism.json": {"mechanisms": []},
              "target/CHEMBL203.json": CHEMBL["target/CHEMBL203.json"]}
    c = ChEMBLClient(transport=transport(routes), cache=False)
    t, notes = targets_from_chembl("drugx", c)
    assert t.iloc[0]["gene_symbol"] == "EGFR" and not notes


@pytest.mark.live
def test_live_chembl_lapatinib_targets_erbb2():
    t, _ = targets_from_chembl("lapatinib", ChEMBLClient(cache=False))
    assert "ERBB2" in "|".join(t["gene_symbol"])
