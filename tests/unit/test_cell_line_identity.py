"""Cell-line identity (Cellosaurus, mocked), DepMap matching by RRID, identifier cleaning."""

from __future__ import annotations

import httpx
import pandas as pd
import pytest

from combotrans.biology.cellosaurus import CellosaurusClient, resolve_cell_lines
from combotrans.biology.depmap import depmap_coverage, load_gene_effects, match_models
from combotrans.harmonization.pipeline import harmonize
from combotrans.harmonization.text import clean_identifier, clean_identifiers


def entry(acc, ident, *syn, species="Homo sapiens (Human)"):
    return {"accession-list": [{"type": "primary", "value": acc}],
            "name-list": [{"type": "identifier", "value": ident},
                          *({"type": "synonym", "value": s} for s in syn)],
            "species-list": [{"label": species}]}


# shaped like api.cellosaurus.org responses: fuzzy search hits, exact entry not first
SEARCH = {
    "OVCAR-3": [entry("CVCL_F5ZQ", "OVCAR-3-CopGFP"),
                entry("CVCL_0465", "OVCAR-3", "NIH:OVCAR-3", "OVCAR3")],
    "HL-60(TB)": [entry("CVCL_A794", "HL-60(TB)", "HL-60 (TB)")],
    "PC-3": [entry("CVCL_0035", "PC-3", "PC3"), entry("CVCL_4011", "PC-3 [JCRB]", "PC-3")],
    "MDA-MB-435": [entry("CVCL_0417", "MDA-MB-435", "MDA-MB435")],
    "MDA-MB-231": [entry("CVCL_0062", "MDA-MB-231", "MDA-231")],
    "MDA-MB-231/ATCC": [],
    "SR": [entry("CVCL_1711", "SR", "SR-786"), entry("CVCL_A5LB", "SR-01", species="Mus musculus")],
    "Mouse line": [entry("CVCL_X000", "Mouse line", species="Mus musculus (Mouse)")],
}
PROBLEM = {"CVCL_0417": "Contaminated. Shown to be a M14 derivative."}


def cellosaurus_transport():
    def handler(req: httpx.Request):
        if req.url.path == "/search/cell-line":
            name = req.url.params["q"].split('"')[1]
            return httpx.Response(200, json={"Cellosaurus": {"cell-line-list": SEARCH.get(name, [])}})
        acc = req.url.path.rsplit("/", 1)[-1]
        cc = ([{"category": "Problematic cell line", "value": PROBLEM[acc]}]
              if acc in PROBLEM else [])
        return httpx.Response(200, json={"Cellosaurus": {"cell-line-list": [{"comment-list": cc}]}})
    return httpx.MockTransport(handler)


@pytest.fixture
def client():
    return CellosaurusClient(cellosaurus_transport(), cache=False)


def test_exact_matches_only_and_sublines_kept_apart(client):
    r = resolve_cell_lines(["OVCAR-3", "HL-60(TB)", "SR", "Mouse line"], client).set_index("name")
    assert r.loc["OVCAR-3", "accession"] == "CVCL_0465"  # fuzzy hit CVCL_F5ZQ ignored
    assert r.loc["OVCAR-3", "cellosaurus_name"] == "OVCAR-3"
    assert r.loc["HL-60(TB)", "accession"] == "CVCL_A794"  # not HL-60's CVCL_0002
    assert r.loc["SR", "accession"] == "CVCL_1711"  # mouse SR-01 excluded
    assert r.loc["Mouse line", "status"] == "not_found"  # human entries only


def test_ambiguous_problematic_and_atcc_suffix(client):
    r = resolve_cell_lines(["PC-3", "MDA-MB-435", "MDA-MB-231/ATCC"], client).set_index("name")
    assert r.loc["PC-3", "status"] == "ambiguous" and pd.isna(r.loc["PC-3", "accession"])
    assert r.loc["PC-3", "candidates"] == "CVCL_0035|CVCL_4011"
    assert bool(r.loc["MDA-MB-435", "problematic"]) and "M14" in r.loc["MDA-MB-435", "problem_note"]
    assert r.loc["MDA-MB-231/ATCC", "accession"] == "CVCL_0062"
    assert "/ATCC" in r.loc["MDA-MB-231/ATCC", "note"]


def test_unreachable_cellosaurus_is_reported():
    down = httpx.MockTransport(lambda req: httpx.Response(503))
    r = resolve_cell_lines(["OVCAR-3"], CellosaurusClient(down, cache=False))
    assert r.iloc[0]["status"] == "unavailable"


@pytest.fixture
def depmap_files(tmp_path):
    ge = tmp_path / "CRISPRGeneEffect.csv"  # real 24Q4 layout: unnamed id column
    pd.DataFrame({"Unnamed: 0": ["ACH-1", "ACH-2", "ACH-3"], "EGFR (1956)": [-0.9, -0.1, -0.6],
                  "MTOR (2475)": [-1.2, -1.0, -1.1]}).to_csv(ge, index=False)
    md = tmp_path / "Model.csv"
    pd.DataFrame({"ModelID": ["ACH-1", "ACH-2", "ACH-3", "ACH-4"],
                  "CellLineName": ["NIH:OVCAR-3", "786-O", "HL-60", "A-498"],
                  "StrippedCellLineName": ["NIHOVCAR3", "786O", "HL60", "A498"],
                  "RRID": ["CVCL_0465", "CVCL_1051", "CVCL_0002", "CVCL_1056"],
                  "OncotreeLineage": ["Ovary", "Kidney", "Myeloid", "Kidney"]}).to_csv(md, index=False)
    return ge, md


def test_depmap_rrid_matching_and_coverage(depmap_files):
    ge, md = depmap_files
    ids = pd.DataFrame({"name": ["OVCAR-3", "786-0", "HL-60(TB)", "A498"],
                        "status": ["resolved"] * 4,
                        "accession": ["CVCL_0465", "CVCL_1051", "CVCL_A794", "CVCL_1056"],
                        "problematic": [False] * 4, "problem_note": [""] * 4})
    names = ["OVCAR-3", "786-0", "HL-60(TB)", "A498"]
    by_name = match_models(names, md)  # by name alone only A498 matches
    assert by_name["cell_line"].tolist() == ["A498"]
    m = match_models(names, md, ids)
    assert dict(zip(m.cell_line, m.depmap_id, strict=True)) == {
        "OVCAR-3": "ACH-1", "786-0": "ACH-2", "A498": "ACH-4"}  # HL-60(TB) not merged
    long = load_gene_effects(ge, md, ["EGFR"], names, ids)
    assert set(long.cell_line) == {"OVCAR-3", "786-0"} and set(long.match_method) == {"rrid"}
    cov = depmap_coverage(names, ge, md, ids).set_index("cell_line")["status"].to_dict()
    assert cov == {"OVCAR-3": "crispr_available", "786-0": "crispr_available",
                   "HL-60(TB)": "not_in_depmap", "A498": "in_depmap_no_crispr"}


def test_depmap_keeps_every_input_name_for_one_model(depmap_files):
    ge, md = depmap_files
    long = load_gene_effects(ge, md, ["EGFR", "MTOR"], ["786O", "786 o"])
    assert sorted(set(long.cell_line)) == ["786 o", "786O"] and len(long) == 4


def test_identifier_cleaning():
    assert clean_identifier("SF-539\x1a") == "SF-539"
    assert clean_identifier("﻿MCF7​ ") == "MCF7"
    s, n = clean_identifiers(pd.Series(["SF-539", "SF-539\x1a", None]))
    assert s.tolist()[:2] == ["SF-539", "SF-539"] and pd.isna(s.iloc[2]) and n == 1


def test_harmonize_merges_names_with_invisible_characters():
    raw = pd.DataFrame({"study_id": "s", "cell_line": ["SF-539", "SF-539\x1a"],
                        "drug_a": ["A", "A​"], "drug_b": "B", "conc_a": 1.0, "conc_b": 1.0,
                        "conc_unit": "uM", "response": 50.0, "response_type": "inhibition_percent",
                        "model_type": "cancer"})
    res = harmonize(raw, "t")
    assert set(res.data["cell_line"]) == {"SF-539"} and set(res.data["drug_a"]) == {"A"}
    assert "SF-539\x1a" in set(res.data["cell_line_original"])  # raw kept for provenance
    step = next(s for s in res.steps if s.step == "identifier_cleaning")
    assert step.parameters["values_with_invisible_characters"]["cell_line"] == 1


def test_depmap_import_cli(depmap_files, tmp_path, monkeypatch):
    import json

    from typer.testing import CliRunner

    from combotrans.cli import app
    ge, md = depmap_files
    monkeypatch.setenv("COMBOTRANS_DATA_DIR", str(tmp_path / "data"))
    r = CliRunner().invoke(app, ["biology", "depmap-import", "--gene-effect", str(ge),
                                 "--model", str(md), "--release", "test release",
                                 "--genes", "EGFR", "--cell-lines", "786O,A498",
                                 "--no-cellosaurus"])
    assert r.exit_code == 0, r.output
    ref = tmp_path / "data" / "reference"
    long = pd.read_csv(ref / "gene_effects.csv")
    assert long["cell_line"].tolist() == ["786O"] and long["gene"].tolist() == ["EGFR"]
    cov = pd.read_csv(ref / "depmap_coverage.csv").set_index("cell_line")["status"]
    assert cov.to_dict() == {"786O": "crispr_available", "A498": "in_depmap_no_crispr"}
    prov = json.loads((ref / "gene_effects_provenance.json").read_text())
    assert prov["release"] == "test release" and len(prov["files"]["Model.csv"]) == 64
    assert not (ref / "cell_line_identity.csv").exists()


def test_context_warns_about_problematic_cell_lines():
    from combotrans.biology.molecular_context import build_context
    ident = pd.DataFrame({"name": ["MDA-MB-435"], "accession": ["CVCL_0417"],
                          "problematic": ["True"],
                          "problem_note": ["Contaminated. Shown to be a M14 derivative."]})
    targets = pd.DataFrame(columns=["drug", "gene_symbol", "uniprot", "action_type", "source",
                                    "source_id", "is_synthetic"])
    ctx = build_context("A", "B", "MDA-MB-435", targets, cell_line_identity=ident)
    assert any("CVCL_0417" in n and "M14" in n for n in ctx.notes)
    assert not any("Cellosaurus" in n for n in
                   build_context("A", "B", "MCF7", targets, cell_line_identity=ident).notes)
