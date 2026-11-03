"""End-to-end: raw upload → harmonisation → QC → efficacy → evidence integration → report,
plus API and CLI workflows on the synthetic demonstration dataset."""

import json
import zipfile
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from typer.testing import CliRunner

from combotrans.cli import app as cli_app
from combotrans.core.enums import TranslationalCategory
from combotrans.database.repositories import list_datasets, load_measurements, save_dataset
from combotrans.ingestion.generic_upload import import_file
from combotrans.quality.data_quality import run_quality
from combotrans.reporting.report_generator import generate_report
from combotrans.workflow import Workspace, assess_combination
from tests.conftest import hill, make_block

EXPECTED = {
    ("DEMO-01", "DEMO-02"): TranslationalCategory.STRONG,
    ("DEMO-03", "DEMO-04"): TranslationalCategory.LIMITED_OR_CONFLICTING,
    ("DEMO-05", "DEMO-06"): TranslationalCategory.PROMISING_INCOMPLETE,
    ("DEMO-07", "DEMO-08"): TranslationalCategory.LIMITED_OR_CONFLICTING,
    ("DEMO-09", "DEMO-10"): TranslationalCategory.UNCLASSIFIED,
    ("DEMO-11", "DEMO-12"): TranslationalCategory.PROMISING_INCOMPLETE,
}


@pytest.fixture(scope="module")
def demo():
    return Workspace.load_demo()


@pytest.mark.parametrize("pair,expected", list(EXPECTED.items()))
def test_demo_scenarios(demo, pair, expected):
    r = assess_combination(demo, *pair, n_resamples=30)
    a = r.assessment
    assert a.category == expected
    assert a.contains_synthetic_data
    assert "not a treatment recommendation" in a.interpretation
    gaps = {g.category.value for g in a.gaps}
    if pair == ("DEMO-05", "DEMO-06"):
        assert "missing_normal_cell" in gaps
    if pair == ("DEMO-11", "DEMO-12"):
        assert "missing_pk" in gaps
    if pair == ("DEMO-03", "DEMO-04"):
        assert "exposure_incompatibility" in gaps
    if pair == ("DEMO-07", "DEMO-08"):
        assert "conflicting_evidence" in gaps
    if pair == ("DEMO-01", "DEMO-02"):
        assert not gaps
    for g in a.gaps:
        assert g.recommendation and g.description


def test_raw_upload_to_report(tmp_path):
    df = make_block(lambda x, y: float(hill(x, 0.3, 1) + hill(y, 0.3, 1) -
                                       hill(x, 0.3, 1) * hill(y, 0.3, 1)), n_bio=2, noise=0.01)
    up = df.rename(columns={"conc_a_um": "conc_a", "conc_b_um": "conc_b",
                            "inhibition": "response"})
    up["conc_a"] = up["conc_a"] * 1000  # nM
    up["conc_b"] = up["conc_b"] * 1000
    up["conc_unit"] = "nM"
    up = up[["study_id", "cell_line", "model_type", "drug_a", "drug_b", "conc_a", "conc_b",
             "conc_unit", "response", "response_type", "schedule", "duration_h", "assay",
             "bio_replicate", "plate", "batch", "control_type"]]
    p = tmp_path / "experiment.csv"
    up.to_csv(p, index=False)
    res = import_file(p, "exp1")
    assert res.harmonization.n_rejected == 0
    save_dataset(res.manifest, res.harmonization.data)
    assert list_datasets()[0]["dataset_id"] == "exp1"
    assert len(load_measurements(["exp1"])) == len(df)
    ws = Workspace.load()
    assert run_quality(ws.data).n_records == len(df)
    r = assess_combination(ws, "DrugA", "DrugB", n_resamples=20)
    assert r.assessment.dimensions["exposure"].status == "insufficient_pk_evidence"
    assert r.assessment.dimensions["selectivity"].status == "insufficient_evidence"
    out = generate_report(r)
    assert set(out["paths"]) == {"json", "csv", "pdf"}
    bundle = json.loads(Path(out["paths"]["json"]).read_text())
    assert bundle["report_metadata"]["datasets"] == ["exp1"]
    assert "exp1" in bundle["report_metadata"]["dataset_manifests"]
    assert "dimensions.csv" in zipfile.ZipFile(out["paths"]["csv"]).namelist()
    assert Path(out["paths"]["pdf"]).read_bytes()[:4] == b"%PDF"


def test_api_workflow():
    from combotrans.api.main import app
    from combotrans.api.state import invalidate
    invalidate()
    c = TestClient(app)
    assert c.get("/api/v1/health").json()["status"] == "ok"
    r = c.post("/api/v1/analysis/translational",
               json={"combination": "DEMO-05+DEMO-06", "source": "demo", "n_resamples": 0})
    assert r.status_code == 200
    assert r.json()["assessment"]["category"] == "promising_but_incomplete_evidence"
    r = c.post("/api/v1/analysis/exposure", json={"combination": "DEMO-11+DEMO-12",
                                                  "source": "demo", "n_resamples": 0})
    assert r.json()["status"] == "insufficient_pk_evidence"
    q = c.post("/api/v1/analysis/quality", json={"source": "demo"})
    assert q.status_code == 200 and q.json()["warnings"]
    rep = c.post("/api/v1/reports", json={"combination": "DEMO-01+DEMO-02", "source": "demo",
                                          "n_resamples": 0}).json()
    assert c.get(f"/api/v1/reports/{rep['report_id']}").status_code == 200
    d = c.get(f"/api/v1/reports/{rep['report_id']}/download", params={"format": "json"})
    assert d.status_code == 200
    assert c.get("/api/v1/reports/nope").status_code == 404
    g = c.get("/api/v1/provenance/DEMO-07+DEMO-08", params={"source": "demo"}).json()
    kinds = {n["kind"] for n in g["graph"]["nodes"]}
    assert {"combination", "experiment", "dataset", "assessment", "evidence_gap"} <= kinds
    up = c.post("/api/v1/datasets/upload", files={"file": ("x.exe", b"abc")},
                data={"dataset_id": "x"})
    assert up.status_code == 415
    up = c.post("/api/v1/datasets/upload", files={"file": ("x.csv", b"a,b\n1,2\n")},
                data={"dataset_id": "../etc"})
    assert up.status_code == 422


def test_cli_workflow():
    runner = CliRunner()
    assert runner.invoke(cli_app, ["init"]).exit_code == 0
    r = runner.invoke(cli_app, ["translational", "assess", "-c", "DEMO-09+DEMO-10", "--demo",
                                "--n-resamples", "0"])
    assert r.exit_code == 0, r.output
    assert "unclassified" in r.output
    r = runner.invoke(cli_app, ["exposure", "assess", "-c", "DEMO-03+DEMO-04", "--demo"])
    assert "suggests_incompatibility" in r.output
    r = runner.invoke(cli_app, ["datasets", "download", "drugcomb"])
    assert r.exit_code == 2  # manual source: reported, never faked
    r = runner.invoke(cli_app, ["report", "generate", "-c", "DEMO-01+DEMO-02", "--demo",
                                "--formats", "json", "--n-resamples", "0"])
    assert r.exit_code == 0 and "json:" in r.output
