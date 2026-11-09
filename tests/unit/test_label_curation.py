"""PK label curation aid: extraction on synthetic label text (mocked openFDA)."""

import httpx
import pandas as pd
import pytest
from typer.testing import CliRunner

from combotrans.cli import app as cli_app
from combotrans.pharmacokinetics.label_curation import (
    OpenFDALabels,
    extract_candidates,
    label_candidates,
)

TEXT = ("12.3 Pharmacokinetics Absorption: At the dose of 500 mg once daily, steady-state "
        "geometric mean values of C max were 1.20 mcg/mL (0.80 to 1.90 mcg/mL) and AUC were "
        "15.5 mcg.h/mL. Distribution: Drugzy is highly bound (greater than 98%) to albumin. "
        "Elimination: The terminal half-life was 12.5 hours; steady state is reached within "
        "5 days.")
META = {"drug": "drugzy", "set_id": "S1", "effective_time": "20250101", "manufacturer": "M",
        "label_url": "u"}


def test_extraction_flags_and_values():
    c = pd.DataFrame([x.__dict__ for x in extract_candidates(TEXT, META, "pharmacokinetics")])
    cmax = c[c.parameter_guess == "cmax_total"]
    main = cmax[cmax.context_flag == ""]
    assert list(main.value) == [1.2] and main.iloc[0].unit == "mcg/mL"
    assert (cmax[cmax.value == 1.9].context_flag.str.contains("parentheses")).all()
    auc = c[c.parameter_guess == "auc_total"]
    assert list(auc.value) == [15.5] and auc.iloc[0].steady_state_hint
    pb = c[c.parameter_guess == "protein_binding_percent"].iloc[0]
    assert pb.value == 98 and pb.qualifier == "greater than"
    hl = c[c.parameter_guess == "half_life"]
    assert set(hl.value) == {12.5, 5.0}  # 5 days is a look-alike: why review is mandatory
    assert (c.status == "needs_review").all()
    assert "500 mg once daily" in c.iloc[0].dose_hint


def _client(payload):
    return OpenFDALabels(transport=httpx.MockTransport(
        lambda req: httpx.Response(200, json=payload)), cache=False)


def test_label_candidates_with_provenance_and_fallback():
    payload = {"results": [
        {"set_id": "S1", "effective_time": "20250101", "pharmacokinetics": [TEXT],
         "openfda": {"manufacturer_name": ["M"]}},
        {"set_id": "S2", "effective_time": "20240101",
         "clinical_pharmacology": ["Cmax was 2.0 ng/mL after a 10 mg dose."],
         "openfda": {"manufacturer_name": ["N"]}},
        {"set_id": "S3", "openfda": {}}]}
    df, notes = label_candidates("drugzy", _client(payload))
    assert set(df.set_id) == {"S1", "S2"}
    assert df.label_url.str.contains("dailymed").all()
    assert any("S3" in n for n in notes)


def test_no_label():
    df, notes = label_candidates("nothing", _client({"results": []}))
    assert df.empty and "No FDA label" in notes[0]


def test_cli_writes_review_file_not_pk_table(tmp_path, monkeypatch):
    import combotrans.pharmacokinetics.label_curation as lc
    monkeypatch.setattr(lc, "OpenFDALabels", lambda: _client(
        {"results": [{"set_id": "S1", "pharmacokinetics": [TEXT], "openfda": {}}]}))
    out = tmp_path / "cand.csv"
    r = CliRunner().invoke(cli_app, ["pk", "label-candidates", "--drug", "drugzy", "--out",
                                     str(out)])
    assert r.exit_code == 0, r.output
    assert out.exists() and "needs_review" in r.output
    assert not (tmp_path / "pk_curated.csv").exists()


@pytest.mark.live
def test_live_lapatinib_label():
    df, _ = label_candidates("lapatinib", max_labels=1)
    hit = df[(df.parameter_guess == "cmax_total") & (df.value == 2.43)]
    assert not hit.empty and hit.iloc[0].context_flag == ""


def test_unicode_dots_spreads_and_ranges():
    text = ("At steady state, multiple 400-mg doses resulted in a mean AUC and C max of "
            "6.0±2.0 µM∙hr, 1.2±0.53 µM, respectively. The steady-state C max and AUC were "
            "2260 ng/mL and 18000 ng∙h/mL. The elimination half-life ranged from 40 to 193 hours.")
    c = pd.DataFrame([x.__dict__ for x in extract_candidates(text, META, "pharmacokinetics")])
    clean = c[c.context_flag == ""]
    cmax = set(clean[clean.parameter_guess == "cmax_total"].value)
    auc = set(clean[clean.parameter_guess == "auc_total"].value)
    assert cmax == {1.2, 2260.0} and auc == {6.0, 18000.0}
    assert c[(c.value == 1.2)].qualifier.iloc[0] == "± 0.53"
    hl = c[c.parameter_guess == "half_life"]
    # "40" has no unit attached, so only 193 is a candidate, and it is flagged as a range end
    assert set(hl.value) == {193.0} and hl.context_flag.str.contains("range").all()


def test_rate_limit_is_a_note_not_a_crash():
    client = OpenFDALabels(transport=httpx.MockTransport(
        lambda req: httpx.Response(429, json={"error": {"code": "OVER_RATE_LIMIT"}})), cache=False)
    df, notes = label_candidates("drugzy", client)
    assert df.empty and "not evidence of absence" in notes[0]
