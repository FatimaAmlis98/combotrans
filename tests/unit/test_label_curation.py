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
    from combotrans.pharmacokinetics.label_curation import DailyMedLabels
    dm = DailyMedLabels(transport=httpx.MockTransport(
        lambda req: httpx.Response(200, json={"data": []})), cache=False)
    df, notes = label_candidates("nothing", _client({"results": []}), dailymed=dm)
    assert df.empty and "No FDA label" in notes[-1] and "DailyMed" in notes[-1]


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


SPL = """<?xml version="1.0" encoding="UTF-8"?>
<document xmlns="urn:hl7-org:v3"><effectiveTime value="20261029"/>
<component><structuredBody><component><section>
<code code="43682-4" codeSystem="2.16.840.1.113883.6.1"/><title>12.3 Pharmacokinetics</title>
<text><paragraph>Following 250 mg twice daily, the steady-state C max was 411 ng/mL.</paragraph>
<paragraph>Drugzy is 91% bound to human plasma proteins.</paragraph></text>
</section></component></structuredBody></component></document>"""


def test_dailymed_fallback_when_openfda_has_no_label():
    from combotrans.pharmacokinetics.label_curation import DailyMedLabels

    def handler(req):
        if req.url.path.endswith("spls.json"):
            return httpx.Response(200, json={"data": [
                {"setid": "SET1", "title": "DRUGZY CAPSULE [MAKER INC]"}]})
        return httpx.Response(200, text=SPL)
    dm = DailyMedLabels(transport=httpx.MockTransport(handler), cache=False)
    df, notes = label_candidates("drugzy", _client({"results": []}), dailymed=dm)
    assert any("DailyMed" in n for n in notes)
    cmax = df[df.parameter_guess == "cmax_total"].iloc[0]
    assert cmax.value == 411 and cmax.steady_state_hint and cmax.manufacturer == "MAKER INC"
    assert cmax.section.endswith("(DailyMed SPL)") and cmax.effective_time == "20261029"
    assert set(df.parameter_guess) == {"cmax_total", "protein_binding_percent"}


def test_cv_form_and_special_population_flag():
    text = ("At a dosing regimen of 280 mg/m2, geometric mean (CV%) steady-state maximum plasma "
            "concentrations (Cmax) were 621 (73%) ng/mL and AUC0-tau was 6530 (34%) ng∙hr/mL in "
            "pediatric patients. In adults, the steady-state C max was 411 (30%) ng/mL. After "
            "1.3 mg/m2 intravenously, the mean C max was 112 ng/mL.")
    c = pd.DataFrame([x.__dict__ for x in extract_candidates(text, META, "pharmacokinetics")])
    peds = c[c.value == 621].iloc[0]
    assert peds.qualifier == "CV 73%" and "special population" in peds.context_flag
    assert "special population" in c[c.value == 6530].iloc[0].context_flag
    adult = c[c.value == 411].iloc[0]
    assert adult.context_flag == "" and adult.qualifier == "CV 30%"
    assert c[c.value == 112].iloc[0].context_flag == ""  # adult mg/m2 dosing is not flagged


def test_population_named_in_previous_sentence_and_nonstandard_dose():
    text = ("Pediatric Patients In pediatric patients, exposure increased with dose. At a dosing "
            "regimen of 280 mg/m2 (approximately 2 times the recommended adult dose), Cmax was "
            "621 (73%) ng/mL. Elimination: In adults, the mean C max was 411 ng/mL at 250 mg.")
    c = pd.DataFrame([x.__dict__ for x in extract_candidates(text, META, "pharmacokinetics")])
    flag = c[c.value == 621].iloc[0].context_flag
    assert "special population" in flag and "non-standard dose" in flag
    assert c[c.value == 411].iloc[0].context_flag == ""
