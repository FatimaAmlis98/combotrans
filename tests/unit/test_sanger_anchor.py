from pathlib import Path

import pytest

from combotrans.ingestion.sanger_anchor import name_key, pair_cell_effects, read_anchor_summary

FIX = Path(__file__).parents[1] / "fixtures" / "sanger_anchor_sample.csv"


def test_read_and_aggregate_both_orientations():
    s = read_anchor_summary(FIX)
    assert set(s["bliss_excess_pp"].round(6)) == {10.0, 30.0, -4.0, 0.0}
    e = pair_cell_effects(s).set_index(["drug_1", "drug_2", "cell_line"])
    # MCF7: anchor Alpha (2 conc) + anchor Beta (1 conc) averaged over 3 curves
    assert e.loc[("Alpha", "Beta", "MCF7"), "sanger_bliss_excess_pp"] == pytest.approx(12.0)
    assert e.loc[("Alpha", "Beta", "MCF7"), "n_curves"] == 3
    assert e.loc[("Alpha", "Beta", "MCF7"), "sanger_synergy_flag_any"] == 1


def test_name_key_is_exact_not_fuzzy():
    assert name_key("Hs-578-T") == name_key("HS 578T")
    assert name_key("Docetaxel") != name_key("Docetaxol")


def test_missing_columns(tmp_path):
    p = tmp_path / "x.csv"
    p.write_text("a,b\n1,2\n")
    with pytest.raises(ValueError):
        read_anchor_summary(p)
