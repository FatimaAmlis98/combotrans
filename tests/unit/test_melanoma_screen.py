from pathlib import Path

import numpy as np
import pytest

from combotrans.ingestion.melanoma_screen import (
    MELANOCYTE_LINES,
    censor_to_tested_range,
    concentration_ranges_tested,
    read_activity_range,
    read_combination_wells,
)

FIX = Path(__file__).parents[1] / "fixtures"
ACTIVITY = FIX / "melanoma_activity_range_sample.csv"
WELLS = FIX / "melanoma_combination_wells_sample.csv"


def test_reads_semicolon_and_comma_decimal():
    a = read_activity_range(ACTIVITY)
    row = a[(a["cell_line"] == "MeWo") & (a["drug"] == "DrugA")].iloc[0]
    assert row["ed50_um"] == pytest.approx(3.0)
    assert row["unit"] in {"µM", "μM"}


def test_melanocyte_lines_are_the_normal_models():
    a = read_activity_range(ACTIVITY)
    normal = set(a.loc[a["model_type"] == "normal", "cell_line"])
    assert normal == set(MELANOCYTE_LINES)
    assert set(a.loc[a["is_melanocyte"], "cellosaurus_id"]) == {"CVCL_VS12", "CVCL_VS21"}
    # every melanoma line is a cancer model and carries no Cellosaurus ID from this map
    assert (a.loc[~a["is_melanocyte"], "model_type"] == "cancer").all()


def test_missing_columns_raise():
    with pytest.raises(ValueError):
        read_activity_range(WELLS)


def test_wells_flag_monotherapy_and_combination_arms():
    w = read_combination_wells(WELLS)
    arms = w.groupby("combination_id")["arm"].first().to_dict()
    assert arms["1"] == "combination"  # two drugs in well AA02
    assert arms["2"] == "monotherapy"  # one drug in well AA03
    assert w.loc[w["cell_line"] == "Hermes 4", "is_melanocyte"].all()


def test_concentration_range_from_wells():
    r = concentration_ranges_tested(read_combination_wells(WELLS))
    assert r.loc["DrugA", "conc_min_um"] == pytest.approx(0.25)
    assert r.loc["DrugA", "conc_max_um"] == pytest.approx(8.0)
    assert r.loc["DrugA", "n_levels"] == 2


def test_extrapolated_ed50_is_censored_not_accepted():
    """An ED50 of 1e59 uM is a curve extrapolation, never a measurement."""
    a = read_activity_range(ACTIVITY)
    r = concentration_ranges_tested(read_combination_wells(WELLS))
    c = censor_to_tested_range(a, r, "ed50_um")

    absurd = c[(c["drug"] == "DrugC") & (c["cell_line"] == "A375")].iloc[0]
    assert absurd["ed50_um_qualifier"] == ">"
    assert absurd["ed50_um_censored"] == pytest.approx(8.0)  # clipped to max tested

    inside = c[(c["drug"] == "DrugA") & (c["cell_line"] == "MeWo")].iloc[0]
    assert inside["ed50_um_qualifier"] == "="
    assert inside["ed50_um_censored"] == pytest.approx(3.0)

    below = c[(c["drug"] == "DrugB") & (c["cell_line"] == "A375")].iloc[0]
    assert below["ed50_um_qualifier"] == "="  # 2.0 uM is inside DrugB's 1.0-4.0 range

    hermes3_a = c[(c["drug"] == "DrugA") & (c["cell_line"] == "Hermes 3")].iloc[0]
    assert hermes3_a["ed50_um_qualifier"] == ">"  # 10 uM above DrugA's 8 uM maximum


def test_drug_without_a_tested_range_is_excluded_not_guessed():
    a = read_activity_range(ACTIVITY)
    r = concentration_ranges_tested(read_combination_wells(WELLS)).drop(index="DrugB")
    c = censor_to_tested_range(a, r, "ed50_um")
    orphan = c[c["drug"] == "DrugB"]
    assert (orphan["ed50_um_qualifier"] == "?").all()
    assert np.isnan(orphan["ed50_um_censored"]).all()
