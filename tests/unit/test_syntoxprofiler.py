from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from combotrans.core.enums import ModelType, ResponseType
from combotrans.ingestion.syntoxprofiler import (
    ASSAY_FROM_PUBLICATION,
    CONDITIONS,
    DURATION_H_FROM_PUBLICATION,
    RESPONSE_TYPE,
    bliss_excess,
    design_summary,
    normalised_volume,
    read_annotated_example,
    response_grid,
    to_template,
)
from combotrans.selectivity.normal_models import is_permitted_comparator

FIX = Path(__file__).parents[1] / "fixtures" / "syntoxprofiler_annot_sample.csv"


def test_response_type_is_percent_inhibition_not_a_fraction():
    """The project report records this column as a 0-1 scale. It is 0-100."""
    assert RESPONSE_TYPE is ResponseType.INHIBITION_PERCENT
    d = read_annotated_example(FIX)
    untreated = d[d["arm"] == "untreated"]["response"]
    assert (untreated <= 1.0).all()          # untreated wells sit near zero inhibition
    assert d["response"].max() > 1.5         # and the strongest wells are tens of percent


def test_a_fraction_scaled_file_is_refused_rather_than_rescaled(tmp_path):
    raw = pd.read_csv(FIX)
    raw["Response"] = raw["Response"] / 100.0
    p = tmp_path / "fraction.csv"
    raw.to_csv(p, index=False)
    with pytest.raises(ValueError, match="0-1 scale"):
        read_annotated_example(p)


def test_non_nanomolar_units_are_refused(tmp_path):
    raw = pd.read_csv(FIX)
    raw.loc[0, "ConcUnit"] = "uM"
    p = tmp_path / "units.csv"
    raw.to_csv(p, index=False)
    with pytest.raises(ValueError, match="nanomolar"):
        read_annotated_example(p)


def test_missing_columns_raise(tmp_path):
    p = tmp_path / "short.csv"
    pd.read_csv(FIX).drop(columns=["Type"]).to_csv(p, index=False)
    with pytest.raises(ValueError, match="missing columns"):
        read_annotated_example(p)


def test_both_monotherapy_arms_are_present():
    """Without both single agents no null model can be computed."""
    d = read_annotated_example(FIX)
    for condition in ("sample", "control"):
        g = d[d["condition"] == condition]
        assert (g["arm"] == "untreated").sum() == 1
        assert (g["arm"] == "monotherapy").sum() == 4   # 2 levels of each drug alone
        assert (g["arm"] == "combination").sum() == 4


def test_conditions_map_to_model_types_and_an_in_compartment_comparator():
    d = read_annotated_example(FIX)
    sample = d[d["condition"] == "sample"]
    control = d[d["condition"] == "control"]
    assert (sample["model_type"] == ModelType.CANCER.value).all()
    assert (control["model_type"] == ModelType.NORMAL.value).all()
    assert (control["tissue"] == "haematopoietic").all()
    # the first registered dataset whose comparator sets the selectivity status (Phase B)
    assert is_permitted_comparator(CONDITIONS["control"][2])


def test_template_carries_the_response_type_per_row():
    d = read_annotated_example(FIX)
    t = to_template(d)
    assert (t["response_type"] == str(ResponseType.INHIBITION_PERCENT)).all()
    assert (t["conc_unit"] == "nM").all()


def test_assay_and_duration_are_unknown_unless_curated_explicitly():
    """They are not in the deposit, so they are never filled in silently."""
    d = read_annotated_example(FIX)
    blank = to_template(d)
    assert blank["duration_h"].isna().all()
    assert (blank["assay"] == "").all()

    curated = to_template(d, duration_h=DURATION_H_FROM_PUBLICATION,
                          assay=ASSAY_FROM_PUBLICATION)
    assert (curated["duration_h"] == 72.0).all()
    assert (curated["assay"] == "CellTiter-Glo").all()


def test_response_grid_puts_the_monotherapy_arms_on_the_edges():
    d = read_annotated_example(FIX)
    ca, cb, m = response_grid(d, "DrugA + DrugB", "sample")
    assert ca[0] == 0 and cb[0] == 0
    assert m[0, 0] == pytest.approx(0.5)              # untreated
    assert list(m[1:, 0]) == [30, 60]                 # drug A alone
    assert list(m[0, 1:]) == [20, 40]                 # drug B alone
    assert m[1:, 1:].shape == (2, 2)


def test_normalised_volume_uses_the_combination_wells_only():
    d = read_annotated_example(FIX)
    ca, cb, m = response_grid(d, "DrugA + DrugB", "sample")
    # log steps are equal, so the weights cancel and the volume is the sum of the four
    # combination responses: 44 + 58 + 68 + 90.
    assert normalised_volume(ca, cb, m) == pytest.approx(260.0)
    _, _, mc = response_grid(d, "DrugA + DrugB", "control")
    assert normalised_volume(ca, cb, mc) == pytest.approx(85.5)


def test_bliss_excess_is_zero_where_the_response_is_exactly_independent():
    d = read_annotated_example(FIX)
    _, _, m = response_grid(d, "DrugA + DrugB", "sample")
    syn = bliss_excess(m)
    assert syn.shape == (2, 2)
    assert syn[0, 0] == pytest.approx(0.0, abs=1e-9)
    assert syn[1, 1] == pytest.approx(14.0)           # 0.90 observed vs 0.76 expected
    _, _, mc = response_grid(d, "DrugA + DrugB", "control")
    assert np.allclose(bliss_excess(mc), 0.0, atol=1e-9)


def test_design_summary_reports_one_well_per_concentration_point():
    d = read_annotated_example(FIX)
    s = design_summary(d)
    assert set(s["condition"]) == {"sample", "control"}
    assert (s["n_replicates_per_point"] == 1).all()
    assert (s["n_wells"] == 9).all()
    assert (s["conc_a_max_nm"] == 100).all()
