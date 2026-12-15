"""The H2 toxicity proxy reference file and its aggregation (Addendum G)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
PROXY_CSV = ROOT / "data" / "reference" / "normal_cell_toxicity_proxy.csv"
ALLOWED_LINES = {"MRC5", "WI-38", "IMR-90", "HUVEC", "HaCaT"}


@pytest.fixture(scope="module")
def module():
    spec = importlib.util.spec_from_file_location(
        "run_h2_proxy", ROOT / "scripts" / "run_h2_proxy.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_reference_rows_are_non_malignant_and_uncensored():
    raw = pd.read_csv(PROXY_CSV, comment="#")
    assert set(raw["cell_line"]) <= ALLOWED_LINES
    assert set(raw["standard_type"]) <= {"IC50", "GI50", "CC50"}
    assert (raw["standard_value_nm"] > 0).all()
    # every row keeps its ChEMBL provenance
    for column in ("activity_id", "assay_chembl_id", "document_chembl_id",
                   "molecule_chembl_id"):
        assert raw[column].notna().all()
    assert raw["activity_id"].is_unique


def test_load_proxy_is_a_geometric_mean_with_spread(module):
    proxy = module.load_proxy(PROXY_CSV)
    raw = pd.read_csv(PROXY_CSV, comment="#")
    assert set(proxy["drug"]) == set(raw["drug"])
    for row in proxy.itertuples(index=False):
        values = raw.loc[raw["drug"] == row.drug, "standard_value_nm"] / 1000.0
        assert row.n_activities == len(values)
        assert row.min_um == pytest.approx(values.min())
        assert row.max_um == pytest.approx(values.max())
        geometric = float(np.exp(np.log(values.to_numpy(dtype=float)).mean()))
        assert row.proxy_ic50_um == pytest.approx(geometric, rel=1e-9)


def test_interpolated_ic50_finds_the_crossing(module):
    conc = np.array([0.01, 0.1, 1.0, 10.0])
    value, qualifier = module.interpolated_ic50(conc, np.array([0.0, 0.25, 0.75, 0.9]))
    assert qualifier == "="
    # the median curve crosses 0.5 halfway (in log10 concentration) between 0.1 and 1.0
    assert value == pytest.approx(10 ** -0.5, rel=1e-9)


def test_interpolated_ic50_censors_instead_of_extrapolating(module):
    conc = np.array([0.01, 0.1, 1.0])
    assert module.interpolated_ic50(conc, np.array([0.0, 0.1, 0.2]))[1] == ">"
    assert module.interpolated_ic50(conc, np.array([0.6, 0.8, 0.9]))[1] == "<"
    # too few dose levels for any read-off
    assert module.interpolated_ic50(np.array([0.1, 1.0]), np.array([0.2, 0.8]))[1] == ""


def test_interpolated_ic50_uses_the_median_of_replicates(module):
    conc = np.array([0.1, 0.1, 0.1, 1.0, 10.0])
    value, qualifier = module.interpolated_ic50(conc, np.array([0.1, 0.2, 0.9, 0.8, 0.95]))
    assert qualifier == "="
    # median at 0.1 uM is 0.2, so the crossing sits between 0.1 and 1.0, not below 0.1
    assert 0.1 < value < 1.0


def test_censored_reference_rows_are_bounds_and_separate(module):
    censored = pd.read_csv(
        ROOT / "data" / "reference" / "normal_cell_toxicity_proxy_censored.csv", comment="#")
    assert set(censored["relation"]) == {">"}
    exact = pd.read_csv(PROXY_CSV, comment="#")
    assert not set(censored["drug"]) - set(exact["drug"]) - {"axitinib", "temozolomide"}
    # the censored file must never feed the proxy values
    proxy = module.load_proxy(PROXY_CSV)
    assert int(proxy["n_activities"].sum()) == len(exact)


def test_drugs_without_proxy_data_are_absent_not_imputed(module):
    """A drug with no non-malignant value must have no proxy row (never a benign default)."""
    proxy = module.load_proxy(PROXY_CSV)
    for drug in ("axitinib", "cisplatin", "crizotinib", "nilotinib", "temozolomide"):
        assert drug not in set(proxy["drug"])
