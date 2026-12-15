"""The H2 toxicity proxy reference file and its aggregation (Addendum F)."""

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


def test_drugs_without_proxy_data_are_absent_not_imputed(module):
    """A drug with no non-malignant value must have no proxy row (never a benign default)."""
    proxy = module.load_proxy(PROXY_CSV)
    for drug in ("axitinib", "cisplatin", "crizotinib", "nilotinib", "temozolomide"):
        assert drug not in set(proxy["drug"])
