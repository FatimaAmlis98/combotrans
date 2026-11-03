"""NCI-ALMANAC adapter on a small fixture in the real file format, plus an optional check
on the real file when it is present locally (marker: realdata)."""

import os
from pathlib import Path

import numpy as np
import pytest

from combotrans.efficacy.bliss import bliss_matrix
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.ingestion.nci_almanac import harmonize_almanac, read_almanac

FIXTURE = Path(__file__).parents[1] / "fixtures" / "almanac_sample.csv"


def test_fixture_harmonisation_and_bliss_matches_nci():
    raw = read_almanac(FIXTURE)
    d, side, rejected = harmonize_almanac(raw)
    assert len(rejected) == 1  # one VALID=N row in the fixture
    assert set(d["response_type"]) == {"nci_percent_growth"}
    assert d["conc_a_um"].max() == pytest.approx(10.0)  # 1e-5 M
    m = build_dose_matrix(d, "NSC100", "NSC200", "MCF7")
    _, info = bliss_matrix(m)
    exp = info["expected"]
    nci = side.set_index("measurement_id")["nci_expected_growth"]
    combo = d[(d["drug_b"] != "") & (d["conc_a_um"] > 0)]
    for r in combo.to_dict("records"):
        i = int(np.argmin(np.abs(m.conc_a - r["conc_a_um"])))
        j = int(np.argmin(np.abs(m.conc_b - r["conc_b_um"])))
        assert 100 * (1 - exp[i, j]) == pytest.approx(nci[r["measurement_id"]], abs=1e-3)


REAL = os.environ.get("COMBOTRANS_ALMANAC_FILE",
                      "data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv")


@pytest.mark.realdata
@pytest.mark.skipif(not Path(REAL).exists(), reason="real NCI-ALMANAC file not present")
def test_real_file_subset():
    raw = read_almanac(REAL, cell_lines=["MCF7"], max_rows=20000)
    d, side, _ = harmonize_almanac(raw)
    assert (d["cell_line"] == "MCF7").all() and np.isfinite(d["inhibition"]).all()
