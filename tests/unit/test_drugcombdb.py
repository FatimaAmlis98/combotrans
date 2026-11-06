from pathlib import Path

import numpy as np
import pytest

from combotrans.efficacy.bliss import bliss_matrix
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.ingestion.drugcombdb import (
    harmonize_drugcombdb,
    import_drugcombdb,
    read_response,
    read_scored,
)

FIX = Path(__file__).parents[1] / "fixtures"
RESP, SCORED = FIX / "drugcombdb_response_sample.csv", FIX / "drugcombdb_scored_sample.csv"


def test_real_format_harmonisation():
    imp = harmonize_drugcombdb(read_response(RESP), read_scored(SCORED))
    checks = imp.source_checks.set_index("source")
    assert not checks.loc["BADSRC", "accepted"] and "vehicle median" in checks.loc["BADSRC",
                                                                                  "reason"]
    d = imp.result.data
    assert set(d["study_id"]) == {"ONEIL", "ALMANAC"}
    assert set(d.loc[d.study_id == "ALMANAC", "parent_dataset"]) == {"nci_almanac"}
    assert set(d["cell_line"]) == {"A2058", "A-2058"}  # names kept as given by each source
    assert d["experiment_id"].str.startswith("drugcombdb::").all()
    oneil = d[d.study_id == "ONEIL"]
    m = build_dose_matrix(oneil, "5-FU", "ABT-888", "A2058")
    syn, _ = bliss_matrix(m)
    assert np.nanmax(np.abs(syn)) < 1e-3  # Bliss-null fixture -> 0 (viability % read correctly)


def test_import_writes_processed_with_checks():
    res = import_drugcombdb(RESP, SCORED, "dcdb_test")
    assert res.harmonization.n_rejected == 0
    assert len(res.source_checks) == 3
    assert res.manifest.records_imported == 32


def test_missing_cell_line_column_is_joined_not_guessed():
    s = read_scored(SCORED)
    assert "cell_line" in s.columns and "BlockID" in s.columns
    with pytest.raises(KeyError):
        _ = read_response(RESP)["cell_line"]
