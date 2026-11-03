import pandas as pd
import pytest

from combotrans.core.exceptions import SchemaValidationError
from combotrans.core.models import Drug
from combotrans.harmonization.drug_normalization import DrugRegistry
from combotrans.harmonization.pipeline import ColumnMapping, harmonize
from combotrans.ingestion.generic_upload import detect_format, import_file, load_processed
from combotrans.ingestion.manifest import load_manifest


def raw_table():
    return pd.DataFrame({
        "Cell": ["MCF7", "MCF7", "MCF7", "MCF7", "MCF7", "MCF7"],
        "DrugRow": ["X", "X", "", "X", "Y", "X"],
        "DrugCol": ["Y", "", "", "Y", "", "Y"],
        "ConcRow": [10, 10, 0, -1, 5, 10],
        "ConcCol": [100, None, None, 100, None, 100],
        "Unit": ["nM"] * 6,
        "Viab": [40, 80, 100, 50, 70, 40],
    })


MAPPING = ColumnMapping(
    columns={"cell_line": "Cell", "drug_a": "DrugRow", "drug_b": "DrugCol", "conc_a": "ConcRow",
             "conc_b": "ConcCol", "conc_unit": "Unit", "response": "Viab"},
    constants={"response_type": "viability_percent", "schedule": "simultaneous",
               "duration_h": 72})


def test_harmonize_converts_and_rejects():
    res = harmonize(raw_table(), "ds1", MAPPING)
    d = res.data
    assert res.n_rejected == 1  # negative concentration
    assert "Negative concentration" in res.rejected["rejection_reason"].iloc[0]
    row = d[(d["drug_a"] == "X") & (d["drug_b"] == "Y")].iloc[0]
    assert row["conc_a_um"] == pytest.approx(0.01) and row["conc_b_um"] == pytest.approx(0.1)
    assert row["inhibition"] == pytest.approx(0.6)
    assert row["response_original"] == 40 and row["conc_a_original"].endswith("nM")
    assert (d["control_type"] == "vehicle").sum() == 1
    assert d["is_duplicate"].sum() == 1  # last row duplicates the first


def test_response_type_must_be_explicit():
    m = ColumnMapping(columns=MAPPING.columns, constants={"schedule": "simultaneous"})
    with pytest.raises(SchemaValidationError):
        harmonize(raw_table(), "ds1", m)


def test_missing_required_column():
    with pytest.raises(SchemaValidationError):
        harmonize(pd.DataFrame({"x": [1]}), "ds", ColumnMapping())


def test_registry_mapping_and_ambiguity():
    reg = DrugRegistry([Drug(canonical_name="Xenib", synonyms=["X"]),
                        Drug(canonical_name="Yafib", synonyms=["Y"])])
    res = harmonize(raw_table(), "ds1", MAPPING, drug_registry=reg)
    assert set(res.data["drug_a"]) - {""} == {"Xenib", "Yafib"}
    assert set(res.data["drug_a_original"]) - {""} == {"X", "Y"}


def test_import_file_writes_manifest_and_preserves_raw(tmp_path):
    p = tmp_path / "upload.csv"
    raw_table().to_csv(p, index=False)
    assert detect_format(p) == "csv"
    res = import_file(p, "upload1", MAPPING)
    man = load_manifest("upload1")
    assert man.records_imported == res.harmonization.n_imported == 5
    assert man.records_rejected == 1
    assert len(next(iter(man.raw_files.values()))) == 64  # sha256
    assert len(load_processed("upload1")) == 5
    # same file again is fine; different content under same name is refused
    import_file(p, "upload1", MAPPING)
    raw_table().head(2).to_csv(p, index=False)
    with pytest.raises(FileExistsError):
        import_file(p, "upload1", MAPPING)
