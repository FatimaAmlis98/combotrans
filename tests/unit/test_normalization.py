import pandas as pd
import pytest

from combotrans.core.enums import Schedule
from combotrans.core.exceptions import AmbiguousMappingError
from combotrans.core.models import CellLine, Drug
from combotrans.harmonization.cell_line_normalization import CellLineRegistry, cell_line_key
from combotrans.harmonization.deduplication import combination_id, orient_pairs
from combotrans.harmonization.drug_normalization import DrugRegistry, map_drug_column
from combotrans.harmonization.schedules import normalize_schedule


def reg():
    return DrugRegistry([
        Drug(canonical_name="gemcitabine", synonyms=["Gemzar", "LY-188011"],
             chembl_id="CHEMBL888"),
        Drug(canonical_name="gemcitabine hydrochloride", synonyms=["gemcitabine HCl"],
             parent_canonical_name="gemcitabine"),
        Drug(canonical_name="drugX", synonyms=["shared-name"]),
        Drug(canonical_name="drugY", synonyms=["shared name"]),
    ])


def test_exact_and_synonym_mapping():
    r = reg()
    assert r.resolve("GEMZAR") == "gemcitabine"
    assert r.resolve("ly 188011") == "gemcitabine"
    assert r.resolve("chembl888") == "gemcitabine"
    assert r.parent_of("gemcitabine hydrochloride") == "gemcitabine"


def test_no_fuzzy_merging():
    r = reg()
    # similar-looking but different name is NOT mapped
    assert r.map("gemcitabin").status == "unmapped"
    # salt form stays distinct from parent
    assert r.resolve("gemcitabine HCl") == "gemcitabine hydrochloride"


def test_ambiguous_names_are_reported():
    r = reg()
    res = r.map("Shared_Name")
    assert res.status == "ambiguous" and set(res.candidates) == {"drugX", "drugY"}
    with pytest.raises(AmbiguousMappingError):
        r.resolve("shared-name")
    out, report = map_drug_column(pd.Series(["Gemzar", "shared name", "unknownium"]), r)
    assert out.iloc[0] == "gemcitabine" and pd.isna(out.iloc[1]) and out.iloc[2] == "unknownium"
    assert set(report["status"]) == {"mapped", "ambiguous", "unmapped"}


def test_cell_line_keys_and_ambiguity():
    assert cell_line_key("MCF-7") == cell_line_key("mcf 7") == "mcf7"
    r = CellLineRegistry([CellLine(canonical_name="MCF7", synonyms=["MCF-7"]),
                          CellLine(canonical_name="HT-29", synonyms=["HT29"]),
                          CellLine(canonical_name="HT29-X", synonyms=["HT 29"])])
    assert r.map("mcf-7").canonical == "MCF7"
    assert r.map("HT29").status == "ambiguous"


def test_schedules_and_orientation():
    assert normalize_schedule("Concurrent") == Schedule.SIMULTANEOUS
    assert normalize_schedule("A->B") == Schedule.A_THEN_B
    assert normalize_schedule(None) == Schedule.UNKNOWN
    df = pd.DataFrame(dict(drug_a=["Z", ""], drug_b=["A", "Q"], conc_a_um=[1.0, 0.0],
                           conc_b_um=[2.0, 5.0], schedule=["a_then_b", "simultaneous"]))
    o = orient_pairs(df)
    assert list(o["drug_a"]) == ["A", "Q"]
    assert o.loc[0, "conc_a_um"] == 2.0 and o.loc[0, "schedule"] == "b_then_a"
    assert o.loc[1, "conc_a_um"] == 5.0
    assert combination_id("A", "B") == combination_id("B", "A")
