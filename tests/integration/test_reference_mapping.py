"""Shipped reference data meets NCI-ALMANAC identifiers.

NCI-ALMANAC measurements carry ``NSC<id>`` drug identifiers while curated PK is keyed by
canonical name; the drug registry's ``nsc_id`` bridges the two when a workspace loads.
"""

from pathlib import Path

import pytest

from combotrans.efficacy.engine import run_efficacy
from combotrans.harmonization.drug_normalization import DrugRegistry
from combotrans.ingestion.nci_almanac import harmonize_almanac, read_almanac
from combotrans.ingestion.pharmacokinetics import load_pk_file
from combotrans.pharmacokinetics.compatibility import assess_exposure
from combotrans.workflow import Workspace, canonicalize_drugs

ROOT = Path(__file__).parents[2]
REFERENCE = ROOT / "data" / "reference"
FIXTURE = ROOT / "tests" / "fixtures" / "almanac_sample.csv"

# NSC numbers checked against NCI ComboCompoundNames (via validation/results/
# cross_screen_units.csv) and PubChem synonyms, 2026-12-14
EXPECTED_NSC = {
    "NSC757441": "axitinib", "NSC681239": "bortezomib", "NSC119875": "cisplatin",
    "NSC756645": "crizotinib", "NSC628503": "docetaxel", "NSC747599": "nilotinib",
    "NSC125973": "paclitaxel", "NSC362856": "temozolomide", "NSC701852": "vorinostat",
}


def test_every_drug_with_curated_pk_maps_from_its_nsc_id():
    reg = DrugRegistry.from_csv(REFERENCE / "drugs.csv")
    pk_drugs = {r.drug for r in load_pk_file(REFERENCE / "pk_curated.csv")[0]}
    assert pk_drugs == set(EXPECTED_NSC.values())
    for nsc, name in EXPECTED_NSC.items():
        assert reg.resolve(nsc) == name


@pytest.fixture
def almanac_as_real_drugs(tmp_path):
    raw = read_almanac(FIXTURE)
    # the fixture's placeholder NSC100/NSC200 stand in for paclitaxel and docetaxel
    raw["NSC1"] = raw["NSC1"].replace({"100": "125973", "200": "628503"})
    raw["NSC2"] = raw["NSC2"].replace({"100": "125973", "200": "628503"})
    data, _, _ = harmonize_almanac(raw)
    path = tmp_path / "nci_almanac.csv"
    data.to_csv(path, index=False)
    return data, path


def test_workspace_canonicalises_nsc_ids_and_reorients_pairs(almanac_as_real_drugs):
    data, path = almanac_as_real_drugs
    ws = Workspace.from_directory([path], REFERENCE, "processed")
    combos = ws.combinations()
    assert set(combos["drug_a"]) == {"docetaxel"} and set(combos["drug_b"]) == {"paclitaxel"}
    # NSC125973 (paclitaxel) sorted first as an NSC id; after renaming, docetaxel is drug A,
    # so its concentrations must have moved with it
    src = data[data["drug_b"] != ""]
    out = ws.data[ws.data["drug_b"] != ""]
    assert sorted(out["conc_a_um"]) == sorted(src["conc_b_um"])
    assert set(ws.drug_mapping["status"]) == {"mapped"}


def test_pk_attaches_to_almanac_combination(almanac_as_real_drugs):
    _, path = almanac_as_real_drugs
    ws = Workspace.from_directory([path], REFERENCE, "processed")
    cl = ws.default_cell_line("docetaxel", "paclitaxel")
    eff = run_efficacy(ws.data, "docetaxel", "paclitaxel", cl, bootstrap=False)
    exp = assess_exposure(eff, ws.pk_records, ws.drugs)
    assert exp.pk["paclitaxel"]["cmax_total_um"] == pytest.approx(3650 / 853.9)
    assert exp.pk["docetaxel"]["half_life_h"] == pytest.approx(116.0)


def test_canonicalize_without_registry_is_a_no_op(almanac_as_real_drugs):
    data, _ = almanac_as_real_drugs
    out, report = canonicalize_drugs(data, None)
    assert out is data and report.empty
