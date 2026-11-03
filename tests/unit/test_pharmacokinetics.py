import math

import numpy as np
import pandas as pd
import pytest

from combotrans.core.enums import ExposureStatus, PKParameter
from combotrans.core.models import Drug, PKRecord
from combotrans.efficacy.engine import run_efficacy
from combotrans.harmonization.drug_normalization import DrugRegistry
from combotrans.ingestion.pharmacokinetics import parse_pk_table
from combotrans.pharmacokinetics.compatibility import assess_exposure, pk_coverage
from combotrans.pharmacokinetics.exposure import summarize_drug_pk
from combotrans.pharmacokinetics.pk_models import (
    accumulation_ratio,
    auc_trapezoid,
    concentration_after_peak,
    time_above_profile,
    time_above_single_dose,
    time_above_steady_state,
)
from combotrans.pharmacokinetics.unbound_fraction import fu_from_protein_binding
from tests.conftest import hill


def rec(drug, p, v, unit, **kw):
    return PKRecord(record_id=f"{drug}-{p}", drug=drug, parameter=PKParameter(p), value=v,
                    unit=unit, source_type="test", source_citation="TEST", is_synthetic=True,
                    **kw)


def test_one_compartment_analytic():
    # after one half-life concentration halves
    assert concentration_after_peak(10, 5, 5) == pytest.approx(5)
    assert time_above_single_dose(8, 4, 1) == pytest.approx(12)  # 3 half-lives
    assert time_above_single_dose(1, 4, 2) == 0
    # accumulation with tau = t1/2 -> R = 2
    assert accumulation_ratio(12, 12) == pytest.approx(2.0)
    ss = time_above_steady_state(cmax_ss=4, t_half_h=12, tau_h=24, threshold=2)
    assert ss["cmin_ss"] == pytest.approx(1) and ss["time_above_h"] == pytest.approx(12)
    assert time_above_steady_state(4, 12, 24, 0.5)["fraction_of_interval"] == 1.0


def test_profile_functions():
    t = np.array([0, 1, 2, 4, 8])
    c = np.array([0, 4, 3, 2, 1])
    assert auc_trapezoid(t, c) == pytest.approx(2 + 3.5 + 5 + 6)
    # above 2: from 0.5 h to 4 h
    assert time_above_profile(t, c, 2.0) == pytest.approx(3.5)


def test_unbound_derivation_and_units():
    assert fu_from_protein_binding(95) == pytest.approx(0.05)
    recs = [rec("D", "cmax_total", 1000, "ng/mL", steady_state=True, dosing_interval_h=24),
            rec("D", "protein_binding_percent", 90, "%"), rec("D", "half_life", 2, "days")]
    s = summarize_drug_pk("D", recs, molecular_weight=500)
    assert s.cmax_total_um == pytest.approx(2.0)
    assert s.cmax_unbound_um == pytest.approx(0.2)
    assert s.cmax_unbound_method.startswith("derived")
    assert s.half_life_h == 48
    # without molecular weight: mass unit cannot be converted -> no Cmax, error recorded
    s2 = summarize_drug_pk("D", recs, molecular_weight=None)
    assert s2.cmax_total_um is None and s2.conversion_errors


def test_pk_table_requires_citation():
    df = pd.DataFrame([dict(record_id="1", drug="D", parameter="cmax_total", value="1",
                            unit="uM", source_citation=""),
                       dict(record_id="2", drug="D", parameter="cmax_total", value="1",
                            unit="uM", source_citation="Label 2020")])
    recs, rej = parse_pk_table(df)
    assert len(recs) == 1 and "source_citation" in rej["reason"].iloc[0]


def _eff(block_factory, ec):
    df = block_factory(lambda a, b: float(hill(a, ec, 1.5) + hill(b, ec, 1.5) -
                                          hill(a, ec, 1.5) * hill(b, ec, 1.5)),
                       conc_a=(0, 0.1, 0.3, 1, 3, 10, 30), conc_b=(0, 0.1, 0.3, 1, 3, 10, 30))
    return run_efficacy(df, "DrugA", "DrugB", "CL1", bootstrap=False)


def test_missing_pk_is_unknown_never_compatible(block_factory):
    eff = _eff(block_factory, 1.0)
    out = assess_exposure(eff, [rec("DrugA", "cmax_unbound", 100, "uM")])
    assert out.status == ExposureStatus.INSUFFICIENT_PK_EVIDENCE
    assert "DrugB" in out.reasons[0]


def test_classification_rules(block_factory):
    eff = _eff(block_factory, 1.0)  # 50% reached around 0.3-1 uM in combination
    hi = [rec("DrugA", "cmax_unbound", 50, "uM"), rec("DrugB", "cmax_unbound", 50, "uM")]
    assert assess_exposure(eff, hi).status == ExposureStatus.SUPPORTS_COMPATIBILITY
    lo = [rec("DrugA", "cmax_unbound", 0.001, "uM"), rec("DrugB", "cmax_unbound", 50, "uM")]
    assert assess_exposure(eff, lo).status == ExposureStatus.SUGGESTS_INCOMPATIBILITY
    total_only = [rec("DrugA", "cmax_total", 50, "uM"), rec("DrugB", "cmax_total", 50, "uM")]
    out = assess_exposure(eff, total_only)
    assert out.status == ExposureStatus.CONTEXT_DEPENDENT  # total cannot prove compatibility
    # total Cmax far below effective conc proves incompatibility (unbound <= total)
    tiny = [rec("DrugA", "cmax_total", 0.001, "uM"), rec("DrugB", "cmax_total", 0.001, "uM")]
    assert assess_exposure(eff, tiny).status == ExposureStatus.SUGGESTS_INCOMPATIBILITY


def test_duration_downgrade(block_factory):
    eff = _eff(block_factory, 1.0)
    pk = [rec("DrugA", "cmax_unbound", 2.0, "uM", steady_state=True, dosing_interval_h=24),
          rec("DrugA", "half_life", 1, "h"),
          rec("DrugB", "cmax_unbound", 50, "uM")]
    out = assess_exposure(eff, pk)
    assert out.status == ExposureStatus.CONTEXT_DEPENDENT
    assert out.duration["DrugA"]["fraction_of_interval"] < 0.5
    assert math.isfinite(out.duration["DrugA"]["time_above_h"])


def test_coverage_report():
    reg = DrugRegistry([Drug(canonical_name="A", molecular_weight=400)])
    cov = pk_coverage(["A", "B"], [rec("A", "cmax_total", 400, "ng/mL")], reg)
    assert cov.set_index("drug").loc["A", "cmax_total"]
    assert not cov.set_index("drug").loc["B", "cmax_total"]
