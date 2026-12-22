import pandas as pd

from combotrans.core.enums import SelectivityStatus
from combotrans.efficacy.dose_response import DoseResponseFit
from combotrans.efficacy.engine import run_efficacy
from combotrans.selectivity.engine import assess_selectivity
from combotrans.selectivity.selectivity_index import selectivity_index
from tests.conftest import hill


def surf(ec):
    return lambda a, b: float(hill(a, ec, 1.2) + hill(b, ec, 1.2) - hill(a, ec, 1.2) *
                              hill(b, ec, 1.2))


def fit(ec, top=1.0, r2=0.99):
    return DoseResponseFit(bottom=0, top=top, ec50=ec, hill=1, se={}, r2=r2, rmse=0, aic=0,
                           n=8, conc_min=0.01, conc_max=10)


def test_si_point_bound_and_refusal():
    s = selectivity_index("D", fit(0.1), fit(1.0), [])
    assert s.valid and s.si == __import__("pytest").approx(10) and s.qualifier == "="
    s = selectivity_index("D", fit(0.1), fit(5.0, top=0.4), [])  # normal never reaches 50%
    assert s.qualifier == ">" and s.si == __import__("pytest").approx(100)
    s = selectivity_index("D", fit(0.1), fit(1.0), ["Different assays"])
    assert not s.valid
    s = selectivity_index("D", fit(0.1, r2=0.3), fit(1.0), [])
    assert not s.valid


def run(block_factory, normal_ec=None, normal_assay="CTG", normal_duration=72.0,
        normal_response_type="inhibition_fraction"):
    cancer = block_factory(surf(0.3), n_bio=3, noise=0.01, seed=1)
    frames = [cancer]
    if normal_ec is not None:
        frames.append(block_factory(surf(normal_ec), cell_line="NORM1", model_type="normal",
                                    n_bio=3, noise=0.01, seed=2, study_id="S1",
                                    assay=normal_assay, duration_h=normal_duration,
                                    response_type=normal_response_type))
    df = pd.concat(frames, ignore_index=True)
    df["measurement_id"] = [f"m{i}" for i in range(len(df))]
    eff = run_efficacy(df, "DrugA", "DrugB", "CL1", bootstrap=False)
    return assess_selectivity(df, eff)


def test_no_normal_data_is_insufficient_not_safe(block_factory):
    s = run(block_factory)
    assert s.status == SelectivityStatus.INSUFFICIENT_EVIDENCE
    assert "not evidence of absence of toxicity" in s.missing_evidence[0]


def test_identical_responses_not_selective(block_factory):
    assert run(block_factory, normal_ec=0.3).status == SelectivityStatus.NOT_SELECTIVE


def test_different_responses_selective(block_factory):
    s = run(block_factory, normal_ec=30.0)
    assert s.status == SelectivityStatus.SELECTIVE
    assert s.combination_comparisons[0]["mean_delta_effective"] > 0.2


def test_incomparable_assays(block_factory):
    s = run(block_factory, normal_ec=30.0, normal_assay="MTT")
    assert s.status == SelectivityStatus.NOT_COMPARABLE
    s = run(block_factory, normal_ec=30.0, normal_duration=168.0)
    assert s.status == SelectivityStatus.NOT_COMPARABLE


def test_mono_si_refused_when_response_types_differ(block_factory):
    """The normal model's own response representation must drive comparability.

    Reported by Shuixin Li (Jing Tang group, University of Helsinki): the monotherapy
    SI path built the normal-side metadata from the cancer matrix, so a cancer model
    measured as inhibition against a normal model measured as viability was silently
    treated as comparable.
    """
    s = run(block_factory, normal_ec=30.0, normal_response_type="viability_fraction")
    reasons = [r for d in s.monotherapy_si for r in d["reasons"]]
    assert any("Different response representations" in r for r in reasons)
    assert not any(d["valid"] for d in s.monotherapy_si)


def test_mono_si_allowed_when_response_types_match(block_factory):
    s = run(block_factory, normal_ec=30.0)
    reasons = [r for d in s.monotherapy_si for r in d["reasons"]]
    assert not any("Different response representations" in r for r in reasons)
    assert any(d["valid"] for d in s.monotherapy_si)
