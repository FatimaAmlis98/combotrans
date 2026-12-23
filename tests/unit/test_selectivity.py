import pandas as pd

from combotrans.core.enums import SelectivityStatus
from combotrans.efficacy.dose_response import DoseResponseFit
from combotrans.efficacy.engine import run_efficacy
from combotrans.selectivity.engine import assess_selectivity
from combotrans.selectivity.normal_models import is_permitted_comparator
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
        normal_response_type="inhibition_fraction", normal_tissue="haematopoietic",
        cancer_tissue="breast"):
    """Run a selectivity assessment.

    ``normal_tissue`` defaults to a permitted comparator compartment (haematopoietic). Only
    in-compartment comparators may set the status; see
    ``configs/evidence_rules.yaml`` -> ``selectivity.permitted_comparator_tissues``.
    """
    cancer = block_factory(surf(0.3), n_bio=3, noise=0.01, seed=1, tissue=cancer_tissue)
    frames = [cancer]
    if normal_ec is not None:
        frames.append(block_factory(surf(normal_ec), cell_line="NORM1", model_type="normal",
                                    n_bio=3, noise=0.01, seed=2, study_id="S1",
                                    assay=normal_assay, duration_h=normal_duration,
                                    response_type=normal_response_type,
                                    tissue=normal_tissue))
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


# --- comparator compartment (Phase B) ------------------------------------------------------
# A tissue-matched normal model measures the wrong compartment: dose-limiting toxicities of
# cancer medicines are frequently in tissues other than the tumour's origin. Basis: Adam Palmer
# (UNC Chapel Hill), December 2026; Meyer CT et al., Med 2026;7(5):101103.


def test_permitted_comparator_matching():
    assert is_permitted_comparator("haematopoietic")
    assert is_permitted_comparator("Bone Marrow")
    assert is_permitted_comparator("large intestine")
    assert not is_permitted_comparator("skin")
    assert not is_permitted_comparator("breast")
    # An unknown tissue is never permitted: a missing label is not evidence of the right
    # compartment.
    assert not is_permitted_comparator("")
    assert not is_permitted_comparator(None)
    assert not is_permitted_comparator("nan")


def test_out_of_compartment_comparator_cannot_set_status(block_factory):
    """A tissue-matched comparator is off-compartment, not preferable."""
    s = run(block_factory, normal_ec=30.0, normal_tissue="breast", cancer_tissue="breast")
    # It would have been SELECTIVE on the old tissue-matched construct.
    assert s.status == SelectivityStatus.INSUFFICIENT_EVIDENCE
    assert any("permitted compartment" in r for r in s.reasons)


def test_out_of_compartment_comparator_is_partitioned_not_dropped(block_factory):
    """Out-of-list comparators are still scored and reported — the melanoma-screen case."""
    s = run(block_factory, normal_ec=30.0, normal_tissue="skin")
    assert len(s.combination_comparisons) == 1
    comp = s.combination_comparisons[0]
    assert comp["in_permitted_compartment"] is False
    assert comp["normal_tissue"] == "skin"
    assert comp["mean_delta_effective"] > 0.2          # the estimate is still computed
    assert comp["status"] == SelectivityStatus.SELECTIVE.value  # and still reported
    assert "context only" in comp["compartment_note"]
    assert any("Out-of-compartment comparators" in r for r in s.reasons)
    assert len(s.normal_models) == 1                   # not filtered out of the record either


def test_in_compartment_comparator_sets_status(block_factory):
    s = run(block_factory, normal_ec=30.0, normal_tissue="bone marrow")
    assert s.status == SelectivityStatus.SELECTIVE
    assert s.combination_comparisons[0]["in_permitted_compartment"] is True
    assert "compartment_note" not in s.combination_comparisons[0]


def test_missing_experiment_names_the_right_compartments(block_factory):
    s = run(block_factory, cancer_tissue="breast")
    txt = s.missing_evidence[0]
    assert "haematopoietic" in txt and "gut-epithelial" in txt
    # The cancer model's tissue must not shape the requested experiment.
    assert "from breast tissue" not in txt
    assert "tissues other than the tumour's origin" in txt
    # It is still recorded.
    assert s.cancer_tissue == "breast"


def test_limitation_no_longer_prefers_tissue_matched_models(block_factory):
    s = run(block_factory, normal_ec=30.0)
    joined = " ".join(s.limitations)
    assert "tissue-matched models are preferable" not in joined
    assert "measures the wrong compartment" in joined
