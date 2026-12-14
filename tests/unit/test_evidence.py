"""Evidence integration rules, grading and gap prioritisation."""

import pytest

from combotrans.core.enums import (
    EvidenceLevel,
    GapCategory,
    ReproducibilityStatus,
    TranslationalCategory,
)
from combotrans.core.models import ClinicalTrialRecord
from combotrans.evidence.evidence_grading import grade_evidence
from combotrans.evidence.gap_detection import make_gap, prioritise
from combotrans.evidence.integration import classify
from combotrans.evidence.models import DimensionAssessment, ExternalEvidence


def dims(e="favourable", x="favourable", s="favourable", r="favourable"):
    return {k: DimensionAssessment(dimension=k, status="s", direction=v, completeness=1.0)
            for k, v in (("efficacy", e), ("exposure", x), ("selectivity", s),
                         ("reproducibility", r))}


@pytest.mark.parametrize("args,expected", [
    (("favourable",) * 4, TranslationalCategory.STRONG),
    (("favourable", "favourable", "insufficient", "favourable"),
     TranslationalCategory.PROMISING_INCOMPLETE),
    (("favourable", "unfavourable", "favourable", "favourable"),
     TranslationalCategory.LIMITED_OR_CONFLICTING),
    (("favourable", "context_dependent", "favourable", "favourable"),
     TranslationalCategory.CONTEXT_DEPENDENT),
    (("insufficient", "favourable", "favourable", "favourable"),
     TranslationalCategory.UNCLASSIFIED),
    (("favourable", "insufficient", "insufficient", "insufficient"),
     TranslationalCategory.INSUFFICIENT),
    (("unfavourable", "favourable", "favourable", "favourable"),
     TranslationalCategory.LIMITED_OR_CONFLICTING),
])
def test_classification_rules(args, expected):
    assert classify(dims(*args))[0] == expected


def test_strong_efficacy_cannot_compensate_for_missing_toxicity():
    cat, why = classify(dims(s="insufficient"))
    assert cat != TranslationalCategory.STRONG and "selectivity" in why[0]


def test_registration_is_not_outcome_and_predictions_not_validation():
    trial = ClinicalTrialRecord(nct_id="NCT0", title="t", source_url="u", has_results=True)
    ext = [ExternalEvidence(evidence_id="e", drug_a="A", drug_b="B",
                            level=EvidenceLevel.COMPUTATIONAL_PREDICTION, description="ml",
                            finding="supports", citation="c")]
    g = grade_evidence(1, ReproducibilityStatus.SINGLE_STUDY, None, ext, [trial])
    assert g["highest_preclinical_level"] == "in_vitro"
    assert g["highest_clinical_outcome_level"] is None
    assert g["clinical_registration"]["n_registered_trials"] == 1
    assert len(g["computational_predictions"]) == 1


def test_replication_and_contradicting_external():
    ext = [ExternalEvidence(evidence_id="e", drug_a="A", drug_b="B",
                            level=EvidenceLevel.ANIMAL_MODEL, description="x",
                            finding="contradicts", citation="c")]
    g = grade_evidence(3, ReproducibilityStatus.REPRODUCED, "synergy", ext)
    assert g["highest_preclinical_level"] == "in_vitro_independent_replication"
    assert len(g["contradicting_evidence"]) == 1


def test_gap_counterfactual_and_ranking():
    d = dims(s="insufficient")
    g_sel = make_gap(GapCategory.MISSING_NORMAL_CELL, "x", d)
    g_bio = make_gap(GapCategory.MISSING_BIOLOGICAL_CONTEXT, "y", d)
    assert g_sel.could_change_conclusion and not g_bio.could_change_conclusion
    assert prioritise([g_bio, g_sel])[0].category == GapCategory.MISSING_NORMAL_CELL


def test_efficacy_dimension_handles_metric_with_no_scored_cells():
    """A metric can be available yet score no dose cell (e.g. Loewe on a 3x3 ALMANAC grid)."""
    from combotrans.efficacy.engine import run_efficacy
    from combotrans.evidence.dimensions import efficacy_dimension
    from combotrans.workflow import Workspace

    ws = Workspace.load_demo()
    r = ws.combinations().iloc[0]
    eff = run_efficacy(ws.data, r.drug_a, r.drug_b, r.cell_line, bootstrap=False)
    eff.synergy_summary["loewe"] = {"available": True, "mean": None, "n_cells_scored": 0,
                                    "bootstrap": {"estimable": False, "warnings": []}}
    d = efficacy_dimension(eff)
    assert any(u.startswith("loewe: not estimable") for u in d.uncertainty)
