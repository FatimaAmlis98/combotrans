"""Evidence hierarchy grading.

Levels (weakest → strongest): computational prediction < in vitro < independent in-vitro
replication < ex vivo < animal model < clinical trial *registered* < early clinical outcome
< later clinical outcome < regulatory approval / demonstrated clinical outcome.

Rules:
* Computational predictions are never counted as experimental validation.
* A registered trial is recorded on a separate clinical track and never converted into an
  outcome level; outcome levels require curated outcome evidence with a citation and a
  'supports' finding.
* Evidence items that *contradict* the combination are reported with their level and do
  not raise the grade.
"""

from __future__ import annotations

from combotrans.core.enums import EVIDENCE_LEVEL_RANK, EvidenceLevel, ReproducibilityStatus
from combotrans.core.models import ClinicalTrialRecord
from combotrans.evidence.models import ExternalEvidence

PRECLINICAL_LEVELS = {EvidenceLevel.COMPUTATIONAL_PREDICTION, EvidenceLevel.IN_VITRO,
                      EvidenceLevel.IN_VITRO_INDEPENDENT_REPLICATION, EvidenceLevel.EX_VIVO,
                      EvidenceLevel.ANIMAL_MODEL}


def grade_evidence(
    n_in_vitro_experiments: int,
    reproducibility_status: ReproducibilityStatus | None,
    reproduced_direction: str | None,
    external: list[ExternalEvidence] | None = None,
    trials: list[ClinicalTrialRecord] | None = None,
) -> dict:
    items: list[dict] = []
    preclinical: EvidenceLevel | None = None

    def bump(level: EvidenceLevel) -> None:
        nonlocal preclinical
        if preclinical is None or EVIDENCE_LEVEL_RANK[level] > EVIDENCE_LEVEL_RANK[preclinical]:
            preclinical = level

    if n_in_vitro_experiments > 0:
        bump(EvidenceLevel.IN_VITRO)
        items.append(dict(level=EvidenceLevel.IN_VITRO.value,
                          description=f"{n_in_vitro_experiments} in-vitro combination "
                                      "experiment(s)", finding="measured"))
    if reproducibility_status == ReproducibilityStatus.REPRODUCED:
        bump(EvidenceLevel.IN_VITRO_INDEPENDENT_REPLICATION)
        items.append(dict(level=EvidenceLevel.IN_VITRO_INDEPENDENT_REPLICATION.value,
                          description=f"Independent in-vitro replication (direction: "
                                      f"{reproduced_direction})", finding="supports"))
    computational = []
    clinical_outcome: EvidenceLevel | None = None
    contradicting = []
    for e in external or []:
        item = dict(level=e.level.value, description=e.description, finding=e.finding,
                    citation=e.citation, is_synthetic=e.is_synthetic)
        items.append(item)
        if e.level == EvidenceLevel.COMPUTATIONAL_PREDICTION:
            computational.append(item)
            continue
        if e.finding == "contradicts":
            contradicting.append(item)
            continue
        if e.finding != "supports":
            continue
        if e.level in PRECLINICAL_LEVELS:
            bump(e.level)
        elif e.level != EvidenceLevel.CLINICAL_TRIAL_REGISTERED and (
                clinical_outcome is None or
                EVIDENCE_LEVEL_RANK[e.level] > EVIDENCE_LEVEL_RANK[clinical_outcome]):
            clinical_outcome = e.level
    registered = [t.nct_id for t in trials or []]
    return {
        "highest_preclinical_level": preclinical.value if preclinical else None,
        "clinical_registration": {"n_registered_trials": len(registered),
                                  "nct_ids": registered,
                                  "note": "Registration is not evidence of efficacy."},
        "highest_clinical_outcome_level": clinical_outcome.value if clinical_outcome else None,
        "computational_predictions": computational,
        "contradicting_evidence": contradicting,
        "items": items,
    }
