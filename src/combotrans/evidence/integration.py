"""Multidimensional translational evidence integration (no universal score).

Each of the four dimensions is mapped to one of four *directions* — favourable,
unfavourable, context_dependent, insufficient — by the explicit tables below. The overall
category is then assigned by ordered rules (first match wins):

R0  efficacy is insufficient (QC does not support analysis)        → UNCLASSIFIED
R1  more than ``max_insufficient_dimensions_for_classification``
    dimensions are insufficient                                    → INSUFFICIENT
R2  any dimension unfavourable (inactive, exposure incompatible,
    not selective, contradictory replication)                      → LIMITED_OR_CONFLICTING
R3  all four dimensions favourable                                 → STRONG
R4  any dimension context-dependent                                → CONTEXT_DEPENDENT
R5  efficacy favourable, others favourable or insufficient          → PROMISING_INCOMPLETE
R6  otherwise                                                      → INSUFFICIENT

Consequences by construction: strong efficacy cannot compensate for missing toxicity or PK
information (STRONG requires every dimension favourable); missing evidence is never
favourable; evidence completeness is reported separately from evidence quality.
"""

from __future__ import annotations

from combotrans.config import evidence_rules
from combotrans.core.enums import (
    EfficacyStatus,
    ExposureStatus,
    ReproducibilityStatus,
    SelectivityStatus,
    TranslationalCategory,
)
from combotrans.evidence.models import DimensionAssessment

EFFICACY_DIRECTION = {
    EfficacyStatus.SUPPORTED: "favourable",
    EfficacyStatus.ACTIVE_NOT_SYNERGISTIC: "context_dependent",
    EfficacyStatus.SYNERGISTIC_LOW_ACTIVITY: "context_dependent",
    EfficacyStatus.NOT_SUPPORTED: "unfavourable",
    EfficacyStatus.INSUFFICIENT_EVIDENCE: "insufficient",
}
EXPOSURE_DIRECTION = {
    ExposureStatus.SUPPORTS_COMPATIBILITY: "favourable",
    ExposureStatus.SUGGESTS_INCOMPATIBILITY: "unfavourable",
    ExposureStatus.CONTEXT_DEPENDENT: "context_dependent",
    ExposureStatus.INSUFFICIENT_PK_EVIDENCE: "insufficient",
}
SELECTIVITY_DIRECTION = {
    SelectivityStatus.SELECTIVE: "favourable",
    SelectivityStatus.NOT_SELECTIVE: "unfavourable",
    SelectivityStatus.CONTEXT_DEPENDENT: "context_dependent",
    SelectivityStatus.NOT_COMPARABLE: "insufficient",
    SelectivityStatus.INSUFFICIENT_EVIDENCE: "insufficient",
}


def reproducibility_direction(status: ReproducibilityStatus, reproduced_direction: str | None,
                              efficacy_status: EfficacyStatus) -> str:
    if status == ReproducibilityStatus.REPRODUCED:
        claims_synergy = efficacy_status in (EfficacyStatus.SUPPORTED,
                                             EfficacyStatus.SYNERGISTIC_LOW_ACTIVITY)
        if claims_synergy and reproduced_direction != "synergy":
            return "context_dependent"
        return "favourable"
    if status == ReproducibilityStatus.PARTIALLY_REPRODUCED:
        return "context_dependent"
    if status == ReproducibilityStatus.CONTRADICTORY:
        return "unfavourable"
    return "insufficient"


def classify(dims: dict[str, DimensionAssessment]) -> tuple[TranslationalCategory, list[str]]:
    max_insuff = evidence_rules()["categories"]["max_insufficient_dimensions_for_classification"]
    d = {k: v.direction for k, v in dims.items()}
    insufficient = [k for k, v in d.items() if v == "insufficient"]
    unfav = [k for k, v in d.items() if v == "unfavourable"]
    ctx = [k for k, v in d.items() if v == "context_dependent"]
    if d["efficacy"] == "insufficient":
        return TranslationalCategory.UNCLASSIFIED, [
            "R0: efficacy evidence is insufficient (data quality does not support synergy "
            "analysis); the combination is left unclassified."]
    if len(insufficient) > max_insuff:
        return TranslationalCategory.INSUFFICIENT, [
            f"R1: {len(insufficient)} dimensions lack sufficient evidence "
            f"({', '.join(insufficient)}); more than {max_insuff} allowed for classification."]
    if unfav:
        return TranslationalCategory.LIMITED_OR_CONFLICTING, [
            f"R2: unfavourable or conflicting evidence in: {', '.join(unfav)}."]
    if all(v == "favourable" for v in d.values()):
        return TranslationalCategory.STRONG, [
            "R3: all four dimensions (efficacy, exposure, selectivity, reproducibility) are "
            "favourable."]
    if ctx:
        extra = f" Missing: {', '.join(insufficient)}." if insufficient else ""
        return TranslationalCategory.CONTEXT_DEPENDENT, [
            f"R4: evidence is context-dependent in: {', '.join(ctx)}.{extra}"]
    if d["efficacy"] == "favourable":
        return TranslationalCategory.PROMISING_INCOMPLETE, [
            "R5: efficacy is favourable and no dimension is unfavourable, but evidence is "
            f"missing for: {', '.join(insufficient)}."]
    return TranslationalCategory.INSUFFICIENT, ["R6: no rule supports a stronger category."]


def interpretation_text(category: TranslationalCategory, dims: dict[str, DimensionAssessment],
                        drug_a: str, drug_b: str, cell_line: str, synthetic: bool) -> str:
    parts = []
    if synthetic:
        parts.append("[SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL EVIDENCE] ")
    parts.append(f"{drug_a} + {drug_b} in {cell_line}: {category.value.replace('_', ' ')}. ")
    for k in ("efficacy", "exposure", "selectivity", "reproducibility"):
        parts.append(f"{k.capitalize()}: {dims[k].status.replace('_', ' ')} "
                     f"({dims[k].direction.replace('_', ' ')}). ")
    parts.append("This is an assessment of preclinical evidence only; it is not a treatment "
                 "recommendation or a prediction of clinical benefit.")
    return "".join(parts)
