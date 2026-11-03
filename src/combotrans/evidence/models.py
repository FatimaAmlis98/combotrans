"""Result models for the translational evidence engine."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, Field

from combotrans.core.enums import EvidenceLevel, GapCategory, TranslationalCategory

Direction = Literal["favourable", "unfavourable", "context_dependent", "insufficient"]


class DimensionAssessment(BaseModel):
    dimension: Literal["efficacy", "exposure", "selectivity", "reproducibility"]
    status: str
    direction: Direction
    rationale: list[str] = Field(default_factory=list)
    supporting_records: list[str] = Field(default_factory=list)
    completeness: float
    completeness_items: dict[str, bool] = Field(default_factory=dict)
    study_quality: str = "not assessed"
    uncertainty: list[str] = Field(default_factory=list)
    conflicts: list[str] = Field(default_factory=list)
    limitations: list[str] = Field(default_factory=list)


class EvidenceGap(BaseModel):
    category: GapCategory
    dimension: str
    description: str
    importance: int  # 3 high / 2 moderate / 1 low (scientific importance)
    feasibility: int  # 3 readily obtainable / 2 new experiment / 1 difficult
    could_change_conclusion: bool
    affects_current_assessment: bool
    recommendation: str = ""
    details: dict[str, Any] = Field(default_factory=dict)


class TranslationalAssessment(BaseModel):
    combination_id: str
    drug_a: str
    drug_b: str
    cell_line: str
    category: TranslationalCategory
    category_rationale: list[str]
    dimensions: dict[str, DimensionAssessment]
    evidence_completeness: float
    evidence_levels: dict[str, Any]
    gaps: list[EvidenceGap]
    interpretation: str
    rule_set_version: str
    contains_synthetic_data: bool
    disclaimer: str
    software_version: str
    analysis_timestamp: str
    synergy_only_rank_basis: dict[str, Any] = Field(default_factory=dict)


class ExternalEvidence(BaseModel):
    """Curated non-screen evidence (ex vivo, animal, clinical outcome, computational)."""

    evidence_id: str
    drug_a: str
    drug_b: str
    level: EvidenceLevel
    description: str
    finding: Literal["supports", "contradicts", "neutral", "not_reported"]
    citation: str
    is_synthetic: bool = False
