"""Result containers for the quality-control engine."""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel, Field

from combotrans.core.enums import DesignType, Severity, Suitability


class QCWarning(BaseModel):
    """A single QC finding. Every warning explains what, why, which analyses, and how to fix."""

    code: str
    severity: Severity
    scope: str  # dataset id, experiment id or block label
    detected: str
    why_it_matters: str
    affected_analyses: list[str] = Field(default_factory=list)
    correction: str
    n_affected: int | None = None
    details: dict[str, Any] = Field(default_factory=dict)


class AnalysisSuitability(BaseModel):
    analysis: str
    status: Suitability
    reasons: list[str] = Field(default_factory=list)


class MatrixQC(BaseModel):
    block: str
    design: DesignType
    n_conc_a: int
    n_conc_b: int
    grid_completeness: float
    log_spacing_cv_a: float | None
    log_spacing_cv_b: float | None
    mono_a_points: int
    mono_b_points: int
    combination_points: int
    n_bio_replicates: int
    suitability: list[AnalysisSuitability]
    warnings: list[QCWarning] = Field(default_factory=list)

    def status(self, analysis: str) -> Suitability:
        for s in self.suitability:
            if s.analysis == analysis:
                return s.status
        return Suitability.NOT_SUPPORTED


class QualityReport(BaseModel):
    dataset_ids: list[str]
    n_records: int
    overall_status: Suitability
    warnings: list[QCWarning]
    missingness: list[dict[str, Any]]
    replicate_summary: dict[str, Any]
    control_summary: dict[str, Any]
    duplicate_summary: dict[str, Any]
    batch_summary: dict[str, Any]
    matrices: list[MatrixQC]
    contains_synthetic_data: bool = False

    def counts(self) -> dict[str, int]:
        out = {s.value: 0 for s in Severity}
        for w in self.warnings:
            out[w.severity.value] += 1
        for m in self.matrices:
            for w in m.warnings:
                out[w.severity.value] += 1
        return out
