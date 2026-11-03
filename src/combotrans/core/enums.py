"""Controlled vocabularies used throughout ComboTrans.

Every status that leaves the scientific engine is one of these enumerations, so that
missing evidence is always represented explicitly (``INSUFFICIENT_*`` / ``UNKNOWN``) and
never collapses into a favourable default.
"""

from __future__ import annotations

from enum import StrEnum


class ModelType(StrEnum):
    CANCER = "cancer"
    NORMAL = "normal"  # non-malignant model (primary cells, immortalised normal lines)
    UNKNOWN = "unknown"


class ReplicateType(StrEnum):
    BIOLOGICAL = "biological"
    TECHNICAL = "technical"


class ControlType(StrEnum):
    NONE = "none"  # treated well
    VEHICLE = "vehicle"
    POSITIVE = "positive"
    UNTREATED = "untreated"


class ResponseType(StrEnum):
    """What the stored ``response`` column represents before conversion to inhibition."""

    INHIBITION_FRACTION = "inhibition_fraction"  # 0 = no effect, 1 = complete inhibition
    INHIBITION_PERCENT = "inhibition_percent"
    VIABILITY_FRACTION = "viability_fraction"  # fraction of vehicle control
    VIABILITY_PERCENT = "viability_percent"
    NCI_PERCENT_GROWTH = "nci_percent_growth"  # NCI-60 growth %, can be negative (cytotoxic)


class Schedule(StrEnum):
    SIMULTANEOUS = "simultaneous"
    A_THEN_B = "a_then_b"
    B_THEN_A = "b_then_a"
    SEQUENTIAL_UNSPECIFIED = "sequential_unspecified"
    OVERLAPPING = "overlapping"
    UNKNOWN = "unknown"


class DesignType(StrEnum):
    FULL_MATRIX = "full_matrix"
    ANCHORED = "anchored"  # one drug at very few fixed concentrations
    FIXED_RATIO = "fixed_ratio"  # diagonal / constant ratio design
    SPARSE = "sparse"
    SINGLE_POINT = "single_point"
    MONOTHERAPY_ONLY = "monotherapy_only"


class Severity(StrEnum):
    INFO = "info"
    WARNING = "warning"
    CRITICAL = "critical"


class Suitability(StrEnum):
    SUPPORTED = "supported"
    LIMITED = "limited"
    NOT_SUPPORTED = "not_supported"


class SynergyMethod(StrEnum):
    BLISS = "bliss"
    HSA = "hsa"
    LOEWE = "loewe"
    ZIP = "zip"


class EfficacyStatus(StrEnum):
    SUPPORTED = "supported"  # meaningful absolute activity AND synergy beyond reference
    ACTIVE_NOT_SYNERGISTIC = "active_not_synergistic"
    SYNERGISTIC_LOW_ACTIVITY = "synergistic_low_activity"
    NOT_SUPPORTED = "not_supported"
    INSUFFICIENT_EVIDENCE = "insufficient_evidence"


class ExposureStatus(StrEnum):
    SUPPORTS_COMPATIBILITY = "supports_compatibility"
    SUGGESTS_INCOMPATIBILITY = "suggests_incompatibility"
    CONTEXT_DEPENDENT = "context_dependent"
    INSUFFICIENT_PK_EVIDENCE = "insufficient_pk_evidence"  # == UNKNOWN


class SelectivityStatus(StrEnum):
    SELECTIVE = "selective"
    NOT_SELECTIVE = "not_selective"
    CONTEXT_DEPENDENT = "context_dependent"
    NOT_COMPARABLE = "not_comparable"  # normal data exist but cannot be compared
    INSUFFICIENT_EVIDENCE = "insufficient_evidence"  # no normal-cell data


class ReproducibilityStatus(StrEnum):
    REPRODUCED = "reproduced"
    PARTIALLY_REPRODUCED = "partially_reproduced"
    CONTRADICTORY = "contradictory"
    SINGLE_STUDY = "single_study"
    INSUFFICIENT_EVIDENCE = "insufficient_evidence"


class MatchCategory(StrEnum):
    EXACT_REPLICATION = "exact_replication"
    SAME_PAIR_SAME_CELL_LINE = "same_pair_same_cell_line"
    SAME_PAIR_DIFFERENT_MODEL = "same_pair_different_model"
    SAME_PAIR_DIFFERENT_CONDITIONS = "same_pair_different_conditions"
    RELATED_CONTEXT_ONLY = "related_context_only"


class TranslationalCategory(StrEnum):
    STRONG = "strong_preclinical_translational_evidence"
    PROMISING_INCOMPLETE = "promising_but_incomplete_evidence"
    CONTEXT_DEPENDENT = "context_dependent_evidence"
    LIMITED_OR_CONFLICTING = "limited_or_conflicting_evidence"
    INSUFFICIENT = "insufficient_evidence"
    UNCLASSIFIED = "unclassified"


class EvidenceLevel(StrEnum):
    """Evidence hierarchy (ordered weakest → strongest). See docs/scientific_methodology.md."""

    COMPUTATIONAL_PREDICTION = "computational_prediction"
    IN_VITRO = "in_vitro"
    IN_VITRO_INDEPENDENT_REPLICATION = "in_vitro_independent_replication"
    EX_VIVO = "ex_vivo"
    ANIMAL_MODEL = "animal_model"
    CLINICAL_TRIAL_REGISTERED = "clinical_trial_registered"  # registration only, NOT an outcome
    EARLY_CLINICAL_OUTCOME = "early_clinical_outcome"
    LATE_CLINICAL_OUTCOME = "late_clinical_outcome"
    REGULATORY_APPROVAL = "regulatory_approval"


EVIDENCE_LEVEL_RANK: dict[EvidenceLevel, int] = {lvl: i for i, lvl in enumerate(EvidenceLevel)}


class PKParameter(StrEnum):
    CMAX_TOTAL = "cmax_total"
    CMAX_UNBOUND = "cmax_unbound"
    CSS_AVG_TOTAL = "css_avg_total"
    CMIN_TOTAL = "cmin_total"
    AUC_TOTAL = "auc_total"  # over a dosing interval unless stated
    AUC_UNBOUND = "auc_unbound"
    FRACTION_UNBOUND = "fraction_unbound"
    PROTEIN_BINDING = "protein_binding_percent"
    HALF_LIFE = "half_life"
    TMAX = "tmax"


class GapCategory(StrEnum):
    MISSING_PK = "missing_pk"
    MISSING_UNBOUND_EXPOSURE = "missing_unbound_exposure"
    MISSING_NORMAL_CELL = "missing_normal_cell"
    INSUFFICIENT_DOSE_COVERAGE = "insufficient_dose_coverage"
    MISSING_MONOTHERAPY_CONTROLS = "missing_monotherapy_controls"
    INSUFFICIENT_REPLICATION = "insufficient_replication"
    MISSING_SCHEDULE = "missing_schedule"
    INCONSISTENT_MODELS = "inconsistent_models"
    MISSING_BIOLOGICAL_CONTEXT = "missing_biological_context"
    CONFLICTING_EVIDENCE = "conflicting_evidence"
    UNCERTAIN_DRUG_IDENTITY = "uncertain_drug_identity"
    INCOMPLETE_PROVENANCE = "incomplete_provenance"
    EXPOSURE_INCOMPATIBILITY = "exposure_incompatibility"
    NONCOMPARABLE_SELECTIVITY = "noncomparable_selectivity"
