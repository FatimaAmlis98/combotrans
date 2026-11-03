"""Core data models.

Two representations are used deliberately:

* **Tabular measurements** (one row per well / measurement) are held in a pandas DataFrame
  that follows :data:`MEASUREMENT_SCHEMA`. Dose-response analysis is inherently tabular and
  this keeps the numerical code vectorised.
* **Entities and results** (drugs, cell lines, PK records, assessments) are Pydantic models,
  which give validation, explicit optional fields and JSON serialisation for the API and
  reports.

The original source value of every harmonised field is retained (``*_original`` columns).
"""

from __future__ import annotations

from datetime import date
from typing import Any

from pydantic import BaseModel, ConfigDict, Field, field_validator

from combotrans.core.enums import (
    ModelType,
    PKParameter,
)

# ---------------------------------------------------------------------------
# Canonical measurement schema
# ---------------------------------------------------------------------------
#: column -> (dtype kind, required, description)
MEASUREMENT_SCHEMA: dict[str, tuple[str, bool, str]] = {
    "measurement_id": ("str", True, "Unique row identifier"),
    "dataset_id": ("str", True, "Dataset the row was imported from (manifest key)"),
    "study_id": ("str", True, "Study / screen identifier within the dataset"),
    "experiment_id": ("str", True, "One dose-response block (one drug pair x one model x one run)"),
    "publication": ("str", False, "Publication identifier (PMID/DOI) if known"),
    "laboratory": ("str", False, "Laboratory / screening centre"),
    "parent_dataset": ("str", False, "Upstream dataset this record was derived from"),
    "bio_replicate": ("str", False, "Biological replicate label"),
    "tech_replicate": ("str", False, "Technical replicate label"),
    "plate": ("str", False, "Plate identifier"),
    "batch": ("str", False, "Batch identifier"),
    "assay": ("str", False, "Readout assay (e.g. CellTiter-Glo, SRB)"),
    "cell_line": ("str", True, "Canonical cell-line name"),
    "cell_line_original": ("str", True, "Cell-line name as given by the source"),
    "model_type": ("str", True, "cancer | normal | unknown"),
    "tissue": ("str", False, "Tissue of origin"),
    "cancer_type": ("str", False, "Cancer type"),
    "drug_a": ("str", True, "Canonical drug A name (empty for vehicle control)"),
    "drug_a_original": ("str", False, "Drug A as given by the source"),
    "drug_b": ("str", False, "Canonical drug B name (empty for monotherapy of A)"),
    "drug_b_original": ("str", False, "Drug B as given by the source"),
    "conc_a_um": ("float", True, "Drug A concentration in micromolar"),
    "conc_b_um": ("float", True, "Drug B concentration in micromolar"),
    "conc_a_original": ("str", False, "Original concentration value + unit for drug A"),
    "conc_b_original": ("str", False, "Original concentration value + unit for drug B"),
    "schedule": ("str", True, "Treatment schedule (see Schedule enum)"),
    "duration_h": ("float", False, "Exposure duration in hours"),
    "response_type": ("str", True, "Representation of the original response"),
    "response_original": ("float", True, "Response value as given by the source"),
    "inhibition": ("float", True, "Fractional inhibition relative to vehicle (0 = none, 1 = full)"),
    "control_type": ("str", True, "none | vehicle | positive | untreated"),
    "is_synthetic": ("bool", True, "True for synthetic demonstration data"),
}

MEASUREMENT_COLUMNS: list[str] = list(MEASUREMENT_SCHEMA)
REQUIRED_MEASUREMENT_COLUMNS: list[str] = [c for c, (_, req, _) in MEASUREMENT_SCHEMA.items() if req]

SYNTHETIC_LABEL = "SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL EVIDENCE"


class _Base(BaseModel):
    model_config = ConfigDict(extra="forbid", use_enum_values=False)


class Drug(_Base):
    canonical_name: str
    synonyms: list[str] = Field(default_factory=list)
    chembl_id: str | None = None
    pubchem_cid: int | None = None
    drugbank_id: str | None = None
    nsc_id: str | None = None
    salt_form: str | None = None
    parent_canonical_name: str | None = None  # parent compound for salt forms
    inchikey: str | None = None
    molecular_weight: float | None = None  # g/mol, of the form actually dosed
    molecular_weight_source: str | None = None
    is_synthetic: bool = False

    @field_validator("molecular_weight")
    @classmethod
    def _positive_mw(cls, v: float | None) -> float | None:
        if v is not None and v <= 0:
            raise ValueError("molecular_weight must be positive")
        return v


class CellLine(_Base):
    canonical_name: str
    synonyms: list[str] = Field(default_factory=list)
    depmap_id: str | None = None
    cellosaurus_accession: str | None = None
    tissue: str | None = None
    cancer_type: str | None = None
    model_type: ModelType = ModelType.UNKNOWN
    is_synthetic: bool = False


class PKRecord(_Base):
    """A single human pharmacokinetic observation with full provenance.

    Values are stored as reported (``value`` + ``unit``) and normalised later; there is no
    default value for any parameter.
    """

    record_id: str
    drug: str  # canonical drug name
    parameter: PKParameter
    value: float
    unit: str
    dose: str | None = None
    route: str | None = None
    regimen: str | None = None  # e.g. "1250 mg QD, steady state"
    dosing_interval_h: float | None = None
    steady_state: bool | None = None
    population: str | None = None
    n_subjects: int | None = None
    variability_cv_percent: float | None = None
    matrix: str = "plasma"  # plasma | serum | blood | tumour | csf ...
    active_metabolite: str | None = None
    source_type: str  # label | publication | regulatory_review | database
    source_citation: str
    source_url: str | None = None
    accessed: date | None = None
    is_synthetic: bool = False
    notes: str | None = None


class ClinicalTrialRecord(_Base):
    nct_id: str
    title: str
    phases: list[str] = Field(default_factory=list)
    overall_status: str | None = None
    conditions: list[str] = Field(default_factory=list)
    interventions: list[str] = Field(default_factory=list)
    has_results: bool = False
    source_url: str
    accessed: date | None = None


class DatasetManifestEntry(_Base):
    dataset_id: str
    name: str
    provider: str
    official_url: str | None = None
    access_date: date | None = None
    version: str | None = None
    publication: str | None = None
    license: str | None = None
    raw_files: dict[str, str] = Field(default_factory=dict)  # filename -> sha256
    records_imported: int = 0
    records_rejected: int = 0
    schema_version: str = "1.0"
    processing_history: list[dict[str, Any]] = Field(default_factory=list)
    is_synthetic: bool = False
