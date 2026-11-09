# Implementation walkthrough

For each module: the problem, why it matters scientifically, files, data in/out,
calculations, assumptions, tests, and how to run it alone. Paths are relative to
`src/combotrans/`.

---

## 1. Core models and provenance (`core/`)
* **Problem.** Every module must agree on what a measurement, drug, PK record or result is,
  and every result must be traceable.
* **Why.** Inconsistent representations silently corrupt cross-study comparisons.
* **Files.** `enums.py` (controlled vocabularies — every "missing" state is explicit),
  `models.py` (`MEASUREMENT_SCHEMA`, `Drug`, `CellLine`, `PKRecord`, `ClinicalTrialRecord`,
  `DatasetManifestEntry`), `provenance.py` (SHA-256, `ProcessingStep`,
  `AnalysisProvenance`, `provenance_for`), `exceptions.py`.
* **In/out.** Pure definitions; `provenance_for(analysis, method, df, params)` →
  provenance with dataset/experiment ids and an input fingerprint.
* **Tests.** Exercised throughout; manifests in `test_harmonization_ingestion.py`.

## 2. Harmonisation (`harmonization/`)
* **Problem.** Drugs, cell lines, units, schedules and pair order vary between sources.
* **Why.** Merging different drugs or mis-scaling units invalidates every downstream result.
* **Files.** `units.py` (to µM; mass→molar only with MW; AUC and time), `drug_normalization.py`
  (exact key matching, ambiguity reported, salt→parent), `cell_line_normalization.py`
  (punctuation-insensitive key, ambiguity reported), `schedules.py`, `concentration.py`
  (vectorised conversion, response→inhibition), `deduplication.py` (pair orientation,
  combination ids, duplicates, fingerprints), `pipeline.py` (`harmonize`).
* **Flow.** `ColumnMapping.apply` → row validation (rejected rows with reasons) → id mapping
  → unit/response conversion → schedule/control inference → orientation → experiment ids →
  duplicate flags → `HarmonizationResult(data, rejected, mapping reports, steps)`.
* **Assumptions.** Blank drug ⇒ concentration 0; (0,0) ⇒ vehicle; response_type must be stated.
* **Tests.** `tests/unit/test_units.py`, `test_normalization.py`, `test_harmonization_ingestion.py`.
* **Run.** `from combotrans.harmonization.pipeline import harmonize`.

## 3. Ingestion (`ingestion/`)
* **Files.** `generic_upload.py` (format detection, immutable raw storage, `import_file`),
  `manifest.py`, `download.py` (checksum-verified downloads; manual sources raise with
  instructions), `nci_almanac.py` (streaming filtered reader, VALID handling, NCI
  expectations kept for validation), `drugcomb.py`, `drugcombdb.py` (manual import, parent
  dataset tagging), `pharmacokinetics.py` (citation-required PK tables, profiles).
* **Run.** `combotrans data import --file x.csv`; `combotrans datasets download nci_almanac`.
* **Tests.** `test_harmonization_ingestion.py`, `tests/integration/test_almanac_adapter.py`.

## 4. Quality control (`quality/`)
* **Problem.** Analyses on flawed data give confident but wrong answers.
* **Files.** `data_quality.py` (`run_quality`), `dose_matrix_qc.py` (design, coverage,
  per-analysis suitability), `replicate_qc.py` (CV, correlations, modified-z outliers),
  `control_qc.py` (vehicle/positive, Z′), `batch_effects.py` (dose-adjusted Kruskal–Wallis),
  `models.py` (`QCWarning` with what/why/affected/correction).
* **Out.** `QualityReport`; `MatrixQC.status(analysis)` is consumed by the efficacy engine.
* **Tests.** `tests/unit/test_quality.py`. **Run.** `combotrans quality run --demo`.

## 5. Efficacy (`efficacy/`)
* **Problem.** Quantify absolute activity and interaction against stated nulls.
* **Files.** `matrix.py` (block extraction from both source styles, study-scoped
  replicates, derived copies excluded), `dose_response.py` (4PL with censored IC50),
  `bliss.py`, `hsa.py`, `loewe.py`, `zip.py`, `uncertainty.py` (replicate bootstrap),
  `comparison.py` (disagreement), `engine.py` (`run_efficacy`, `efficacy_status`).
* **Flow.** matrix → QC suitability → monotherapy fits → each permitted metric → bootstrap
  → efficacy summary → metric comparison → status with reasons.
* **Tests.** `tests/scientific_validation/test_synergy_references.py`, regression snapshot.
* **Run.** `combotrans efficacy run -c DEMO-01+DEMO-02 --demo`.

## 6. Exposure compatibility (`pharmacokinetics/`)
* **Problem.** Is activity seen at concentrations humans actually reach?
* **Files.** `exposure.py` (normalise and select PK, unbound derivation), `unbound_fraction.py`,
  `concentration_comparison.py` (effective cells, ratios, limiting ratio), `pk_models.py`
  (one-compartment functions, profile time-above, AUC), `duration.py`, `compatibility.py`
  (`assess_exposure`, coverage report), `label_curation.py` (openFDA label candidates for
  curators; never writes PK values), `review_package.py` (draft rows + PubChem molecular
  weights for review; never read by analyses).
* **Assumptions/limits.** See statistical methods §6. Missing PK ⇒ insufficient.
* **Tests.** `tests/unit/test_pharmacokinetics.py`. **Run.** `combotrans exposure assess -c … --demo`.

## 7. Selectivity (`selectivity/`)
* **Files.** `normal_models.py`, `selectivity_index.py` (comparability, censoring bounds),
  `response_comparison.py` (shared grid Δ, bootstrap CI), `toxicity_evidence.py` (specific
  missing-experiment statements), `engine.py` (`assess_selectivity`).
* **Tests.** `tests/unit/test_selectivity.py`.

## 8. Reproducibility (`reproducibility/`)
* **Files.** `study_matching.py` (experiments, match categories, related context),
  `experiment_independence.py` (dependence graph → units), `meta_analysis.py` (DL + HKSJ),
  `heterogeneity.py`, `sensitivity.py`, `engine.py` (`assess_reproducibility`).
* **Tests.** `tests/unit/test_reproducibility.py`, `test_meta_analysis_reference.py`.

## 9. Biological context (`biology/`)
* **Files.** `http.py` (cached, rate-limited client with provenance), `chembl.py`,
  `pathways.py` (Reactome), `clinical_trials.py`, `depmap.py`, `targets.py`,
  `molecular_context.py` (direct vs inferred statements with caveats).
* **Tests.** `tests/unit/test_biology.py` (mock transports).

## 10. Evidence integration (`evidence/`)
* **Files.** `dimensions.py` (module results → `DimensionAssessment` with completeness,
  uncertainty, conflicts), `integration.py` (direction tables, rules R0–R6, interpretation),
  `evidence_grading.py`, `gap_detection.py` (counterfactual ranking), `recommendations.py`,
  `evidence_graph.py`, `uncertainty.py`, `models.py`.
* **Tests.** `tests/unit/test_evidence.py`, `tests/integration/test_workflow.py`.

## 11. Workflow, reporting, database, interfaces
* `workflow.py`: `Workspace` (processed vs demo data + reference tables) and
  `assess_combination` (all modules → `CombinationAnalysis`).
* `reporting/`: JSON (NaN-safe), CSV zip, PDF; `generate_report` registers in the database.
* `database/`: schema, `init_db`, repositories.
* `cli.py`, `api/`, `app/` (dashboard): interfaces only.
* `demo.py`: synthetic six-scenario dataset.

## 12. Validation script
`scripts/validate_almanac.py` implements endpoints V1–V4 of the pre-specified protocol.
