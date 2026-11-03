# Data dictionary

## Upload template (what users provide)

| Column | Required | Description |
|---|---|---|
| cell_line | yes | Cell-line name (mapped via the cell-line registry if present) |
| drug_a | yes* | Drug A name (*blank only for vehicle controls) |
| drug_b | no | Drug B (blank for monotherapy) |
| conc_a, conc_b | yes / no | Concentrations (blank conc with blank drug = 0) |
| conc_unit or conc_unit_a/conc_unit_b | yes | M, mM, µM/uM, nM, pM; mass units (ng/mL…) need MW in the drug registry |
| response | yes | Measured response |
| response_type | yes (column or option) | inhibition_fraction, inhibition_percent, viability_fraction, viability_percent, nci_percent_growth |
| schedule | recommended | simultaneous, a_then_b, b_then_a, sequential, overlapping, unknown |
| duration_h | recommended | Exposure duration (h) |
| assay | recommended | Readout (e.g. CellTiter-Glo) |
| bio_replicate, tech_replicate | recommended | Replicate labels (biological replicates are independent runs) |
| plate, batch | recommended | For control and batch QC |
| control_type | no | none, vehicle, positive, untreated (inferred for 0/0 rows) |
| model_type | no | cancer, normal (else from registry, else unknown) |
| study_id, experiment_id, publication, laboratory, parent_dataset, tissue, cancer_type | no | Provenance and context |

Custom files: provide a YAML mapping `{columns: {template_col: source_col}, constants: {...}}`.

## Canonical measurement table

Defined in `combotrans/core/models.py::MEASUREMENT_SCHEMA` — every harmonised record has
`measurement_id, dataset_id, study_id, experiment_id, publication, laboratory,
parent_dataset, bio_replicate, tech_replicate, plate, batch, assay, cell_line,
cell_line_original, model_type, tissue, cancer_type, drug_a, drug_a_original, drug_b,
drug_b_original, conc_a_um, conc_b_um, conc_a_original, conc_b_original, schedule,
duration_h, response_type, response_original, inhibition, control_type, is_synthetic`
plus `is_duplicate`. Original values are always preserved alongside harmonised ones.
Pairs are stored in canonical order (drug_a < drug_b); sequential schedules are swapped
consistently.

## Reference tables (`data/reference/`, demo equivalents in `data/demo/`)

| File | Columns |
|---|---|
| drugs.csv | canonical_name, synonyms (\|-separated), chembl_id, pubchem_cid, drugbank_id, nsc_id, salt_form, parent_canonical_name, inchikey, molecular_weight, molecular_weight_source, is_synthetic |
| cell_lines.csv | canonical_name, synonyms, depmap_id, cellosaurus_accession, tissue, cancer_type, model_type, is_synthetic |
| pk_curated.csv | record_id, drug, parameter, value, unit, dose, route, regimen, dosing_interval_h, steady_state, population, n_subjects, variability_cv_percent, matrix, active_metabolite, source_type, **source_citation (required)**, source_url, accessed, is_synthetic, notes |
| pk_profiles.csv | profile_id, drug, time_h, concentration, unit, regimen, population, source_citation, is_synthetic |
| drug_targets.csv | drug, gene_symbol, uniprot, action_type, source, source_id, is_synthetic |
| pathways.csv | uniprot, stId, name |
| gene_effects.csv | cell_line, depmap_id, gene, gene_effect, is_dependency |
| external_evidence.csv | evidence_id, drug_a, drug_b, level, description, finding (supports/contradicts/neutral/not_reported), citation, is_synthetic |
| clinical_trials.json | {"DRUG_A\|DRUG_B": [ClinicalTrialRecord, …]} |

PK `parameter` values: cmax_total, cmax_unbound, css_avg_total, cmin_total, auc_total,
auc_unbound, fraction_unbound, protein_binding_percent, half_life, tmax.

## Dataset manifest (`data/manifests/<dataset_id>.json`)
dataset_id, name, provider, official_url, access_date, version, publication, license,
raw_files {file: sha256}, records_imported, records_rejected, schema_version,
processing_history [steps with parameters, counts, timestamps, software version], is_synthetic.
