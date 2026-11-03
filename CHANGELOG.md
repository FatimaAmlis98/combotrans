# Changelog

## 0.1.0 — 2026-11-03 (first release)
* Core models, harmonisation, provenance, manifests, SQLite/PostgreSQL storage.
* QC engine; efficacy engine (4PL, Bliss, HSA, Loewe, ZIP, bootstrap, disagreement).
* PK exposure compatibility; selectivity; reproducibility with DL/HKSJ meta-analysis.
* Biological context clients (ChEMBL, Reactome, ClinicalTrials.gov, DepMap import).
* Evidence integration rules 1.0.0, evidence hierarchy, gap detection, recommendations,
  provenance graph.
* CLI, FastAPI, Streamlit dashboard, PDF/CSV/JSON reports.
* NCI-ALMANAC adapter and pre-specified validation (V1/V2 acceptance met).
* Synthetic six-scenario demonstration dataset.

Known limitations: see docs/limitations.md (no real PK shipped; DrugComb/DrugCombDB
adapters unverified on real downloads; H1–H4 not yet tested on real data).
