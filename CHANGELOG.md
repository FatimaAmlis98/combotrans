# Changelog

## Unreleased
* Database: Alembic migrations (`combotrans db current|upgrade|history`). Revision 0001 is
  the schema 1.0 baseline; existing databases are stamped and upgraded with their data.
  Revision 0002 (schema 1.1) makes names, labels and free-text columns unbounded `TEXT`:
  PostgreSQL rejected values over the old `VARCHAR` widths (DrugCombDB lists drug names of
  up to 184 characters), which SQLite had silently accepted.
* Database: measurements load in insertion order on every backend (PostgreSQL returned
  them unordered); `is_synthetic`/`is_duplicate` load as booleans on SQLite; timestamps are
  reported in UTC on SQLite as on PostgreSQL.
* PostgreSQL is now tested (CI job with a PostgreSQL 16 service); driver in the optional
  `postgres` extra. `COMBOTRANS_AUTO_MIGRATE=0` leaves schema changes to `combotrans db upgrade`.
* PK label curation: DailyMed fallback; special-population and non-standard-dose flags.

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
