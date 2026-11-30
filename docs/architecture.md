# Architecture

**Principle:** the scientific engine (`src/combotrans`) is independent of every interface.
The CLI, API, dashboard and reports call the same functions; no calculation lives in a
Streamlit page or route.

```
            ┌─────────── interfaces ───────────┐
 CLI (Typer)   REST API (FastAPI)   Dashboard (Streamlit)   Reports (PDF/CSV/JSON)
      └──────────────┬──────────────────┴──────────────┬──────────┘
                     ▼                                 ▼
             workflow.py  (Workspace, assess_combination)
                     │
  ┌──────────┬───────┴──────┬─────────────┬────────────────┬──────────────┐
  quality   efficacy   pharmacokinetics   selectivity   reproducibility   biology
  └──────────┴──────────────┴──────┬──────┴────────────────┴──────────────┘
                                   ▼
                     evidence (dimensions → rules → gaps → graph)
                                   ▲
   ingestion (adapters, manifests) → harmonization (ids, units, schedules) → core models
                                   │
                 data/{raw,interim,processed,reference,manifests}  ·  database (SQLAlchemy)
```

| Package | Responsibility |
|---|---|
| `core` | enums (controlled vocabularies), Pydantic models, canonical schema, exceptions, provenance |
| `ingestion` | source adapters (NCI-ALMANAC, DrugComb, DrugCombDB, generic), downloads, manifests, PK tables |
| `harmonization` | drug/cell-line registries (exact, ambiguity-aware), unit conversion, schedules, pair orientation, duplicates, pipeline |
| `quality` | QC engine and per-analysis suitability |
| `efficacy` | dose-matrix extraction, 4PL, Bliss/HSA/Loewe/ZIP, bootstrap, metric comparison, engine |
| `pharmacokinetics` | PK normalisation, unbound derivation, exposure ratios, duration models, compatibility rules |
| `selectivity` | normal-model discovery, SI, combination comparison, missing-evidence statements |
| `reproducibility` | study matching, independence graph, meta-analysis, heterogeneity, sensitivity |
| `biology` | cached HTTP, ChEMBL, Reactome, ClinicalTrials.gov, DepMap, Cellosaurus (cell-line identity), molecular context |
| `evidence` | dimension assessments, decision rules, grading, gaps, recommendations, provenance graph |
| `reporting` | JSON/CSV/PDF writers and report registry |
| `database` | schema, engine/session, repositories (SQLite default, PostgreSQL via URL) |
| `api` | FastAPI app, routes, workspace cache |

## Data layers
`raw` (unchanged files, SHA-256 in manifest, never overwritten) → `interim` (rejected rows,
mapping reports, side tables) → `processed` (canonical CSV per dataset) → analyses.
`reference` holds curated registries and PK. `demo` holds synthetic data only.

## Configuration
Scientific thresholds live in versioned YAML (`configs/`); deployment settings in
environment variables (`.env.example`). The evidence rule-set version is recorded in every
assessment.

## Concurrency
API endpoints are synchronous and executed in FastAPI's thread pool. One translational
assessment takes seconds (bootstrap size is a parameter), so no job queue was added;
batch processing uses `combotrans translational assess --all`.

## Database
Tables: `datasets`, `measurements`, `analyses` (JSON results), `reports`, `schema_info`
(plus Alembic's `alembic_version`). SQLite by default; PostgreSQL via
`COMBOTRANS_DATABASE_URL=postgresql+psycopg://…` with `pip install "combotrans[postgres]"`.

The schema is managed by Alembic migrations in `database/migrations/versions/`
(current schema 1.1, revision 0002):

| Revision | Schema | Change |
|---|---|---|
| 0001 | 1.0 | Baseline: the tables exactly as `create_all` built them before migrations |
| 0002 | 1.1 | Names, labels and free text become unbounded `TEXT` (PostgreSQL rejected DrugCombDB drug names over 128 characters) |

`init_db()` checks the schema once per URL per process: an empty database is migrated to
the latest revision; a pre-migration 1.0 database is stamped at 0001 and then migrated; a
database migrated by a newer ComboTrans is refused rather than downgraded. Set
`COMBOTRANS_AUTO_MIGRATE=0` on shared servers so only `combotrans db upgrade` changes the
schema. `load_measurements` returns rows in insertion order (`ORDER BY id`) with boolean
flags as `bool` and timestamps in UTC on both backends.
