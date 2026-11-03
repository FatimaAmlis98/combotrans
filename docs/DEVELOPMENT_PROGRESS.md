# Development progress

Legend: ✅ done · ⚠️ partial · ❌ not done. "Validated" means checked against an external
reference or real data, not just unit-tested.

| Phase / module | Implemented | Tested | Validated | Documented | Notes |
|---|---|---|---|---|---|
| 0 Repository & environment | ✅ | ✅ | — | ✅ | Built in `combo-trans/` of the existing repo: creating a new repository was not permitted in this session |
| 1 Core models, harmonisation, provenance, database | ✅ | ✅ | ✅ (via ALMANAC V1/V2) | ✅ | SQLite tested; PostgreSQL supported via URL, not tested |
| 2 Public dataset integration | ⚠️ | ✅ | ✅ NCI-ALMANAC | ✅ | DrugComb/DrugCombDB/Sanger: manual-import adapters with unverified default mappings (sources unreachable) |
| 3 QC engine | ✅ | ✅ | ⚠️ | ✅ | Thresholds are heuristics |
| 4 Efficacy engine | ✅ | ✅ | ✅ analytic references; Bliss vs NCI; cross-checked vs `synergy` package | ✅ | SynergyFinder (R) itself not run; Loewe 1e-6 criterion missed due to reference-solver tolerance (documented) |
| 5 PK compatibility | ✅ | ✅ | ⚠️ analytic only | ✅ | 0 real drugs with curated PK |
| 6 Selectivity | ✅ | ✅ | ⚠️ synthetic only | ✅ | No real normal-model data integrated |
| 7 Reproducibility | ✅ | ✅ | ✅ meta-analysis vs statsmodels | ✅ | |
| 8 Biological context | ✅ | ✅ (mocked) | ⚠️ | ✅ | Live API tests optional (`COMBOTRANS_LIVE_TESTS=1`) |
| 9 Evidence integration & gaps | ✅ | ✅ | ❌ vs clinical outcomes | ✅ | Rules versioned (1.0.0) |
| 10 Dashboard & API | ✅ | ✅ (AppTest, TestClient) | — | ✅ | Screenshots checked manually |
| 11 Independent validation | ⚠️ | ✅ | V1/V2 met | ✅ | H1–H4 not testable with ALMANAC alone |
| 12 Release | ✅ | ✅ | — | ✅ | Docker image built and API smoke-tested in GitHub Actions (no Docker daemon in the dev container); clean non-editable install verified |

## Acceptance checklist
Repository: code, docs and CI committed; no secrets. **New repository not created**
(permission). Scientific engine: all listed capabilities implemented and tested; PK and
selectivity operate "where supported" and report insufficiency otherwise. Application:
dashboard, API, upload, PDF/CSV/JSON exports working. Scientific validation: reference
tests, unit and integration tests pass; independent validation documented; limitations
documented; no fabricated conclusions (synthetic data labelled throughout).
