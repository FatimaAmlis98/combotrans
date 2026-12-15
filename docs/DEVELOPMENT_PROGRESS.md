# Development progress

Legend: ✅ done · ⚠️ partial · ❌ not done. "Validated" means checked against an external
reference or real data, not just unit-tested.

| Phase / module | Implemented | Tested | Validated | Documented | Notes |
|---|---|---|---|---|---|
| 0 Repository & environment | ✅ | ✅ | — | ✅ | Built in `combo-trans/` of a multi-project repository; moved to its own repository (with history) on 2026-11-15 |
| 1 Core models, harmonisation, provenance, database | ✅ | ✅ | ✅ (via ALMANAC V1/V2) | ✅ | SQLite and PostgreSQL 16 tested (CI service container); Alembic migrations (schema 1.1) |
| 2 Public dataset integration | ⚠️ | ✅ | ✅ NCI-ALMANAC; Sanger anchored summaries; DrugCombDB (dose level) | ✅ | DrugComb: manual-import adapter with unverified default mapping (hosts unreachable) |
| 3 QC engine | ✅ | ✅ | ⚠️ | ✅ | Thresholds are heuristics; the synergy threshold (10 pp) was checked against a re-screen (V9) |
| 4 Efficacy engine | ✅ | ✅ | ✅ analytic references; Bliss vs NCI; cross-checked vs `synergy` package | ✅ | SynergyFinder (R) itself not run; Loewe 1e-6 criterion missed due to reference-solver tolerance (documented) |
| 5 PK compatibility | ✅ | ✅ | ⚠️ analytic only | ✅ | 9 real drugs with curated, label-verified PK (Cmax for 6, unbound Cmax for 5); openFDA/DailyMed label curation aid |
| 6 Selectivity | ✅ | ✅ | ⚠️ synthetic only | ✅ | No real normal-model combination data exists publicly; a labelled single-drug toxicity PROXY (ChEMBL, H2-proxy §2h) is the only normal-cell input integrated |
| 7 Reproducibility | ✅ | ✅ | ✅ meta-analysis vs statsmodels | ✅ | |
| 8 Biological context | ✅ | ✅ (mocked) | ⚠️ DepMap 24Q4 imported for the NCI-60 panel (41/60 lines with CRISPR data) | ✅ | Live API tests optional (`COMBOTRANS_LIVE_TESTS=1`); cell lines matched by Cellosaurus RRID |
| 9 Evidence integration & gaps | ✅ | ✅ | ❌ vs clinical outcomes | ✅ | Rules versioned (1.0.0) |
| 10 Dashboard & API | ✅ | ✅ (AppTest, TestClient) | — | ✅ | Screenshots checked manually |
| 11 Independent validation | ⚠️ | ✅ | V1/V2 met; V5–V10 done | ✅ | Formal H3 run on DrugCombDB (validation §2i: held-out synergy concordance 16 % and 7 %, I² 52 %; replicated vs single-unit not estimable); earlier descriptive H3: cross-laboratory κ ≈ 0 (V5 ALMANAC vs Sanger 0.02; V7 ALMANAC vs O'Neil −0.006) against a within-laboratory κ of 0.45 (V8, Sanger original vs validation screen); H1 and H4 run on ALMANAC (§2f, §2g); H2 reframed as a labelled single-drug toxicity proxy (§2h), re-run with a model-free cancer potency in §2j (318 matrices, 6 pairs, ρ = 0.20, CI −0.10 to 0.50: no association detectable), with H2 itself still needing normal-model combination matrices that no public source has |
| 12 Release | ✅ | ✅ | — | ✅ | Docker image built and API smoke-tested in GitHub Actions (no Docker daemon in the dev container); clean non-editable install verified |

## Acceptance checklist
Repository: code, docs and CI committed; no secrets. **New repository not created**
(permission). Scientific engine: all listed capabilities implemented and tested; PK and
selectivity operate "where supported" and report insufficiency otherwise. Application:
dashboard, API, upload, PDF/CSV/JSON exports working. Scientific validation: reference
tests, unit and integration tests pass; independent validation documented; limitations
documented; no fabricated conclusions (synthetic data labelled throughout).
