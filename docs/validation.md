# Validation

Validation is reported at three levels. Only what was actually run is claimed.

## 1. Reference tests of calculations (automated, `tests/scientific_validation`)

| Method | Reference | Result |
|---|---|---|
| Bliss | textbook values (0.5, 0.5 → 0.75); exact Bliss-null surface → 0; known +0.1 excess recovered exactly | pass |
| HSA | hand-computed matrices | pass |
| Loewe | analytic identical-drug values (f(a+b)); sham-combination surface < 0.5 pp; undefined above lower Emax | pass |
| ZIP | exact ZIP-null surface < 0.5 pp (free and fixed top); potency-shift surface positive | pass |
| Bootstrap | Bliss-null noisy replicates: CI covers 0 | pass |
| Random effects | DL τ², μ, SE, Q, Wald and HKSJ CIs vs statsmodels (rel. 1e-8); coverage simulation (400 replicates, true τ² = 0): HKSJ coverage within 92–98 % | pass |
| PK | one-compartment analytic values (half-lives, accumulation R = 2 at τ = t½, steady-state time above), trapezoid AUC, unit conversions | pass |
| Selectivity | identical cancer/normal responses → not selective; 100× shift → selective; missing → insufficient; mismatched assay/duration → not comparable | pass |

### Cross-implementation check (`tests/scientific_validation/test_cross_implementation.py`)

SynergyFinder (R) was not available, so Bliss, Loewe and ZIP were compared with the
independent Python package `synergy` 1.0.0 (Wooten et al., Bioinformatics 2021). Both
received identical monotherapy Hill curves, isolating the null-model calculations. Eight
blocks: six full-matrix demo blocks plus two analytic surfaces. Acceptance criteria were
written before running.

| Metric | Pre-specified criterion | Result | Met? |
|---|---|---|---|
| Bliss (fitted single-drug curves in both) | max \|Δ\| < 1e-6 pp | max 2.8e-14 pp | yes |
| Loewe | max \|Δ\| < 1e-6 pp | max 1.7e-4 pp | **no** — see below |
| ZIP | mean \|Δ\| < 1 pp and Spearman ρ > 0.99 | mean 0.0026–0.21 pp, ρ 0.9974–0.9998 on seven blocks; **0.995 pp** (ρ 0.9967) on DEMO-07+08 | yes (narrowly on one block) |

* **Loewe deviation.** `synergy` solves the Loewe equation with
  `scipy.optimize.minimize_scalar` at default tolerance (equation residual up to 3e-5);
  ComboTrans' Brent root has residual < 1e-9. The 1.7e-4 pp gap is therefore the reference
  solver's precision. The test now asserts the Loewe equation residual < 1e-8 directly and
  compares with `synergy` at 1e-3 pp. Undefined (above lower Emax) cells coincide exactly.
* **ZIP sensitivity.** On DEMO-07+08 — a block pooling two contradictory studies, which gives
  an irregular surface — the median difference is ~0 but four high-dose cells differ by
  4–15 pp because the two optimisers reach different directional fits. ZIP values in
  regions where directional fits are poorly constrained should be interpreted with care;
  this is now listed in the limitations.
* ComboTrans' *reported* Bliss uses observed monotherapy responses (SynergyFinder
  convention); `synergy` uses fitted curves, so the Bliss check evaluates ComboTrans' Bliss
  formula on the same fitted curves.

## 2. Independent real-data validation (NCI-ALMANAC)

Protocol: [validation_protocol.md](validation_protocol.md), committed before execution.
Script: `scripts/validate_almanac.py`. Results: `validation/results/almanac_validation.json`.

| Endpoint | Population | Result | Acceptance |
|---|---|---|---|
| V1 well-level Bliss vs NCI `EXPECTEDGROWTH` | 143,768 breast-panel combination wells with matched single agents (both PG > 0) | MAD 0.00011 PG units; max 0.0014; 100 % within 0.01; r = 0.99999999997 | **met** |
| V2 plate-level dose-matrix pipeline | 200 random plates (801 cells) | MAD 0.00011; max 0.0008; r = 0.99999999997 | **met** |

Interpretation: ComboTrans' ALMANAC harmonisation (identifier, molar→µM conversion,
growth→inhibition), monotherapy matching, matrix construction and Bliss expectation
reproduce NCI's independently computed expectations to reporting precision. This
validates data handling and the Bliss null; it does **not** validate translational
classifications.

### V3 coverage findings (descriptive)
* 373,161 records, 6 cell lines, 105 drugs, 5,234 pairs, 30,876 pair × cell-line blocks.
* QC on 300 random blocks: 281 full 3×3 grids, 17 sparse (5×5 partial), 2 anchored. Loewe/ZIP
  are *limited* for 298/300 and *not supported* for 2 — ALMANAC's 3-dose design is below
  the 4-dose recommendation for curve fitting.
* No non-malignant models; no curated PK; within-ALMANAC repeats share one publication and
  are therefore not independent studies (0 % of pair × cell-line blocks with ≥ 2 units).

### V4 hypotheses
H1–H4 cannot be tested with NCI-ALMANAC alone (no PK, no normal models, no independent
second study). This is a finding about evidence availability, reported as a limitation.

## 3. Workflow validation on synthetic scenarios

Six deterministic synthetic scenarios (`data/demo`, labelled synthetic) exercise every
branch; expected categories are asserted in `tests/integration/test_workflow.py` and numeric
outputs are frozen in `tests/regression/expected_demo.json`. These show the software does
what the rules state; they are **not** evidence about real combinations.

## 4. Not yet validated
* Translational categories against an external reference standard (e.g. combinations with
  documented clinical outcomes) — no such dataset was assembled.
* Numeric agreement with SynergyFinder (R) itself; the independent `synergy` package was used instead.
* DrugComb/DrugCombDB/Sanger adapters on real downloads (sources unreachable here; column
  mappings must be verified on first import).
