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

SynergyFinder itself (R) was not available in the development environment, so
cross-software numeric comparison for Loewe/ZIP has not been performed; agreement is
established against analytically defined null surfaces instead.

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
* Loewe/ZIP numeric agreement with SynergyFinder on shared real matrices.
* DrugComb/DrugCombDB/Sanger adapters on real downloads (sources unreachable here; column
  mappings must be verified on first import).
