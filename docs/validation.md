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
H1, H2 and H4 cannot be tested with NCI-ALMANAC alone (no PK, no normal models). H3 was
examined descriptively with a second screen (V5 below).

## 2b. Cross-screen reproducibility (V5, pre-specified in Addendum A)

NCI-ALMANAC vs the independent Sanger breast anchored screen (Jaaks et al., Nature 2022).
Script `scripts/validate_cross_screen.py`; results `validation/results/cross_screen_*`.
Units: 203 drug pair × cell-line combinations (35 pairs, 6 cell lines; all ALMANAC blocks 3×3;
no ambiguous name matches).

**Re-run on the 2026-12-07 portal export (2026-12-24).** The figures below were first produced
on 2026-11-03 from a portal export whose bytes the GDSC portal no longer serves, and which is
not recoverable (`docs/data_sources.md`). V5 was therefore re-run unchanged on the current
export, which is now pinned by content rather than by bytes. **Every endpoint reproduced**: all
203 units, the same 35 pairs and 6 cell lines, ρ 0.21 (CI 0.08–0.34), 37 % agreement, κ 0.02,
2 / 82 and 2 / 3 replication, with Sanger effect values differing by at most 1.8 × 10⁻¹⁵ pp
(floating-point rounding from a different row order). The result file records the export's byte
digest and its content digest. The 162,840 rows V5 does not use were not compared, so the two
exports are not shown to be identical outside V5's 630 rows. The exploratory sensitivity below
was not re-run (it has no script); its per-unit Sanger values match the re-run to the same
tolerance.

| Endpoint | Result |
|---|---|
| Spearman ρ, ALMANAC top-dose Bliss vs Sanger ΔEmax | **0.21** (bootstrap 95 % CI 0.08–0.34) |
| Spearman ρ, ALMANAC mean Bliss (secondary) | 0.03 |
| Direction agreement (±10 pp) | 37 %; Cohen's κ = **0.02** |
| ALMANAC-synergistic units also synergistic in Sanger | **2 / 82 (2.4 %; Wilson 95 % CI 0.7–8.5 %)** |
| Sanger-synergistic units also synergistic in ALMANAC | 2 / 3 |

Direction table (rows ALMANAC, columns Sanger): additive 62/18/0, antagonism 28/12/1,
synergy 74/6/2 (additive/antagonism/synergy).

**Exploratory (not pre-specified) sensitivity.** In 50 / 203 units ALMANAC's top-dose cell
shows net cell kill (inhibition > 1), which is clipped in the Bliss expectation but not in
the observation, inflating apparent synergy. Clipping the observation too reduces
ALMANAC synergy calls from 82 to 41, but replication in Sanger remains 1 / 41 and ρ is
unchanged (0.21) (`cross_screen_units_exploratory.csv`).

**Interpretation.** Across two independent public screens, Bliss synergy calls for the same
drug pair in the same cell line agreed no better than chance, and apparent synergy in one
screen almost never replicated in the other. This is consistent with hypothesis H3's premise
(single-study synergy is weak evidence) but cannot be attributed to irreproducibility alone:
the screens differ in design (3×3 vs anchored 2 × 7), concentrations, readout (NCI-60 growth vs
viability), duration and metric definition (top-cell Bliss excess vs curve-level ΔEmax).
It supports ComboTrans' rule that a single evidence unit never counts as reproduced.

## 2c. DrugCombDB analyses (V6, V7; pre-specified in Addendum B)

Data: DrugCombDB `drugcombs_response.csv` (6,103,237 rows) and `drugcombs_scored.csv`,
downloaded from drugcombdb.denglab.org (SHA-256 in `validation/results/drugcombdb_validation.json`).
All four sources passed the vehicle rule (median zero-dose response 100 ± 10): ALMANAC
227,324 blocks (3×3 combinations), O'Neil 92,208 (4×4), CLOUD 40,160 (single point),
nih 2 (sham drug-with-itself blocks). Units were matched across sources by ComboTrans'
exact case/punctuation-insensitive keys (clarification recorded before effects were computed).

### V6 — ComboTrans vs DrugCombDB published scores (500 random O'Neil blocks)

| Score | Spearman ρ | Median \|Δ\| (pp) | Mean Δ, ComboTrans − DrugCombDB (pp) |
|---|---|---|---|
| HSA | 0.999999 | 0.003 | −0.0002 |
| Bliss | 0.968 | 0.06 | −0.92 |
| ZIP | 0.90 | 0.96 | +0.69 |
| Loewe | 0.80 (367 blocks; undefined elsewhere) | 1.66 | +2.30 |

The pre-stated expectation (ρ > 0.9 for Bliss and HSA) was met. The HSA match confirms that
the DrugCombDB import (block → cell line join, viability-percent conversion, matrix
assembly) is exact.

*Exploratory (not pre-specified):* all 165 blocks with Bliss \|Δ\| > 0.5 pp contain at least
one monotherapy viability outside 0–100 %; in blocks without such values the maximum \|Δ\| is
0.005 pp (rounding). The Bliss formulas therefore agree; the offset comes from ComboTrans
clipping monotherapy responses to [0, 1] in the Bliss expectation (a documented choice).
Loewe and ZIP depend on curve-fitting and on how undefined cells are handled, which explains
their lower agreement.

### V7 — Cross-source reproducibility on dose-level data (NCI-ALMANAC vs O'Neil)

594 drug pair × cell-line units were tested by two sources (all ALMANAC + O'Neil); study
effect = ComboTrans mean Bliss per source.

| Endpoint | Result |
|---|---|
| Spearman ρ between sources | **0.12** (bootstrap 95 % CI 0.05–0.20) |
| Direction agreement (±10 pp) | 82 %, Cohen's κ = **−0.006** |
| ALMANAC synergy calls also synergistic in O'Neil | **1 / 12** (Wilson 95 % CI 1.5–35 %) |
| O'Neil synergy calls also synergistic in ALMANAC | **1 / 34** (0.5–15 %) |
| ComboTrans reproducibility engine | 489 reproduced, 104 partially reproduced, 1 contradictory |

Direction table (rows ALMANAC, columns O'Neil; additive/antagonism/synergy): additive
486/22/32, antagonism 39/2/1, synergy 11/0/1.

**Interpretation.** The high raw agreement is almost entirely units that are additive in both
screens; agreement beyond chance is nil (κ ≈ 0) and synergy calls rarely replicate. The 489
"reproduced" engine statuses are by design: they record a consistently *additive* effect,
which the evidence integration does not treat as reproduced *synergy*. Together with V5
(ALMANAC vs Sanger, κ = 0.02), two independent comparisons — one on dose-level data with the
same metric in both sources — show that single-screen synergy calls are a weak basis for
prioritisation, supporting hypothesis H3's premise. The caveats of V5 (different designs,
concentrations, readouts and durations) apply here too.

## 2d. Within-laboratory replication (V8; pre-specified in Addendum C)

Sanger original vs validation anchored screens (Jaaks et al. 2022, figshare project 117084).
Unit: combination (anchor:library) × cell line × anchor concentration in both screens with the
same library concentration; effect = mean ΔEmax (pp) over plates. 9,154 units, 129
combinations, 96 cell lines (5,685 rows with two-drug anchors and 112 units with differing
library concentrations excluded). CIs are cluster bootstraps over combinations (2000
resamples, seed 20261114).

| Comparison | Spearman ρ (95 % CI) | Cohen's κ, ±10 pp (95 % CI) | Synergy replicated |
|---|---|---|---|
| **V8** original vs validation screen (same laboratory) | **0.66** (0.62–0.70) | **0.45** (0.41–0.48) | 60 % of original calls (55–64 %); 75 % of validation calls (72–78 %) |
| Replicate plates within the original screen (31,019 units with ≥ 2 plates) | 0.66 (0.65–0.67) | 0.44 (0.43–0.46) | 53 % (51–56 %) |
| V5 ALMANAC vs Sanger (different laboratories) | 0.21 | 0.02 | 2 / 82 |
| V7 ALMANAC vs O'Neil (different laboratories) | 0.12 | −0.006 | 1 / 12 |

Direction table (rows original, columns validation; antagonism/additive/synergy): antagonism
179/264/7, additive 257/4,374/675, synergy 29/1,344/2,025. Secondary endpoints: Sanger's own
`Synergy` flag, κ = 0.49 (86 % agreement); ΔIC50, ρ = 0.68.

**Pre-specified rule.** The lower 95 % bound of the V8 κ (0.41) exceeds the V5 and V7 κ, so
the low cross-laboratory agreement is reported as mainly due to **between-laboratory
differences** (assay, design, cell stocks, conditions) rather than to noise inherent in
single-screen synergy calls.

**Interpretation.**
* Re-screening within one laboratory agrees as well as replicate plates of the same screen
  (κ 0.45 vs 0.44): the second screen adds almost no discordance beyond plate-to-plate noise.
* Even so, single-measurement synergy calls are only moderately reliable: about half of the
  plate-level synergy calls (53 %) recur on a replicate plate. Replicates matter.
* Cross-laboratory agreement (κ ≈ 0) is far below this within-laboratory level, which is what
  ComboTrans' independence rules and reproducibility dimension are designed to expose.
* Caveats stated in advance: the validation combinations were selected from the original
  screen, so replication of original calls is biased downward (regression to the mean) and
  ρ may be reduced by range restriction; the two screens share laboratory, assay and design,
  so V8 is an approximate upper bound, not a cross-laboratory estimate.

Script: `scripts/validate_within_lab.py` (inputs: `combotrans datasets download
sanger_jaaks_original` and `sanger_jaaks_validation`, SHA-256 verified). Output committed:
`validation/results/within_lab_validation.json`. The per-unit table `within_lab_units.csv` is
written locally but not committed, because it reproduces a substantial part of the provider's
data; it is regenerated exactly from the checksummed inputs.

## 2e. Threshold calibration (V9) and replicates (V10); pre-specified in Addendum D

Same Sanger data and units as V8; cluster bootstrap over combinations (2000 resamples, seed
20261129).

### V9 — Synergy threshold against an independent re-screen (9,154 units)

| Threshold (pp) | Synergy calls (original) | Call repeated (> t) | Same direction (> 0) | κ (3 classes) |
|---|---|---|---|---|
| 5 | 4,907 | 0.69 (0.65–0.72) | 0.87 (0.84–0.89) | 0.38 (0.35–0.42) |
| 7.5 | 4,107 | 0.64 (0.60–0.68) | 0.89 (0.87–0.91) | 0.41 (0.38–0.44) |
| **10 (default)** | **3,398** | **0.60 (0.55–0.63)** | **0.91 (0.88–0.93)** | **0.45 (0.41–0.48)** |
| 12.5 | 2,713 | 0.56 (0.51–0.60) | 0.93 (0.91–0.95) | 0.46 (0.43–0.50) |
| 15 | 2,194 | 0.52 (0.47–0.57) | 0.94 (0.92–0.96) | 0.47 (0.44–0.51) |
| 20 | 1,397 | 0.47 (0.41–0.52) | 0.96 (0.94–0.97) | 0.47 (0.42–0.52) |
| 25 | 831 | 0.40 (0.32–0.46) | 0.96 (0.94–0.97) | 0.42 (0.36–0.48) |
| 30 | 475 | 0.33 (0.25–0.40) | 0.97 (0.95–0.99) | 0.38 (0.30–0.44) |

**Pre-specified decision.** No threshold meets the rule (direction replication clearly above
10 pp's while keeping ≥ 50 % of its calls: 20 pp and above improve direction replication but
keep ≤ 41 % of calls). The **10 pp default is consistent with the data** and is unchanged.

**Interpretation.** At 10 pp, 91 % of synergy calls point the same way on re-screening, but
only 60 % exceed 10 pp again: effect sizes shrink on re-measurement (regression to the
mean). Raising the threshold buys direction certainty at the cost of most calls; κ is flat
between 10 and 20 pp. Users needing high confidence in direction can raise
`synergy_threshold` knowing this trade-off.

### V10 — Do replicates improve synergy calls? (20,079 units with ≥ 3 plates, 1,867 combinations)

The third plate (by barcode) is held out; A = first plate alone, B = mean of the first two.

| Predictor | κ vs held-out plate | Synergy call repeated | Spearman ρ |
|---|---|---|---|
| A: one plate | 0.41 (0.38–0.43) | 0.50 (0.47–0.53) | 0.63 (0.61–0.64) |
| B: mean of two plates | 0.48 (0.46–0.50) | 0.61 (0.58–0.64) | 0.69 (0.68–0.70) |
| **B − A (paired)** | **+0.07 (0.06–0.08)** | **+0.11 (0.09–0.13)** | **+0.06 (0.06–0.07)** |

**Pre-specified interpretation.** The CI of the κ difference excludes 0: averaging two
replicates measurably improves the reliability of synergy calls. This is offered as
evidence for requiring ≥ 2 biological replicates for the "strong" category. That is a
rule-set change and has **not** been made; it is left to the user. Caveat: plates of one unit
may share a batch, so this is plate-to-plate rather than fully independent reliability.

Script: `scripts/validate_thresholds.py`; output `validation/results/thresholds_validation.json`.

## 2f. H1 on NCI-ALMANAC: synergy vs human exposure (2026-12-14)

`scripts/run_h1.py --dataset nci_almanac --out validation/results/h1`; inputs are the
checksummed ALMANAC file filtered to the nine drugs with curated PK (NSC ids in
`data/reference/drugs.csv`), rule set 1.0.0, curated PK as of 2026-12-12.

**Operational choices made at analysis time** (the protocol table names population, outcome
and CI only; these were fixed before results were seen but not in a dated addendum, so
they are reported as a deviation): the unit is one dose matrix (drug pair × cell line);
"Bliss/ZIP > 10 pp" is the matrix mean; the limiting ratio is that of the most favourable
cell with mean inhibition ≥ 50 % (the exposure engine's definition), against unbound Cmax
where available and total Cmax otherwise.

| | k / n | proportion | Wilson 95 % CI |
|---|---|---|---|
| **Primary**: matrices with limiting ratio > 10 | 15 / 201 | 7.5 % | 4.6–11.9 % |
| S1 pair level (all qualifying matrices > 10) | 5 / 14 | 36 % | 16–61 % |
| S2 efficacy status `supported` only | 15 / 201 | 7.5 % | 4.6–11.9 % |
| S3 most favourable *synergistic* effective cell | 15 / 201 | 7.5 % | 4.6–11.9 % |
| S4 total Cmax for both drugs (no binding correction) | 1 / 201 | 0.5 % | 0.1–2.8 % |

Flow: 2,058 matrices (36 pairs) → 836 with Cmax for both drugs (15 pairs; cisplatin,
crizotinib and docetaxel have no curated Cmax) → 201 with mean synergy > 10 pp (all by
Bliss; ZIP was unavailable in 645 of 836 matrices because a monotherapy fit was not
acceptable, and never added a matrix Bliss had not). Every matrix in the population had an
effective cell. All 201 comparisons use unbound Cmax for at least one drug; 113 for both.

Reading: the result is driven by the tested concentration ranges rather than by synergy.
All 15 matrices > 10 contain axitinib, whose lowest ALMANAC concentration (0.01 µM) is
already 13.9× its unbound Cmax (0.00072 µM, 99 % bound); no other pair exceeded 10 in any
cell line. 158/201 qualifying matrices contain bortezomib. Matrices of one pair across
NCI-60 lines are not independent, so the primary CI is too narrow; S1 (14 pairs) gives the
pair-level view. Where total Cmax was used, the true unbound ratio is larger, so 7.5 % is
a lower bound with respect to that choice. S2 is identical by construction (`supported`
requires synergy); S3 changed the limiting ratio in 23 % of matrices but no classification.
S4 shows how much rests on protein binding: axitinib's fu of 0.01 comes from the label's
"> 99 %" binding, so its unbound Cmax is an upper bound and the 13.9× ratio a lower bound.
Against total Cmax (0.072 µM) its lowest tested dose is 0.14×, and only one matrix stays
above 10 (axitinib + bortezomib, where the only effective cell needs 1 µM axitinib).
Outputs: `validation/results/h1/h1_report.json`, `h1_matrices.csv`, `h1_pairs.csv`.

## 2g. H4 on NCI-ALMANAC: synergy-only vs translational ranking (2026-12-14; Addendum E)

`scripts/run_h4.py --dataset nci_almanac --out validation/results/h4`; same input as H1.
Running the full workflow on all 2,058 ALMANAC matrices first exposed a crash when a metric
is available but scores no cell (Loewe on some 3×3 grids); fixed in
`evidence/dimensions.py` with a regression test before the analysis was run to completion.

| Population | n (pairs) | Kendall τ-b, Bliss vs category | cluster-bootstrap 95 % CI | top third demoted (score ≤ 2) |
|---|---|---|---|---|
| **Primary**: Cmax for both drugs | 836 (15) | **0.40** | 0.15–0.55 | 50 / 278, 18 % (Wilson 14–23 %) |
| Secondary: all matrices | 2,058 (36) | 0.01 | −0.19–0.21 | 461 / 686, 67 % (64–71 %) |

**Pre-specified rule: not met.** The upper bound of τ-b (0.55) is not below 0.5, so the
report does not claim that the assessment re-prioritises synergy-only rankings. Synergy and
category are moderately concordant, with clear exceptions.

Categories in the primary population: context dependent 347, limited/conflicting 482,
promising but incomplete 7, none strong (selectivity is insufficient and reproducibility is
single-study for every unit, as stated in the addendum). What drives them:
* limited/conflicting 383 from efficacy `not_supported` (mostly monotherapy fits below
  R² 0.8 on 3-dose curves), 99 from exposure `suggests_incompatibility`;
* the 50 demoted top-third matrices are all exposure-driven: 45 contain axitinib (30
  axitinib + paclitaxel, Bliss up to 48 pp), whose incompatibility rests on its "> 99 %"
  binding (H1 S4), and 5 nilotinib + paclitaxel/temozolomide;
* the 7 "promising but incomplete" matrices are bortezomib + temozolomide (5 cell lines),
  bortezomib + nilotinib (SK-MEL-2) and nilotinib + temozolomide (MOLT-4), Bliss 19–35 pp,
  with exposure supporting compatibility.

Caveats: the top third starts at a mean Bliss of only 2.3 pp (201 of 836 matrices exceed
10 pp), so "top synergy" includes near-additive matrices; the secondary τ ≈ 0 is mostly
mechanical (1,222 matrices are insufficient because a drug lacks PK); categories here vary
only through efficacy and exposure. Outputs: `validation/results/h4/h4_report.json`,
`h4_matrices.csv`.

**H2 and H3.** H2 is not run: none of the integrated sources has normal-model matrices.
H3 was addressed descriptively by V5, V7 and V8 (§2b–2d); the formal held-out analysis
with random-effects I² was run on 2026-12-15 (§2i, Addendum F). H2 was reframed as a proxy on 2026-12-15 (§2h) and the proxy re-run with a model-free cancer potency (§2j).

## 2h. H2-proxy: monotherapy toxicity proxy instead of normal-cell matrices (2026-12-15; Addendum G)

**H2 itself is still not run.** No public resource screens drug *pairs* on non-malignant
cells, so the matched normal-model matrices H2 asks for do not exist to download. Addendum G
pre-specifies a weaker substitute, **H2-proxy**, which replaces the normal-cell *combination*
matrix with *single-drug* potency on non-malignant human cell lines. Everything below is a
proxy result: it measures a monotherapy window, not combination selectivity, and says nothing
about clinical safety.

`python scripts/run_h2_proxy.py --dataset nci_almanac --out validation/results/h2_proxy`.
Cancer side: pooled ALMANAC monotherapy wells per drug × cell line, fitted with the package's
own 4PL. Normal side: ChEMBL activities (release ChEMBL_37, retrieved 2026-12-15) on MRC5,
WI-38, IMR-90, HUVEC and HaCaT, exact values in nM only, committed with activity/assay/document
ids in `data/reference/normal_cell_toxicity_proxy.csv`.

**Proxy coverage (the main finding).**

| drug | ChEMBL activities kept | non-malignant lines | geometric mean | range |
|---|---|---|---|---|
| bortezomib | 1 | HUVEC | 0.011 µM | — |
| docetaxel | 2 | HUVEC, MRC5 | 0.0053 µM | 0.0005–0.057 |
| paclitaxel | 25 | HUVEC, HaCaT, MRC5, WI-38 | 0.035 µM | 0.00052–25 |
| vorinostat | 16 | HUVEC, HaCaT, MRC5, WI-38 | 6.6 µM | 1.6–69 |

Axitinib, cisplatin, crizotinib, nilotinib and temozolomide have **no** qualifying
non-malignant value at all; they are reported as missing, never as non-toxic. The ranges show
how heterogeneous the proxy is: paclitaxel's kept values span five orders of magnitude across
23 unrelated publications.

**Pre-specified endpoints: not estimable.** On the ALMANAC side, 91 of 540 drug × cell-line
monotherapy fits were acceptable (430 fell below R² 0.8 on three-point curves, 10 failed, 9
were censored). After intersecting with the four drugs that have proxy values, 26 drug × cell
windows remain — 23 for bortezomib and 3 for vorinostat — and **no cell line has usable
windows for both drugs of any pair**, so 0 of 2,058 matrices entered the analysis. Under the
rule fixed in Addendum G (< 10 matrices, < 2 pairs) the Spearman endpoints are reported as not
estimable and only the coverage description stands. No claim is made about synergy and
monotherapy windows.

**Descriptive, proxy windows only (W = IC50_proxy_normal / IC50_ALMANAC_cancer).**
Bortezomib W = 0.12–0.35 across 23 NCI-60 lines: the single HUVEC value (11 nM) is *below* its
cancer IC50s (32–90 nM), i.e. on this one literature value the non-malignant endothelial line
is the more sensitive model. Vorinostat W = 5.1–8.4 on three lines. Both rest on assays that
differ from ALMANAC in readout, exposure and laboratory, and bortezomib's rests on a single
measurement, so neither is evidence about either drug's therapeutic index.

Outputs: `validation/results/h2_proxy/h2_proxy_report.json`, `proxy_by_drug.csv`,
`cancer_monotherapy_ic50.csv`, `proxy_windows.csv`, `h2_proxy_matrices.csv` (empty by the
above). What would actually test H2: a dose matrix of a drug pair plus both monotherapies on a
non-malignant model, under conditions matched to the cancer screen. No public screen provides
this, which is recorded as a limitation rather than worked around.

## 2i. Formal H3 on DrugCombDB: do single-laboratory synergy calls replicate? (2026-12-15; Addendum F)

**Data.** `drugcombs_scored.csv` (SHA-256 `e821d366…0b7302`, the file used for V6/V7), block
level. The dose-level `drugcombs_response.csv` was not available, so effects are DrugCombDB's
published block Bliss, not ComboTrans' recomputed Bliss (deviation, Addendum F). Sources were
assigned by ID range and matched the Addendum B block counts exactly (O'Neil 92,208, CLOUD
40,160); ALMANAC has 311,604 blocks and 54,893 blocks belong to other, unlabelled studies.
612 drug pair × cell-line units are tested by two sources, all ALMANAC + O'Neil; **none by
three**. Variance per source × unit = pooled within-source replicate variance / blocks
(ALMANAC 29.3 pp², O'Neil 13.6 pp²).

| Endpoint | Result |
|---|---|
| E1 ALMANAC synergy calls also synergistic in O'Neil (held out) | **4 / 25, 16 %** (Wilson 95 % CI 6–35 %; cluster bootstrap 3–42 %) |
| E1 O'Neil synergy calls also synergistic in ALMANAC (held out) | **4 / 55, 7 %** (3–17 %; 2–13 %) |
| E1 antagonism, ALMANAC → O'Neil / O'Neil → ALMANAC | 2 / 22, 9 % (3–28 %) / 2 / 17, 12 % (3–34 %) |
| E2 per-unit I² (two sources per unit) | median 0 % (IQR 0–59 %); 88 / 612 (14 %) ≥ 75 % |
| E2 across units, O'Neil − ALMANAC difference | I² **52 %**, τ² 35 pp², mean offset +2.3 pp (HKSJ 95 % CI 1.6–2.9), prediction interval −9.4 to +13.9 pp |
| E3 single-unit vs independently replicated (H3 proper) | **not estimable**: 0 units with ≥ 3 independent sources |
| E4 exploratory: O'Neil synergy calls with 95 % CI wholly > 10 pp vs point-only | 3 / 24 (13 %) vs 1 / 31 (3 %); difference +9 pp (cluster bootstrap −5 to +21 pp) |
| E5 check vs V7 (ComboTrans Bliss, 594 units) | Spearman ρ O'Neil 0.91, ALMANAC 0.75; DrugCombDB higher by 1.3 / 2.8 pp |

Sensitivity with unit-specific variances: across-unit I² 53 %, per-unit I² ≥ 75 % in 91 units;
conclusions unchanged.

**Pre-specified rules.** The upper Wilson bound of held-out synergy concordance is below 0.5
in both directions (0.35, 0.17): single-laboratory synergy calls usually fail to replicate in
an independent laboratory, which supports H3's premise. Across-unit I² (52 %) is below
0.75, so the report does not state that between-laboratory differences dominate; about
half of the variance of the between-laboratory difference exceeds what within-laboratory
replicate noise explains, and O'Neil scores are on average 2.3 pp higher.

**What this does not show.** H3 itself (independently replicated combinations are more
reproducible than single-unit ones) remains **untested**: it needs units tested by at least
three independent laboratories, and DrugCombDB has none at the drug pair × cell-line level.
E4 compares within-laboratory precision, not independent replication, and its CI includes 0.
Caveats: ALMANAC and O'Neil differ in matrix design, concentrations, readout and duration;
the ALMANAC effects agree only moderately with ComboTrans' own (ρ 0.75), which is why E1's
ALMANAC call count (25) differs from V7's (12); source assignment is inferred from ID ranges;
O'Neil's four blocks are technical replicates, so its variance is probably understated.
Outputs: `validation/results/h3/h3_report.json`, `h3_units.csv`; script `scripts/run_h3.py`.

## 2j. H2-proxy with model-free cancer potency (2026-12-15; Addendum H)

Addendum G's run (§2h) had no estimable endpoint because ALMANAC's short monotherapy series
rarely support a 4PL fit. Addendum H changes **only** the cancer-side potency definition — the
concentration at which the median pooled monotherapy curve first reaches 50 % inhibition, by
log-linear interpolation — and leaves the proxy, endpoints and interpretation rule untouched.
H2 itself is still not run, and this is still a proxy for the toxicity side only.

`python scripts/run_h2_proxy.py --potency interpolated --out validation/results/h2_proxy_wider`

**Coverage.** 448 of 540 drug × cell-line potencies are now estimable (92 censored: the median
never reaches 50 %), against 91 under Addendum G. Intersected with the four drugs that have a
proxy value, 234 windows remain, giving **318 matrices across 6 drug pairs** — all pairs among
bortezomib, docetaxel, paclitaxel and vorinostat. Widening the non-malignant panel was not the
fix and was not done: a scan of nine further ChEMBL lines found only one value for the five
missing drugs, censored (axitinib > 25 µM on NHDF), now recorded in
`data/reference/normal_cell_toxicity_proxy_censored.csv` and used nowhere.

**Primary endpoint: no association detectable.** Spearman ρ between mean Bliss and the narrower
of a pair's two proxy windows is **0.20, cluster-bootstrap 95 % CI −0.10 to 0.50**; the CI
includes 0, so under the rule fixed in Addendum G the report states that no association was
detectable. Secondary (mean of the two windows): ρ = 0.08, CI −0.18 to 0.44.

| pair | matrices | mean Bliss (pp) | mean min log₁₀ window |
|---|---|---|---|
| bortezomib + paclitaxel | 57 | 31.0 | −0.10 |
| bortezomib + vorinostat | 53 | 19.2 | 0.07 |
| bortezomib + docetaxel | 55 | 9.6 | −0.29 |
| docetaxel + paclitaxel | 50 | 2.2 | −0.27 |
| docetaxel + vorinostat | 51 | −1.7 | −0.23 |
| paclitaxel + vorinostat | 52 | −5.0 | 0.19 |

Per-drug proxy windows (median across cell lines): vorinostat 4.7, bortezomib 1.5, paclitaxel
0.98, docetaxel 0.63 — i.e. for three of the four drugs the non-malignant reference potency is
at or below the cancer potency on half the lines.

**Sensitivity: the two potency definitions do not agree on what is computable.** Under Addendum
G's strict 4PL definition the same pipeline yields 0 matrices, so there is nothing to compare ρ
against; the widened result exists only because of the looser definition, which is the honest
statement of how much it depends on that choice.

**Caveats beyond Addendum G's.** 529 of 540 median curves are non-monotone, because wells are
pooled across plates and partner drugs, so a "first 50 % crossing" can sit anywhere on a noisy
curve; with six pairs the cluster bootstrap has six clusters and the CI is wide by construction;
and every window still rests on literature values unmatched to the ALMANAC protocol, with
bortezomib's resting on a single measurement. Nothing here is evidence about combination
selectivity or clinical safety. Outputs: `validation/results/h2_proxy_wider/`.

## 3. Workflow validation on synthetic scenarios

Six deterministic synthetic scenarios (`data/demo`, labelled synthetic) exercise every
branch; expected categories are asserted in `tests/integration/test_workflow.py` and numeric
outputs are frozen in `tests/regression/expected_demo.json`. These show the software does
what the rules state; they are **not** evidence about real combinations.

## 4. Not yet validated
* Translational categories against an external reference standard (e.g. combinations with
  documented clinical outcomes) — no such dataset was assembled.
* Numeric agreement with SynergyFinder (R) itself; the independent `synergy` package was used instead.
* The DrugComb adapter on a real download (the DrugComb hosts remain unreachable from the
  development environment; DrugCombDB and Sanger adapters are verified on real files).
