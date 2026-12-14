# Research protocol

## Objectives
1. Evaluate efficacy and interaction of combinations (separately).
2. Compare effective experimental concentrations with human PK.
3. Compare activity in cancer vs non-malignant models.
4. Assess reproducibility across independent evidence units.
5. Integrate molecular context (interpretive only).
6. Quantify uncertainty and completeness.
7. Identify limitations preventing stronger conclusions.
8. Recommend follow-up experiments from detected gaps.

## Study design for H1–H4 (to be executed once data exist)

| | Population | Exposure/comparison | Primary outcome | Analysis |
|---|---|---|---|---|
| H1 | combinations with Bliss/ZIP > 10 pp and curated PK for both drugs | — | proportion with limiting ratio > 10 (vs unbound Cmax where available) | proportion with Wilson 95 % CI |
| H2 | combinations with matched normal-model matrices | synergy score | Δ_eff (cancer − normal) | Spearman correlation synergy vs Δ_eff with bootstrap CI; agreement of "top-synergy" with "selective" |
| H3 | pairs with ≥ 2 independent units | single-unit vs replicated | direction concordance in held-out unit | concordance proportion; random-effects I² |
| H4 | assessed combinations | synergy-only rank vs translational category | rank changes | Kendall τ between Bliss rank and ordinal category; listing of re-prioritised combinations |

Required data: at least one public screen with independent repeats (e.g. DrugComb
non-ALMANAC studies) and curated PK for the drugs involved; normal-model screens for H2.
Evidence-unit level separation (never splitting measurements of one experiment).

## Pre-specification
Thresholds are fixed in `configs/evidence_rules.yaml` (rule set 1.0.0) before analysis.
Changes require a new rule-set version and are reported as deviations.

## Current status
The infrastructure is implemented and validated for data handling (NCI-ALMANAC V1/V2).
H1 was run on NCI-ALMANAC on 2026-12-14 (15/201 synergistic matrices with limiting ratio
> 10, 7.5 %, Wilson 95 % CI 4.6–11.9 %; 1/201 against total Cmax; see [validation §2f](validation.md), including the
operational choices reported as a deviation). H2–H4 have **not** been tested on real data.
