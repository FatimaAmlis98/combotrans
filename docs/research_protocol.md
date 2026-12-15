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
operational choices reported as a deviation). H4 was run on 2026-12-14 as pre-specified in
Addendum E of the validation protocol: τ-b 0.40 (cluster-bootstrap 95 % CI 0.15–0.55)
between Bliss and category among 836 matrices with PK; 18 % of the top third demoted; the
pre-specified re-prioritisation rule was not met (validation §2g). H2 is not testable
(no normal-model data). The formal H3 was run on DrugCombDB block scores on 2026-12-15 (Addendum F; validation §2i):
held-out synergy concordance ALMANAC → O'Neil 4/25 (16 %, Wilson 95 % CI 6–35 %) and O'Neil →
ALMANAC 4/55 (7 %, 3–17 %); across-unit I² 52 %. H3's comparison of replicated vs single-unit
combinations is not estimable (no unit tested by ≥ 3 independent sources).

H2 as stated in the table above stays **not testable**: no public resource screens drug pairs
on non-malignant cells, so matched normal-model matrices cannot be obtained. On 2026-12-15 it
was reframed as **H2-proxy** (pre-specified in validation protocol Addendum G, run and
reported in [validation §2h](validation.md)): single-drug potency on non-malignant human cell
lines (ChEMBL) against pooled ALMANAC monotherapy IC50s, i.e. a monotherapy window. This is a
proxy for the toxicity side only — it is not evidence about combination selectivity — and it
is labelled as such in every output. Its pre-specified endpoints were not estimable: five of
the nine drugs have no non-malignant value, and no cell line has acceptable monotherapy fits
for both drugs of any pair, so the reported result is the coverage gap itself.

Addendum H (2026-12-15) re-ran H2-proxy with a model-free cancer potency (first 50 % crossing
of the median monotherapy curve) and the same endpoints: 318 matrices across 6 drug pairs
became estimable, and the primary Spearman correlation between mean Bliss and the narrower
proxy window is 0.20 with a cluster-bootstrap 95 % CI of −0.10 to 0.50, i.e. **no association
detectable** ([validation §2j](validation.md)). Under Addendum G's strict fit the same
pipeline yields nothing, so the widened result depends on the looser potency definition.
