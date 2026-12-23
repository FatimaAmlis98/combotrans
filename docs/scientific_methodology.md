# Scientific methodology

## 1. Problem and research question

Synergy in a preclinical screen does not establish that a combination is therapeutically
useful. Activity may require concentrations above those achievable in patients, may not be
selective for cancer cells, may depend on one schedule or assay, or may fail to reproduce.
ComboTrans asks:

> Which preclinical cancer drug combinations have sufficient evidence of reproducible
> efficacy, clinically plausible drug exposure, cancer selectivity and experimental
> robustness to justify further translational investigation?

### Hypotheses (to be tested — never assumed)

| | Hypothesis | Required evidence | Testable with shipped data? |
|---|---|---|---|
| H1 | Some promising combinations are active only above human exposure | curated human PK | Only after PK curation (none shipped) |
| H2 | Synergy scores alone do not identify cancer-selective combinations | matched normal-cell screens | Only with normal-model data (none in NCI-ALMANAC) |
| H3 | Independently replicated combinations have more reproducible activity | ≥ 2 independent datasets per pair | Requires a second independent dataset |
| H4 | Adding PK, selectivity and reproducibility changes prioritisation vs synergy-only | all of the above | Demonstrated mechanically on synthetic data only |

The software implements the infrastructure for each hypothesis; see
[validation](validation.md) for what has and has not been tested.

## 2. Four evidence dimensions (assessed separately)

| Dimension | Question | Module | Statuses |
|---|---|---|---|
| Efficacy | Is the combination active *and* better than a stated non-interaction reference? | `efficacy` | supported · active not synergistic · synergistic, low activity · not supported · insufficient |
| Exposure | Are effective concentrations compatible with human (unbound) exposure? | `pharmacokinetics` | supports compatibility · suggests incompatibility · context dependent · insufficient PK evidence |
| Selectivity | Is activity preferential for cancer over non-malignant models? | `selectivity` | selective · not selective · context dependent · not comparable · insufficient |
| Reproducibility | Is the effect reproduced across independent evidence units? | `reproducibility` | reproduced · partially reproduced · contradictory · single study · insufficient |

Each status is mapped to a *direction* (favourable / unfavourable / context-dependent /
insufficient) by explicit tables in `evidence/integration.py`.

## 3. Decision rules

Ordered rules, first match wins (`configs/evidence_rules.yaml`, rule set 1.0.0):

| Rule | Condition | Category |
|---|---|---|
| R0 | efficacy insufficient (QC cannot support analysis, single-point design) | **Unclassified** |
| R1 | more than 2 dimensions insufficient | **Insufficient evidence** |
| R2 | any dimension unfavourable | **Limited or conflicting evidence** |
| R3 | all four favourable | **Strong preclinical translational evidence** |
| R4 | any dimension context-dependent | **Context-dependent evidence** |
| R5 | efficacy favourable; others favourable or insufficient | **Promising but incomplete evidence** |
| R6 | otherwise | Insufficient evidence |

Properties by construction:

* No numeric composite score exists; strong efficacy cannot offset missing toxicity or PK
  evidence (R3 requires all four dimensions).
* Missing evidence is never favourable (every "no data" path maps to *insufficient*).
* Completeness (fraction of a per-dimension checklist present) is reported separately and
  never raises a category.
* The rule-set version is stored with every assessment.

## 4. Evidence hierarchy

Computational prediction < in vitro < independent in-vitro replication < ex vivo < animal
model < clinical trial **registered** < early clinical outcome < later clinical outcome <
regulatory approval. Registration is a separate clinical track and is never converted to
an outcome; computational predictions are listed but never count as validation;
contradicting items are reported and do not raise the grade (`evidence/evidence_grading.py`).

## 5. Evidence gaps and recommendations

Gaps are generated only from detected limitations (e.g. no normal-model combination data,
only total Cmax, one independent unit). They are ranked lexicographically by:
(1) whether resolving the gap *could change the category* — tested counterfactually by
re-running the rules with the affected dimension set to favourable and to unfavourable;
(2) scientific importance; (3) whether it currently limits a dimension; (4) feasibility.
Recommendations are instantiated with the specific drugs, model, assay and duration.

## 6. Provenance

Every result carries an `AnalysisProvenance` (inputs, dataset and experiment ids, input
fingerprint, method, parameters, software and Python versions, timestamp, synthetic flag).
The evidence graph links combination → experiment → dataset (→ parent dataset) →
publication, model, assay, result, PK record (with citation), trial registration,
assessment dimension and gap.

## 7. What ComboTrans does not do

It does not recommend treatment, predict patient outcomes, compute clinical doses,
establish clinical efficacy or replace medical/regulatory evaluation. It uses no machine
learning: the questions are answered with explicit pharmacological and statistical
methods whose assumptions can be inspected.

## 8. Related work and positioning

| Tool / study | Focus | Relation to ComboTrans |
|---|---|---|
| SynergyFinder (Ianevski et al. Bioinformatics 2017; NAR 2020) | Bliss/HSA/Loewe/ZIP scoring and visualisation of dose matrices | ComboTrans re-implements these references (validated against analytic nulls) but treats synergy as one of four dimensions |
| DrugComb (Zheng et al. NAR 2021) | Harmonised database of combination screens with synergy and sensitivity scores | A data source (manual import); ComboTrans adds independence detection so re-distributed records are not counted twice |
| NCI-ALMANAC (Holbeck et al. Cancer Res 2017) | 104 FDA-approved drugs × NCI-60 combination screen | Data source and independent validation set |
| Liston & Davis, Clin Cancer Res 2017 | Clinically relevant concentrations of anticancer drugs for nonclinical studies | Motivates the exposure dimension; ComboTrans operationalises the comparison per combination cell |
| Palmer & Sorger, Cell 2017 | Clinical benefit of combinations can arise without synergy (independent action) | Motivates separating efficacy from synergy and not ranking by synergy alone |
| SIR, Combocat (named in the project brief) | — | Not verified in this environment; a documented comparison is outstanding (see limitations) |

No claim is made that ComboTrans is the first platform of its kind; a systematic
literature and software review has not been performed.
