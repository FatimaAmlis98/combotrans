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
| H1 | Some promising combinations are active only above human exposure | curated human PK | Partly: curated, label-verified PK ships for nine drugs (see `configs/datasets.yaml` → `pk_curated`); any other drug returns *insufficient PK evidence* |
| H2 | *Retired in its original form* (see §2.1). Succeeded by two distinct questions that must not be conflated: **H2a** synergy broad across unrelated tumour types indicates non-specificity rather than selectivity; **H2b** combination activity is preferential for cancer over non-malignant **haematopoietic and gut-epithelial** models | H2a: cross-tissue synergy across tissue-labelled panels. H2b: combination dose matrices, with both monotherapies, on in-compartment non-malignant models | H2a: substrate present (ALMANAC's nine panels, O'Neil's lines), metric not yet built. H2b: no in-compartment combination matrix is shipped |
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

### 2.1 The selectivity dimension: which comparator, and what does not exist

Selectivity is the dimension with the weakest evidence base in the whole framework, and the
limitation belongs here, where the dimension is defined, rather than buried in a data list.

**A tissue-matched normal model measures the wrong compartment.** The dose-limiting toxicities
of cancer medicines are frequently in tissues other than the tumour's origin — bone marrow and
gut epithelium above all — and especially so among the overlapping toxicities of drugs with
different mechanisms. ComboTrans therefore does *not* treat a tissue-matched comparator as
preferable. Comparators that may set the selectivity status are restricted to haematopoietic
and gut-epithelial readouts (`configs/evidence_rules.yaml` →
`selectivity.permitted_comparator_tissues`). Out-of-compartment comparators, tissue-matched
ones included, are **partitioned rather than discarded**: they are scored and reported as
context with an explicit note, because comparing an in-compartment estimate against a
tissue-matched one is itself an informative measurement of how much tissue matching changes a
selectivity estimate. Where every comparator is out of compartment, the status is
*insufficient*, never favourable.

*Basis:* Adam Palmer (UNC Chapel Hill), December 2026, on the clinical-observation basis of
the cancer-specificity argument; and Meyer CT *et al.* **Rethinking the role of synergy
calculations in the next century of drug combination discovery.** *Med* 2026;7(5):101103,
[doi:10.1016/j.medj.2026.101103](https://doi.org/10.1016/j.medj.2026.101103), PMID 42054999,
in which non-specificity across malignant cells was the proxy for toxicity.

> **⚠ Citation gap.** A Teicher paper measuring tumour cell kill alongside bone-marrow
> granulocyte-macrophage colony-forming unit toxicity is the primary reference for this
> position and belongs in this paragraph. At least five Teicher papers share that design
> (PMIDs 1830248, 19098118, 1735732, 3113727, 1624542), so **the exact reference must be taken
> from Palmer's email before it is cited anywhere.** It is deliberately not cited here, and the
> same marker appears in `selectivity/engine.py`.

**No standardised normal-cell panel exists; one small matched primary-cell dataset does, and it
is haematopoietic.** This is the precise form of the claim. The repository's earlier wording —
that no public dataset tests drug pairs on healthy cells at scale — overstated the absence:
SynToxProfiler's `AnnotExample.xlsx` (Ianevski A, Timonen S, Kononov A, Aittokallio T, Giri AK.
*PLoS Comput Biol* 2020;16(2):e1007604,
[doi:10.1371/journal.pcbi.1007604](https://doi.org/10.1371/journal.pcbi.1007604), PMID
32012154) contains 20 drug pairs as full 8 × 8 dose matrices on T-cell prolymphocytic
leukaemia patient cells and healthy control cells, with both monotherapy arms. It is 20 pairs
from one study on primary cells, so it is not a panel and is one reproducibility unit; but it
exists, it is downloadable, and it is in the right compartment. What does not exist is a
*standardised* panel.

Four independent groups confirmed the absence of such a panel in December 2026, which makes it
a finding about the state of the field rather than one group's unsuccessful search. Two of them
— Meyer and Palmer — separately observed that such a panel would be a tremendous resource for
the community and that building it would need industrial-scale effort, better suited to a
pharmaceutical company than an academic group. The framework's response to the gap is to make
it visible and specific rather than to fill it: every "no data" path maps to *insufficient*,
and the gap engine names the experiment that would resolve it.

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
| SynergyFinder — Ianevski A, He L, Aittokallio T, Tang J. *Bioinformatics* 2017;33(15):2413–2415, [doi:10.1093/bioinformatics/btx162](https://doi.org/10.1093/bioinformatics/btx162), PMID 28379339 (**correction**: *Bioinformatics* 2020;36(8):2645, [doi:10.1093/bioinformatics/btaa102](https://doi.org/10.1093/bioinformatics/btaa102), PMID 32118251) · SynergyFinder 2.0 — Ianevski A, Giri AK, Aittokallio T. *Nucleic Acids Res* 2020;48(W1):W488–W493, [doi:10.1093/nar/gkaa216](https://doi.org/10.1093/nar/gkaa216), PMID 32246720 (**correction**: *Nucleic Acids Res* 2022;50(12):7198, [doi:10.1093/nar/gkac552](https://doi.org/10.1093/nar/gkac552), PMID 35713562) | Bliss/HSA/Loewe/ZIP scoring and visualisation of dose matrices | ComboTrans re-implements these references (validated against analytic nulls) but treats synergy as one of four dimensions |
| DrugComb update — Zheng S, Aldahdooh J, Shadbahr T, Wang Y, Aldahdooh D, Bao J, Wang W, Tang J. *Nucleic Acids Res* 2021;49(W1):W174–W184, [doi:10.1093/nar/gkab438](https://doi.org/10.1093/nar/gkab438), PMID 34060634 (an earlier DrugComb paper exists in the same journal, PMID 31066443, so the bare author-year is ambiguous) | Harmonised database of combination screens with synergy and sensitivity scores | A data source (manual import); ComboTrans adds independence detection so re-distributed records are not counted twice |
| NCI-ALMANAC (Holbeck et al. Cancer Res 2017) | 104 FDA-approved drugs × NCI-60 combination screen | Data source and independent validation set |
| Liston & Davis, Clin Cancer Res 2017 | Clinically relevant concentrations of anticancer drugs for nonclinical studies | Motivates the exposure dimension; ComboTrans operationalises the comparison per combination cell |
| Palmer & Sorger, Cell 2017 | Clinical benefit of combinations can arise without synergy (independent action) | Motivates separating efficacy from synergy and not ranking by synergy alone |
| SIR, Combocat (named in the project brief) | — | Not verified in this environment; a documented comparison is outstanding (see limitations) |

No claim is made that ComboTrans is the first platform of its kind; a systematic
literature and software review has not been performed.
