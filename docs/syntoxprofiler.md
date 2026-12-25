# Matched efficacy and toxicity: the SynToxProfiler T-PLL screen

Every combination dataset ComboTrans reads measures cancer models only. The selectivity
dimension therefore returns *insufficient evidence* almost everywhere, and the one toxicity
input the repository had — `chembl_normal_cell_toxicity_proxy` — is single-drug potency
collected from unrelated publications with different assays, readouts and exposure
durations: a labelled proxy for the wrong construct in the wrong compartment, which showed
no detectable association and is scheduled for retirement.

The SynToxProfiler example dataset is the construct that proxy failed to supply. Twenty drug
pairs, each a full 8 × 8 dose matrix, measured in mononuclear cells from a T-cell
prolymphocytic leukaemia patient and from a healthy volunteer — one laboratory, one
protocol, the same plates, both monotherapy arms present. Efficacy and toxicity are
measured, not inferred from separate experiments.

* Source: `AnnotExample.xlsx` in
  [github.com/IanevskiAleksandr/SynToxProfiler](https://github.com/IanevskiAleksandr/SynToxProfiler),
  commit `fdfd83e` (2019-07-08), retrieved 2026-12-23,
  SHA-256 `ef2a1b9dde56d159f209af7bd37ed298387378a79dceeae33f4a319b4f5fac25`.
* Publication: Ianevski A, Timonen S, Kononov A, Aittokallio T, Giri AK. *SynToxProfiler: an
  interactive analysis of drug combination synergy, toxicity and efficacy.* *PLoS Comput
  Biol* 2020;16(2):e1007604, [doi:10.1371/journal.pcbi.1007604](https://doi.org/10.1371/journal.pcbi.1007604),
  PMID 32012154.
* Registry key `syntoxprofiler_tpll`; adapter `combotrans/ingestion/syntoxprofiler.py`;
  analysis `scripts/run_syntox_matched.py`; results in
  `validation/results/syntoxprofiler/`.

## Licence: unclear for the data, and treated as unclear

The repository carries a **GPL-3.0** `LICENSE` file. Its README scopes the grant to code —
"Code copyright 2019 SynToxProfiler" — and says nothing about the example data file. Nothing
in the repository states terms for the data. The terms are therefore **unknown, not
permissive**: the file is downloaded from its source by checksum, **nothing is
redistributed here**, and the implementation plan's instruction to confirm redistribution
terms with the authors before committing any derivative stands.

## What the file contains, verified against the file itself

Counted directly, not taken from any description (2026-12-23):

| | |
|---|---|
| Rows | 2,560 — 1,280 `sample`, 1,280 `control` |
| Pairs | 20 distinct unordered pairs over 21 drugs |
| Design per pair per condition | 8 × 8 grid: **49 combination wells, 14 monotherapy wells, 1 untreated well** |
| Concentrations | nanomolar in all 2,560 rows; 7 non-zero levels per drug |
| Replicates | **one well per concentration pair per condition** |
| Donors | **one T-PLL patient and one healthy volunteer — different individuals** |
| Rejected in harmonisation | 0 of 2,560 rows |

Three things follow directly and are carried into every output.

**Both monotherapy arms are present**, as zero-concentration rows, so a null model is
computable and ComboTrans will not refuse the analysis. With seven non-zero levels per drug
the design clears the four-concentration minimum: this is the **first registered dataset
that supports Loewe and ZIP as well as Bliss and HSA**.

**There are no replicates of any kind.** One well per concentration point, one donor per
arm. No bootstrap over biological units is possible, so no interval is reported for any
single pair; the only resampling that is defensible here is over the twenty pairs, and that
is what `run_syntox_matched.py` does. It is **one reproducibility unit**, never two.

**The patient and the healthy volunteer are different people.** The paper's Methods say so:
"Peripheral blood mononuclear cells (PBMCs) of a patient with T-cell prolymphocytic leukemia
(T-PLL) and a healthy volunteer were used". The comparison is therefore **unpaired**, and
every difference between the arms confounds disease state with donor. The implementation
plan (§9.1, determination 3) asked whether the arms come from matched donors so that the
bootstrap could be chosen; the answer is that they do not, and that with n = 1 per arm the
question of pairing does not arise.

## Two corrections to the record

**`Response` is percent inhibition on a 0 to 100 scale, not a 0 to 1 scale.** The project
report (§9.1) and the implementation plan (§9.1, determination 1) both record a 0 to 1
scale. Three independent checks say otherwise: untreated wells sit at a median of 0.20
(maximum 6.40) and the highest-dose well of every pair reaches a median of 100.0 (minimum
76.4), with response rising with dose in 39 of 40 pair-conditions; the tool's own `server.R`
calls `transformInputData(sample_, "inhibition")` and caps `Response` at 100; and the
paper's Methods describe benzethonium chloride and DMSO controls used "for calculating the
relative efficacy (% inhibition)". Importing on the report's assumption would have divided
every response by 100 — silently, and in exactly the way the response-type handling exists
to prevent. `read_annotated_example` now **refuses** a file whose responses look like
fractions rather than rescaling it.

**The assay and the exposure duration are not in the file.** CellTiter-Glo and 72 hours come
from the paper's Methods, not from the deposit. `to_template()` leaves both blank by
default, which makes ComboTrans' own comparability check report the two arms as *not
comparable* — the correct answer for a file that does not say how long the cells were
exposed. `run_syntox_matched.py` records the curated values and says in `summary.json` that
they were curated (`conditions_curated_from_publication: true`); `--no-curated-conditions`
reproduces the unaugmented behaviour.

## The first in-compartment comparator

Under Phase B the comparators permitted to *set* a selectivity status are haematopoietic and
gut-epithelial readouts, because the dose-limiting toxicities of cancer medicines sit
there rather than in the tumour's tissue of origin (`configs/evidence_rules.yaml` →
`selectivity.permitted_comparator_tissues`). Healthy-donor mononuclear cells are
haematopoietic. **This is the first registered dataset whose normal model is in
compartment**, and therefore the first whose selectivity verdict the framework will let
stand rather than report as context.

## What the matched data show

`python scripts/run_syntox_matched.py --annotation <AnnotExample.xlsx>`

![Efficacy against toxicity, and synergy in each arm, across the 20 matched pairs](img/syntox_efficacy_toxicity.png)

*Across the 20 pairs, the combinations that inhibit the patient's cells most also inhibit the
healthy donor's cells most (left). Bliss synergy computed separately in each arm is not
specific to the patient's cells: 12 of the 20 pairs show more mean synergy in the healthy
donor's cells than in the patient's (right). Each point is one drug pair; one donor per arm
and one well per concentration pair, so no point carries an interval of its own.*

### Efficacy and toxicity rise together

**Spearman ρ = 0.81 (95 % CI 0.50 to 0.95 over 5,000 bootstrap resamples of the pairs,
p = 1.7 × 10⁻⁵; Pearson r = 0.81).** This is the headline result and it cuts both ways. A
therapeutic window does exist — efficacy exceeds toxicity in 16 of the 20 pairs, the median
*per-pair ratio* of toxicity to efficacy is 0.40 (the ratio of the two medians is 0.27), and
the difference is significant across pairs
(Wilcoxon signed-rank p = 2.6 × 10⁻⁴) — but it is a *margin on top of a strong positive
relationship*, not independence. In four pairs (dasatinib + trametinib, buparlisib +
ibrutinib, dasatinib + ipatasertib, ASP3026 + ipatasertib) toxicity equals or exceeds
efficacy.

The practical consequence for ComboTrans: **a selectivity estimate taken from an unmatched
toxicity source will track efficacy whether or not the combination is selective.** That is
the strongest available argument against the retired ChEMBL proxy construct, and it is now
measured rather than argued.

### The framework's own selectivity rule

Using `selectivity/response_comparison.py` unchanged — mean cancer-minus-normal inhibition
difference over the cells where the combination reaches 50 % inhibition in the patient's
cells, classified by `configs/evidence_rules.yaml`:

* **14 of 20 pairs classify as *selective*, 6 as *not selective*.** Median difference 0.54.
* **Seven of the 20 pairs rest on fewer than five cancer-effective cells** — six of the six
  *not selective* verdicts and one of the 14 *selective* ones — and that one inverts:
  dasatinib + ipatasertib is called *selective* on a **single** well, at which the healthy
  donor's cells are 76 % inhibited. Restricting to the 13 pairs with at least five effective
  cells leaves **13 of 13 selective**, with healthy-cell inhibition at those doses of
  **median 0.28 (range 0.14 to 0.36)**.
* So the rule's verdicts are sound where there is enough of the grid to support them, and
  are noise where there is not. The count of effective cells travels with the verdict in
  `pairs.csv` for exactly this reason.

Read plainly: at doses where these combinations work against the leukaemia cells, they still
inhibit a healthy donor's blood cells by roughly a quarter to a third. "Selective" here means
a margin, not an absence of effect.

### Synergy is not specific to the patient's cells

Mean Bliss excess computed separately in each arm, each from its own observed monotherapy
arms:

* Median synergy **0.26 percentage points in the patient's cells, 1.35 in the healthy
  donor's**; **12 of 20 pairs show more synergy in the healthy arm**, and 11 of 20 are
  synergistic in both.
* Synergy does not predict selective efficacy: Spearman ρ = −0.34, p = 0.15 over the 20
  pairs.

This agrees with the point the SynToxProfiler paper makes from its antiviral set (Pearson
r = 0.22 between selective efficacy and synergy) and extends it: in this screen synergy is
not merely uninformative about selectivity, it is at least as readily found in the healthy
compartment. **A pipeline that ranks pairs on synergy alone is not ranking on a
cancer-specific property.** ComboTrans does not — efficacy requires absolute activity as
well as synergy — and this is the first direct measurement in the repository supporting that
choice.

### Correspondence with the paper's Table 1 — not yet established

The implementation plan (§9.1, determination 4) asks that the correspondence between this
file and the paper's reported analyses be confirmed with the authors before anything is
published on it. That confirmation is still needed, and the numbers say why.

Ranks agree strongly — Spearman ρ = 0.76 for efficacy, 0.62 for toxicity, 0.69 for selective
efficacy against Table 1 — but **the values do not reproduce**, with differences of up to 82
units on the efficacy scale. Two reasons are visible and neither is resolvable from the
publication alone: Table 1 is computed over the most synergistic 3 × 3 window under ZIP,
while the quadrature rule behind the paper's Eq (1) is not stated. Two smaller observations
belong in the same conversation with the authors:

* In the published Table 1 the row for **trametinib + S-63845** is internally inconsistent:
  efficacy 2.00, toxicity 12.43, selective efficacy 35.97, where every other row satisfies
  selective efficacy = efficacy − toxicity.
* The concentration ranges printed in Table 1 appear **transposed between the two drugs** in
  all seven rows where the two ranges differ (for example "Cytarabine (0–100) Daunorubicin
  (0–1000)", where the file has cytarabine to 1,000 nM and daunorubicin to 100 nM), and the
  alpelisib range is printed as 0–1000 nM where the file tops out at 250 nM. This affects no
  score, but it means the file and the table cannot be matched on concentration range.

`summary.json` records `reproduces_published_values: false`. **No claim resting on
agreement with the paper's scores should be made until the authors confirm which file and
which settings produced Table 1.**

## Limitations to carry into every output

1. **Twenty pairs from one study on primary cells is not a panel.** It does not overturn the
   repository's claim that no standardised normal-cell *panel* exists; it qualifies it.
2. **One patient, one healthy volunteer, no replicates.** Everything here is one
   reproducibility unit. Donor-to-donor variability is not estimated and cannot be.
3. **Disease state is confounded with donor.** Unpaired arms from two individuals.
4. **One tissue.** Haematopoietic, which is in compartment, but it says nothing about
   gut-epithelial toxicity, the other compartment on the permitted list.
5. **In-vitro mononuclear cells capture some toxicities and not others** — not organ-level,
   immune or cumulative toxicity. The paper makes the same point about its own data.
6. **It is the tool's example file.** Its correspondence to the paper's analyses is
   unconfirmed (above).
7. **The licence for the data is unclear.** Nothing is redistributed.
