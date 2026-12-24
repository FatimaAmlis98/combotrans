# Independent validation protocol (pre-specified)

**Status:** written and committed *before* the validation script was run on real data.
**Date:** 2026-11-03. **Software:** ComboTrans 0.1.0.

## 1. Independence of the validation data

All analytical code and every threshold in `configs/` were developed using analytically
generated test surfaces and the synthetic demonstration dataset only. No real dataset was
used to tune the framework. The validation dataset is the public **NCI-ALMANAC**
combination screen (`ComboDrugGrowth_Nov2017.csv`, SHA-256
`69367a8b654908ebf70a752548c8d240fda2b751336eff0241a5986628696100`; Holbeck et al., Cancer
Res 2017, doi:10.1158/0008-5472.CAN-17-0489).

Primary analysis set: the **Breast Cancer panel** (6 NCI-60 lines), chosen before analysis
because it is small enough to process fully on a laptop. Separation is at the
dataset/experiment level — individual dose measurements are never split between
development and validation.

## 2. Endpoints

### V1 — Harmonisation + Bliss reference agreement (well level)
NCI publishes, for every combination well, an expected percent growth (`EXPECTEDGROWTH`)
computed from the single-agent wells of the same plate (Holbeck et al. 2017: for growth
fractions G1, G2 > 0, expected = min(G1,100)·min(G2,100)/100). On the inhibition scale
used by ComboTrans (E = 1 − PG/100, clipped to [0, 1]) this is algebraically identical to
Bliss independence, E_A + E_B − E_A·E_B, whenever both single-agent PG > 0.

* Population: valid combination wells whose two single-agent wells (same study, test date,
  plate, drug and concentration) are found by the ComboTrans harmonised table, with both
  single-agent PG > 0.
* Quantity: ComboTrans expected growth = 100 · (1 − Bliss expected inhibition).
* Metrics: mean absolute difference (MAD), 99th percentile and maximum absolute
  difference, Pearson r.
* **Acceptance criterion (pre-specified):** ≥ 99 % of wells within 0.01 PG units
  (`EXPECTEDGROWTH` is reported to 3 decimals) and Pearson r > 0.9999.

### V2 — Dose-matrix pipeline agreement (plate level)
For 200 randomly selected plates (seed 20261103), the harmonised records of that single
plate are passed through `build_dose_matrix` + `bliss_matrix`; the expected matrix is
compared with NCI `EXPECTEDGROWTH` for the same cells (same population restriction).
**Acceptance:** same as V1.

### V3 — Evidence coverage on a real public screen (descriptive; no acceptance threshold)
For the breast panel report: number of drug pairs and blocks; dose-matrix design
distribution and Loewe/ZIP suitability (QC engine) on a random sample of 300 blocks;
number of drugs with usable curated PK (exposure dimension); availability of normal-cell
models (selectivity dimension); distribution of independent evidence units per
pair × cell line (reproducibility dimension).

### V4 — Hypotheses H1–H4 feasibility
Report whether H1–H4 can be tested with ALMANAC alone. Expected limitations, stated in
advance: no curated human PK is shipped (H1, H4 not testable without curation); NCI-60
contains no non-malignant models (H2 not testable). These are reported as limitations,
not as findings.

## 3. Analysis rules
* No re-running with altered thresholds or populations after viewing results. Any
  deviation is reported as a deviation.
* All outputs are written to `validation/results/` with the script version and checksums.
* Script: `scripts/validate_almanac.py`.

---

# Addendum A (pre-specified 2026-11-03, before any effect values were examined)

## V5 — Cross-screen reproducibility of Bliss synergy: NCI-ALMANAC vs Sanger anchored screen

**Second dataset.** Sanger breast anchored combination screen (Jaaks P et al., *Nature*
2022;603:166–173; GDSC combinations portal file `breast_anchor_combo.csv.gz`, SHA-256
`aee131238bb21f8cac72886fc300d84918cdd0283e6a95b711a58fc3de5ccc2b`). It is independent of
NCI-ALMANAC (different institution, assay, design and time). Drug names are matched to
ALMANAC NSC numbers using NCI's `ComboCompoundNames_small.txt` (SHA-256
`a8716065613a37ca8b71d2b9c8a0be2f2cecab0217309f63d9ca086a47b0fb07`) by exact
case/punctuation-insensitive name keys only. Cell lines are matched by the same key
(e.g. `HS 578T` ↔ `Hs-578-T`, `MDA-MB-231/ATCC` ↔ `MDA-MB-231` via an explicit map).

Only the overlap was inspected before writing this addendum: 9 shared drugs, all 6
ALMANAC breast lines, ≈ 33 unordered pairs.

**Unit of analysis.** Unordered drug pair × cell line tested in both screens.

**Effects (both in percentage points, positive = more inhibition than Bliss).**
* ALMANAC (ComboTrans): Bliss excess at the combination cell with the highest concentration
  of both drugs, from `build_dose_matrix` + `bliss_matrix` on all ALMANAC records of the
  block (ALMANAC repeats are one evidence unit). Secondary: mean Bliss over all
  combination cells.
* Sanger: `Delta Emax` × 100 (Bliss-expected minus observed viability at the library drug's
  maximum concentration), averaged over anchor concentrations and over both anchor/library
  orientations when both exist.

**Endpoints (descriptive; no acceptance threshold).**
1. Spearman correlation between screens (95 % CI by bootstrap over units, 2000 resamples,
   seed 20261103).
2. Direction agreement with the ComboTrans threshold (synergy > +10 pp, antagonism < −10 pp,
   else additive): 3×3 table, percent agreement and Cohen's κ.
3. Replication rate: among units synergistic in ALMANAC, the proportion also synergistic in
   Sanger (Wilson 95 % CI); and the reverse.

**Pre-stated caveats.** Different designs (3×3 matrix vs 2-anchor × 7-dose), concentration
ranges, readouts (NCI-60 growth vs CellTiter-Glo viability) and durations; ALMANAC growth
values > 100 % inhibition are clipped for Bliss. Low agreement therefore cannot be attributed
to irreproducibility alone. Results inform hypothesis H3 only descriptively.

Script: `scripts/validate_cross_screen.py`; outputs: `validation/results/cross_screen_*.{json,csv}`.

**Note added 2026-12-24 (not part of the pre-specification above).** The byte checksum
recorded for the Sanger file is a checksum of one portal export, not of a release: the GDSC
combinations portal generates the download on request, so the gzip timestamp and the row order
change between exports of the same data. The November export is not recoverable and no dated
release of this file exists, so the registry now pins the file by content
(`expected_content_sha256` `b56169cc…`, invariant to compression and row order) and V5 was
re-run on the 2026-12-07 export. All 203 units and every endpoint below reproduced to within
floating-point rounding; the rows V5 does not use could not be compared. Nothing in the
pre-specification changed, and the analysis was not re-specified after seeing this result.
See `docs/data_sources.md` and §2b of `docs/validation.md`.

---

# Addendum B (pre-specified 2026-11-06, before the DrugCombDB data were analysed)

Only the file list, the two file headers and a few rows sampled at fixed byte offsets were
inspected (sources seen: O'Neil/Merck "ONEIL", "ALMANAC"; `Response` ≈ 100 at zero dose).

**Data.** DrugCombDB (Liu et al., NAR 2020), files `drugcombs_response.csv` (dose level;
BlockID, Row, Col, DrugRow, DrugCol, ConcRow, ConcCol, Response, units, source) and
`drugcombs_scored.csv` (ID = BlockID → Drug1, Drug2, Cell line, ZIP, Bliss, Loewe, HSA),
downloaded from drugcombdb.denglab.org with SHA-256 recorded at run time.

**Harmonisation rules (fixed in advance).**
* Cell line per block from the scored file (`ID` = `BlockID`).
* `Response` treated as viability percent (inhibition = 1 − R/100) **only for sources whose
  median zero-dose (vehicle) response is within 100 ± 10**; other sources are excluded and
  reported.
* study_id = `source`; records with `source` = ALMANAC get parent_dataset = `nci_almanac`.

## V6 — ComboTrans vs DrugCombDB published synergy scores (same blocks, real data)
For a random sample of 500 full-matrix O'Neil blocks (seed 20261103), compare ComboTrans
block scores (mean over combination cells, pp) with DrugCombDB's published ZIP, Bliss, Loewe
and HSA for the same block. Metrics per score: Spearman ρ across blocks, mean and median
absolute difference. Descriptive; expectation stated in advance: ρ > 0.9 for Bliss and HSA,
lower for Loewe and ZIP (implementation-dependent). Systematic offsets are reported, not
corrected (DrugCombDB's summary convention may include monotherapy cells).

## V7 — Cross-source reproducibility on dose-level data
Units: drug pair × cell line tested by ≥ 2 sources (after the harmonisation rules). For each
source the study effect is ComboTrans' mean Bliss (pp) over combination cells. For units with
exactly two sources (first two alphabetically if more): Spearman ρ between sources (bootstrap
95 % CI, 2000 resamples), direction table at ±10 pp, Cohen's κ, and replication rate of
synergy calls in each direction (Wilson 95 % CI). Additionally run the ComboTrans
reproducibility engine on every unit and report the distribution of statuses. If fewer than
20 units exist, V7 is reported as insufficient.

Scripts: `scripts/validate_drugcombdb.py`; outputs `validation/results/drugcombdb_*`.

---

# Addendum C (pre-specified 2026-11-14, before any effect value of these files was examined)

Only the following were inspected before writing this addendum: the figshare file list and
licence text, the glossary, the column headers, and structural columns (plate barcodes,
combination and cell-line identifiers, tissues, drug IDs and concentrations). No synergy,
viability or curve-fit value was read.

**Data.** Sanger anchored combination screens, Jaaks P, Coker EA et al., *Nature*
2022;603:166–173, figshare project 117084 (CC BY 4.0 with the provider's research-use
terms; no resale or commercial services):
* original screen, `Original screen_All tissues_fitted data.csv` (figshare 16843597,
  MD5 `786589e5eb556670cc7d24356487f8fd`, SHA-256
  `1188968ce7fdcfb66d03791cf266515b7c7a2794e1fc73c966dba40266ffa278`);
* validation screen, `Validation screen_All tissues_fitted data.csv` (figshare 16843600,
  MD5 `7cbc398261624ff3d9965669c1645a51`, SHA-256
  `dcbd4c3108d212fa771c52ae977c8e1c01a421162a2232cdc4273faf257b2775`).

Rows are per-plate curve fits (anchor × library × cell line × plate). Structure seen: original
296,707 rows, 3,106 plates, 125 cell lines, 2,025 combinations; validation 23,505 rows,
454 plates, 97 cell lines, 131 combinations. 4,760 combination × cell-line pairs occur in
both; **no plate barcode is shared**. In the original screen, 2,880 rows have a two-drug
anchor (`ANCHOR_ID` `1032|1372`).

## V8 — Within-laboratory replication: Sanger original vs validation screen

Purpose: a reproducibility baseline for H3. V5 (ALMANAC vs Sanger, κ 0.02) and V7
(ALMANAC vs O'Neil, κ ≈ 0) compare different laboratories, assays and designs. V8 compares
two screens from one laboratory with the same assay and design, so its agreement is an
approximate upper bound for what cross-laboratory comparisons could reach.

**Unit of analysis.** `COMBI_ID` (ordered anchor:library) × cell line (`SIDM`) × anchor
concentration, present in both screens with the same highest library concentration.
Excluded and counted: rows whose anchor or library ID contains more than one drug (`|`),
rows with missing `SYNERGY_DELTA_EMAX`, units whose library concentration differs between
screens. No exclusion on fit quality.

**Effect per screen.** Mean over plates of `SYNERGY_DELTA_EMAX` × 100 (Bliss-expected minus
observed viability at the highest library concentration; percentage points, positive =
synergy) — the same quantity V5 used for Sanger.

**Endpoints (descriptive; no acceptance threshold).**
1. Spearman ρ between screens, with a 95 % CI from a **cluster bootstrap over combinations**
   (`COMBI_ID`; units of one combination are not independent), 2000 resamples,
   seed 20261114.
2. Direction table at the ComboTrans threshold (synergy > +10 pp, antagonism < −10 pp, else
   additive), percent agreement and Cohen's κ (same cluster-bootstrap CI).
3. Replication rates: among units synergistic in the original, the proportion synergistic in
   the validation screen, and the reverse (Wilson 95 % CI, plus cluster-bootstrap CI).
4. Secondary: agreement of Sanger's own `Synergy` flag (a unit is flagged when > 50 % of its
   plates are flagged): percent agreement and κ.
5. Secondary: Spearman ρ for `SYNERGY_DELTA_XMID` (ΔIC50, log2 scale).
6. Replicate-noise reference: within the original screen, units with ≥ 2 plates, split by
   sorted barcode (first vs second plate); Spearman ρ and κ as in 1–2.
7. Comparison with V5 and V7: the V8 κ and ρ (with CIs) are reported beside the V5/V7
   point estimates.

**Interpretation rule, fixed in advance.** If the lower 95 % bound of the V8 κ exceeds the
V5 and V7 κ point estimates, the low cross-laboratory agreement is reported as mainly due to
between-laboratory differences (assay, design, cell stocks, conditions) rather than to noise
inherent in single-screen synergy calls. Otherwise, synergy calls are reported as noisy even
within one laboratory.

**Pre-stated caveats.**
* Selection: the validation screen re-tested combinations chosen from the original screen,
  probably for promising effects. Regression to the mean is therefore expected; the
  replication rate of original synergy calls is biased downward and ρ may be reduced by
  range restriction. This is reported, not corrected.
* The glossary's descriptions of `SYNERGY_EXP_AUC` and `SYNERGY_OBS_AUC` appear swapped;
  AUC-based metrics are not used.
* The unit is the anchor concentration, not the combination; results for combinations
  aggregate several correlated units (hence the cluster bootstrap).

Script: `scripts/validate_within_lab.py`; outputs `validation/results/within_lab_*`.

---

# Addendum D (pre-specified 2026-11-29, before the analyses below were run)

Already seen at this point: the V8 results at the ±10 pp threshold (Addendum C), including
the plate-split comparison within the original screen at ±10 pp, and the number of units by
plate count (20,079 units with ≥ 3 plates, 1,867 combinations). No result at any other
threshold and no comparison of averaged replicates had been computed.

**Data and units.** As in Addendum C (same files, exclusions and effect: mean ΔEmax × 100 per
unit). V9 uses the 9,154 V8 units; V10 uses units of the original screen with ≥ 3 plates.
Cluster bootstrap over `COMBI_ID`, 2000 resamples, seed 20261129.

## V9 — Synergy threshold calibration against an independent re-screen

For thresholds t ∈ {5, 7.5, 10, 12.5, 15, 20, 25, 30} pp (antagonism at −t):
1. Number of original-screen synergy calls (ΔEmax > t).
2. Replication rate: share of those calls with ΔEmax > t in the validation screen.
3. Direction replication: share of those calls with ΔEmax > 0 in the validation screen
   (the effect at least points the same way).
4. Cohen's κ of the three-class calls.
CIs by cluster bootstrap for 2–4.

**Decision rule, fixed in advance.** The analysis is descriptive and does **not** change the
default. A change to `synergy_threshold` is recommended to the user only if a threshold
t ≠ 10 has a direction-replication rate (endpoint 3) whose lower 95 % bound exceeds the
upper 95 % bound at t = 10, **and** keeps at least 50 % of the t = 10 synergy calls. If no
threshold qualifies, the 10 pp default is reported as consistent with the data, and the
curve is documented to help users choose. Any change would be a separate, versioned
rule-set release decided by the user.

## V10 — Do replicates improve single-screen synergy calls?

Units of the original screen with ≥ 3 plates; plates ordered by barcode. The third plate is
held out as the reference. Two predictors of its call (±10 pp):
* A: the first plate alone;
* B: the mean of the first two plates.
Endpoints: replication rate of synergy calls (A or B synergistic → held-out plate
synergistic), Cohen's κ against the held-out plate, and Spearman ρ, each with cluster-bootstrap
95 % CIs, plus the paired difference B − A (same resamples).

**Interpretation rule, fixed in advance.** If the 95 % CI of the B − A difference in κ
excludes 0 in favour of B, the report states that averaging two replicates measurably
improves the reliability of synergy calls, and the finding is offered as evidence for
requiring ≥ 2 biological replicates for the "strong" category (a rule change for the user to
decide). Otherwise, no such claim is made.

**Pre-stated caveats.** Plates of one unit in the original screen may share a batch or run
date, so V10 estimates plate-to-plate rather than fully independent reliability. V9 inherits
the selection caveat of V8 (validation combinations chosen from the original screen).

Script: `scripts/validate_thresholds.py`; outputs `validation/results/thresholds_*`.

# Addendum E (pre-specified 2026-12-14, before H4 was run)

Already seen at this point: the H1 results (docs/validation.md §2f), i.e. per-matrix mean
Bliss/ZIP, efficacy status, exposure limiting ratios and status for the 2,058 ALMANAC
matrices of the nine PK drugs. No translational category of any real combination has been
computed. Seen earlier: V5/V7/V8 cross- and within-laboratory replication.

## H4 — Does translational assessment re-prioritise synergy-only rankings?

**Data and units.** NCI-ALMANAC (checksummed, filtered to the nine drugs with curated PK as
for H1); unit = one dose matrix (drug pair × cell line, cancer model). Rule set 1.0.0,
curated PK as of 2026-12-12; no normal-model data, external evidence or trials are present,
so selectivity is insufficient by construction for every unit.

**Populations.** Primary: the 836 matrices whose two drugs both have curated Cmax (otherwise
the exposure dimension is insufficient by construction and the category is uninformative).
Secondary: all 2,058 matrices.

**Category.** `workflow.assess_combination(ws, drug_a, drug_b, cell_line)` (bootstrap off;
ALMANAC units have one biological replicate), mapped to the ordinal score of
`evidence.prioritization.CATEGORY_ORDER` (strong 5 … unclassified 0).

**Endpoints.**
1. Kendall τ-b between mean Bliss and category score, with a cluster bootstrap 95 % CI
   (resampling drug pairs, 2,000 resamples, seed 20261214).
2. Re-prioritisation: of the top third by mean Bliss, the number and proportion (Wilson 95 %
   CI) with category score ≤ 2 (limited/conflicting or insufficient), listed.
3. Descriptive: category distribution, and the dimension statuses driving each category.

**Interpretation rule, fixed in advance.** If the upper 95 % bound of τ-b is below 0.5, the
report states that the translational category is not a monotone function of synergy, i.e.
the assessment re-prioritises synergy-only rankings. Because selectivity and reproducibility
are insufficient for every ALMANAC unit, the category range is restricted; the report must
say so and must not present the result as evidence about clinical value.

# Addendum F (pre-specified 2026-12-15, before any H3 effect value was computed)

Already seen at this point: V5, V7 and V8 (cross- and within-laboratory replication), so the
low ALMANAC vs O'Neil agreement on ComboTrans-recomputed Bliss is known (V7, 594 units).
Inspected in the newly supplied files before writing this addendum: the header of
`drugcombs_scored.csv`, and its `ID`, drug and cell-line columns only (no score column).
The file's SHA-256 (`e821d366…0b7302`) is identical to the one used for V6/V7.

**Data and deviation from the plan in §"H2 and H3 status".** The formal H3 was deferred
until DrugCombDB per-unit data with standard errors could be downloaded again. The user
supplied `drugcombs_scored.csv` (block level: one row per dose block with DrugCombDB's
published ZIP, Bliss, Loewe, HSA), but **not** the dose-level `drugcombs_response.csv`.
H3 is therefore run on DrugCombDB's published block Bliss (pp) rather than on ComboTrans'
own recomputed Bliss. V6 showed the two agree closely (Spearman 0.97, mean offset −0.9 pp,
500 O'Neil blocks); this is reported as a deviation. The other supplied files
(`ThreeDrugCombs.csv`, `drug_chemical_info.csv`, `cell_Line.csv`, `drug_protein_links`)
carry no two-drug effect values and are not used.

**Sources.** The scored file has no source column. Sources are assigned by contiguous `ID`
ranges, checked against the block counts of the checksummed dose-level run (Addendum B):
O'Neil = IDs 1–92,208 (exactly the 92,208 O'Neil blocks; every V6 O'Neil BlockID lies in
it); CLOUD = 92,209–132,368 (exactly the 40,160 CLOUD blocks, all KBM-7); NCI-ALMANAC =
132,369–443,972 (311,604 blocks, all NCI-60 lines; more than the 227,324 ALMANAC blocks with
dose-level data); IDs ≥ 443,973 = other DrugCombDB studies, source unlabelled, treated as
one group "OTHER" whose internal independence is unknown.

**Unit and independence.** Unit = drug pair (`normalize_name`) × cell line
(`cell_line_key`), exact keys as in V7. Independent evidence unit = source (laboratory).
Blocks of one source for one unit are replicates within that source, never independent
units. Structure (counts only): 612 units are tested by ≥ 2 sources, all ALMANAC + O'Neil;
**no unit is tested by ≥ 3 sources**.

**Effect and variance per source × unit.** Effect y = mean DrugCombDB Bliss over the
source's blocks for the unit. Primary variance v = s²_source / n_blocks, where s²_source is
the pooled within-unit replicate variance of that source (pooled over all its units with
≥ 2 blocks in the whole file, weighted by degrees of freedom). Sensitivity: unit-specific
replicate variance where the unit has ≥ 3 blocks in that source, pooled otherwise.

**Endpoints.** Calls use `direction()` at ±10 pp (rule set 1.0.0). Cluster bootstrap over
drug pairs, 2,000 resamples, seed 20261215.
1. *Held-out direction concordance (primary).* Each source in turn is the discovery unit and
   the other is held out. Among discovery synergy calls, the proportion also synergistic in
   the held-out unit; the same for antagonism and for all non-additive calls pooled. Wilson
   95 % CI and cluster-bootstrap CI.
2. *Random-effects heterogeneity.* (a) Per unit, `random_effects([y_ALMANAC, y_ONEIL],
   [v_ALMANAC, v_ONEIL])` (DerSimonian–Laird): distribution of I² (median, IQR) and the
   proportion with I² ≥ `i2_high` (0.75). (b) Across units, `random_effects` on the paired
   differences d = y_ONEIL − y_ALMANAC with variance v_ONEIL + v_ALMANAC: overall I², τ²,
   and the mean difference with its HKSJ CI (systematic between-laboratory offset).
3. *Single-unit vs independently replicated (H3's comparison).* Requires units with ≥ 3
   independent sources (two to replicate, one held out). With none, it is reported as **not
   estimable**; it is not replaced by a within-laboratory proxy.
4. *Exploratory (not H3's sense of independence).* Discovery synergy calls whose 95 % CI
   (y ± 1.96 √v) lies wholly above +10 pp ("precise") vs the remaining synergy calls
   (point estimate only): held-out synergy concordance in each group, and their difference
   with a cluster-bootstrap CI.
5. *Check of the deviation.* Spearman ρ between these unit effects and V7's ComboTrans
   effects for the units in both tables, per source.

**Interpretation rule, fixed in advance.** If the upper 95 % (Wilson) bound of held-out
synergy concordance is below 0.5 in both directions, the report states that single-unit
synergy calls usually fail to replicate in an independent laboratory (H3's premise). If the
across-unit I² (2b) is ≥ 0.75, between-laboratory differences, not within-laboratory
sampling error, are reported as the main source of disagreement. H3 proper (replicated more
reproducible than single-unit) is reported as untested on these data.

**Pre-stated caveats.** ALMANAC and O'Neil differ in design (3×3/5×3 vs 4×4 matrices),
concentrations, readout and duration; DrugCombDB's Bliss summary conventions apply to both.
Source assignment by ID range is an inference, verified only by block counts and cell-line
vocabulary. The ALMANAC blocks per unit (1–3) may come from different screening centres, and
O'Neil's four blocks are technical replicates of one experiment, so the within-source
variances may understate biological variability.

Script: `scripts/run_h3.py`; outputs `validation/results/h3/`.

## H2 and H3 status at this date
H2 needs matched normal-model dose matrices; none of the integrated sources (ALMANAC,
Sanger, O'Neil via DrugCombDB) contain any, so H2 is not run. H3's question is answered
descriptively by V5, V7 and V8; a formal H3 (held-out concordance with random-effects I²)
needs per-unit standard errors, which the committed V7 unit table does not hold, and is
deferred until DrugCombDB can be downloaded again. *Update 2026-12-15:* the formal H3 is
pre-specified in Addendum F (above) and was run on DrugCombDB block scores.

---

# Addendum G (pre-specified 2026-12-15, before any normal-cell value was retrieved)

**Why this addendum exists.** H2 as written needs matched normal-model dose matrices. No
public resource screens drug *pairs* on non-malignant cells at scale, so H2 cannot be tested
as specified and remains not run. This addendum defines **H2-proxy**, a deliberately weaker
substitute built from *single-drug* potency on non-malignant human cell lines. H2-proxy is a
proxy for the toxicity side of selectivity: it says nothing about whether a *combination* is
selective, and it is labelled as a proxy in every output and write-up. It does not close H2.

Already seen at this point: per-matrix mean Bliss/ZIP, efficacy status and exposure status
for the 2,058 ALMANAC matrices of the nine PK drugs (H1 §2f, H4 §2g). Not seen: any
normal-cell potency value, and any pooled ALMANAC monotherapy IC50 (H1/H4 used per-matrix
fits only).

## Data

**Cancer side.** NCI-ALMANAC (checksummed file, same nine drugs as H1/H4). For each
drug × cell line, all monotherapy wells of that drug in that line are pooled across plates
and partner drugs and fitted with `efficacy.dose_response.fit_hill` (bottom fixed at 0) on
inhibition = 1 − growth fraction. IC50_cancer is the absolute IC50; drug × line pairs whose
fit fails, is censored, or has R² < 0.8 are dropped (reported as coverage loss).

**Normal side (the proxy).** ChEMBL REST API, release current on the retrieval date, five
non-malignant human lines fixed here before retrieval: MRC5 (CHEMBL614181), WI-38
(CHEMBL614391), IMR-90 (CHEMBL612577), HUVEC (CHEMBL613979), HaCaT (CHEMBL614392). HEK293 is
excluded as a comparator (adenovirus-transformed embryonic kidney). Activities are kept when
`standard_type` ∈ {IC50, GI50, CC50}, `standard_units` = nM and `standard_relation` = '='
(censored values excluded); the retrieved rows are committed to
`data/reference/normal_cell_toxicity_proxy.csv` with ChEMBL activity, assay and document ids.
Per drug, the proxy toxicity concentration is the **geometric mean** of its kept activities,
and the spread is reported as the min–max range; a drug with no kept activity has no proxy
value and is excluded from the endpoints (reported, never imputed as "non-toxic").

## Endpoints

Unit = one ALMANAC dose matrix (drug pair × cell line) whose two drugs both have a proxy
value and whose two monotherapy IC50s in that cell line are both estimable.

1. **Proxy window per drug × cell line:** W = IC50_proxy_normal / IC50_cancer (log10
   reported). W > 1 means the drug is more potent on the cancer line than on the
   non-malignant reference.
2. **Primary:** Spearman correlation between the matrix mean Bliss and min(W_a, W_b), the
   narrower of the pair's two windows, with a cluster bootstrap 95 % CI over drug pairs
   (2,000 resamples, seed 20261215).
3. **Secondary:** the same correlation against the geometric mean of W_a and W_b.
4. **Descriptive:** per-drug proxy values, their n and range, the drugs with no proxy data,
   and the matrices lost at each step.

**Interpretation rule, fixed in advance.** If the 95 % CI of the primary correlation excludes
0 and is positive, the report states that, *on this proxy and with its coverage*, more
synergistic combinations tend to pair drugs with wider monotherapy windows. If it excludes 0
and is negative, the opposite is stated. If it includes 0, the report states no association
was detectable. In all three cases the report must state that the proxy mixes literature
assays with different readouts, exposure durations and laboratories, that it replaces a
matched normal-cell *combination* matrix with single-drug values, and that it cannot support
any claim about combination selectivity or clinical safety. If fewer than two drug pairs or
fewer than ten matrices survive, the endpoints are reported as not estimable and only the
coverage description is given.

**Pre-stated caveats.** ChEMBL rows come from unrelated publications and are not matched to
the ALMANAC protocol (48 h, sulforhodamine B, NCI-60 conditions); "non-malignant" lines
include an immortalised keratinocyte line; publication bias favours compounds and lines with
reported selectivity; a geometric mean over heterogeneous assays is a summary of convenience,
not a measurement; and 2D normal-cell potency captures no organ, immune or cumulative
toxicity. Script: `scripts/run_h2_proxy.py`; outputs `validation/results/h2_proxy/`.

---

# Addendum H (pre-specified 2026-12-15, before any result of the widened run was computed)

H2-proxy under Addendum G produced no estimable endpoint: of 540 drug × cell-line ALMANAC
monotherapy fits only 91 met the 4PL acceptance rule, and no cell line had an acceptable fit
for both drugs of a pair that also had proxy values. This addendum changes **one** thing, the
cancer-side potency definition, and leaves the proxy, the endpoints and the interpretation
rule as Addendum G fixed them. H2 itself is still not run, and H2-proxy is still a proxy: it
measures a monotherapy window, not combination selectivity, and nothing about clinical safety.

Already seen at this point: everything in Addendum G's run (§2h) — the per-drug proxy values,
the 91/540 fit outcome, the 26 surviving drug × cell windows (bortezomib 0.12–0.35, vorinostat
5.1–8.4) and the zero matrices. Also seen: a scan of nine further non-malignant ChEMBL cell
lines (below). Not computed, and not inspected in any form: any potency under the new
definition, any window derived from it, and any correlation with synergy.

## Why not simply widen the proxy

Nine further non-malignant human lines were checked in ChEMBL on 2026-12-15 — MCF-10A
(CHEMBL614321), NHDF (CHEMBL614200), RPTEC (CHEMBL614883), BJ (CHEMBL614358), HFF
(CHEMBL614071), HFF-1 (CHEMBL4296427), PBMC (CHEMBL613107), CCD-18Co (CHEMBL4296405) and
THLE-2 (CHEMBL4296500) — for the five drugs that Addendum G left without a proxy value. The
only hit was a censored one, axitinib > 25 µM on NHDF (activity 19295281), which is a lower
bound and cannot enter a ratio. Widening the panel therefore does not unblock the drugs whose
ALMANAC curves are usable (axitinib, crizotinib, cisplatin); the binding constraint is the
cancer-side fit, which is what this addendum addresses. The censored values seen so far are
recorded in `data/reference/normal_cell_toxicity_proxy_censored.csv` and used nowhere.

## Change: model-free cancer potency

For each drug × cancer cell line, pooled monotherapy wells (as in Addendum G) are reduced to
the median inhibition per distinct concentration, and the potency is the concentration at
which that median curve first reaches 50 % inhibition, by log-linear interpolation between the
bracketing concentrations. At least three distinct positive concentrations are required. If
the median never reaches 50 %, or already exceeds it at the lowest concentration, the value is
censored and the drug × cell line is excluded (reported, never imputed). No curve model and no
R² gate apply, because none is fitted; ALMANAC's three-to-eleven point monotherapy series are
too short for a 4PL to be identifiable, which is what Addendum G ran into. Monotonicity is not
imposed; the proportion of non-monotone median curves is reported.

## Endpoints, unchanged from Addendum G

Unit, proxy side, window W = IC50_proxy_normal / IC50_cancer, primary endpoint (Spearman of
mean Bliss against min(W_a, W_b) with a cluster bootstrap over drug pairs, 2,000 resamples,
seed 20261215), secondary endpoint, interpretation rule and the < 10 matrices / < 2 pairs
not-estimable rule are exactly as fixed in Addendum G, as are its pre-stated caveats about the
proxy. One addition: the strict 4PL potency of Addendum G is reported beside the primary
result as a sensitivity analysis, and a disagreement between the two is reported as a
dependence on the potency definition rather than resolved in favour of either.

**Pre-stated caveats, additional to Addendum G's.** An interpolated 50 % crossing is a
threshold read-off, not a fitted parameter: it ignores curve shape, is sensitive to the dose
grid, and on a noisy or biphasic curve the first crossing may not be the pharmacologically
meaningful one. Taking the median across pooled wells hides between-plate spread, which the
4PL route at least penalised through R². The widened coverage therefore buys quantity at the
cost of precision, and the comparison with Addendum G's definition is the honest statement of
how much the answer depends on that choice. Script: `scripts/run_h2_proxy.py --potency
interpolated`; outputs `validation/results/h2_proxy_wider/`.

# Addendum I (pre-specified 2026-12-23, before any breadth value was computed)

This addendum fixes the breadth-of-synergy metric's unit, its synergy call per unit, its
**broad/narrow cut-offs**, its insufficient-evidence rule and its effect on the category, for
the dimension of implementation plan §7 (decision D2). It is written and committed before any
breadth score, distribution or demotion count exists. The cut-offs are the one uncalibrated
choice in the dimension that can move the whole result — four of nine panels and six of nine
panels demote a different set of combinations — so they are fixed here rather than chosen
after seeing how they perform, as the project's eight previous addenda fixed their own
thresholds.

**Scope, and what this addendum deliberately does not fix.** The clinical-toxicity reference
standard of decision D1 (plan §6) does not exist, so nothing here is validated against
toxicity. The inclusion criteria for the positive and negative toxicity sets, and the
concordance endpoint against them, require their own dated addendum before any such claim is
made; until that exists every breadth output is **descriptive**. The comparison against
Meyer's published O'Neil result (plan §7.6) is likewise deferred to that addendum, because
pre-specifying a cut-off and an external comparison in the same document invites the second to
inform the first.

Already seen at this point: everything in Addenda A–H and the committed results under
`validation/results/`, including V9's threshold-calibration curve, which found no threshold
qualifying to replace 10 pp. Inspected in `drugcombs_scored.csv` on 2026-12-23 for this
addendum, **identifier columns only** (`ID`, `Drug1`, `Drug2`, `Cell line`; no score column
was loaded by the code that produced these counts): the coverage grid, i.e. how many distinct
cell lines each drug pair is tested in. O'Neil (IDs 1–92,208, source ranges as fixed in
Addendum F): 583 unordered pairs, each tested in exactly 39 cell lines, no pair with fewer.
The ALMANAC slice (IDs ≥ 132,369): 41,973 unordered pairs over 92 cell-line labels, of which
31,439 appear in a single cell line and 5,129 in 30 or more. **Not inspected and not computed
in any form:** any synergy value, any per-unit or per-pair synergy call, any breadth fraction,
and the ALMANAC `PANEL` column itself, which this file does not carry — per-pair panel
coverage is therefore unknown at this date and is a reported output of the run, not an input
to these cut-offs.

## Units, and the synergy call within a unit

Two quantities, computed and reported separately and **never collapsed into one** (D2):

* **Panel-level breadth, on NCI-ALMANAC.** Unit = one of the nine tissue panels (`PANEL`).
* **Cell-line-level breadth, on O'Neil** (DrugCombDB's O'Neil blocks). Unit = one cell line.

A unit is **tested** for a pair when it has at least one estimable per-matrix synergy value
for that pair. A tested unit is **synergistic** when the median of its estimable per-matrix
mean Bliss values exceeds **+10 pp**, the existing `synergy_threshold`, strictly greater, as
in V8 and V9. The median, not the mean and not "any matrix in the unit", because an ALMANAC
panel holds five to nine cell lines and O'Neil's cell lines hold four blocks each: an
any-matrix rule would make breadth increase with how many lines a panel happens to contain,
which is a property of NCI's panel construction and not of the drug pair.

**Breadth fraction** = synergistic tested units / tested units. The denominator travels with
the numerator in every output — the dimension's `uncertainty` list, the report writers, the
dashboard and the evidence graph — and a fraction is never reported without it. A pair
synergistic in 3 of 3 panels and one synergistic in 7 of 9 are not the same evidence.

## Cut-offs, fixed here

On the breadth fraction *f*, for both quantities:

| Status | Rule |
|---|---|
| `insufficient` | fewer than **4** tested units, **or** tested units spanning fewer than **2** distinct tissues |
| `narrow` | *f* ≤ **1/3** |
| `broad` | *f* ≥ **2/3** |
| `context_dependent` | 1/3 < *f* < 2/3 |

The insufficient rule is applied first and overrides the others. On nine panels the cuts fall
exactly on integers: ≤ 3 of 9 is narrow, ≥ 6 of 9 is broad, 4 and 5 of 9 are
context-dependent. Both bounds are inclusive, so 6/9 = 2/3 is broad and 3/9 = 1/3 is narrow
and no value falls in a gap.

**Why thirds.** (1) They are the coarsest partition that still leaves a genuine middle class,
matching the shape of every other threshold pair in `evidence_rules.yaml`, where
`min_selectivity_index` / `max_nonselective_index` and `min_mean_inhibition_difference` /
`max_nonselective_difference` likewise leave a context-dependent band rather than splitting at
one point. (2) On the nine-panel grid they are expressible without rounding, which is exactly
the 4-of-9-versus-6-of-9 question: a cut at 6 makes "broad" mean a clear majority of tumour
lineages, which is what the non-specificity argument claims; a cut at 4 would call "broad" a
minority of panels. (3) The direction is unfavourable and the modifier only demotes, so the
asymmetric risk is a false *broad*, and the higher bar is the conservative one. At n = 9 the
Wilson 95 % interval on 4/9 runs 0.19–0.73 and on 6/9 runs 0.35–0.88: at 4/9 the
point estimate cannot be told from one half, nor from narrow, by the data behind it.

**Why a minimum of 4 tested units.** Four is the smallest denominator at which no single unit
can move a pair between `narrow` and `broad`: at n = 4 narrow needs ≤ 1 and broad ≥ 3, so one
unit's change always passes through `context_dependent`. At n = 3 a single unit flips 1/3
(narrow) to 2/3 (broad), which would make the status an artefact of one cell line's noise. At
n = 4 and n = 5 the status nevertheless carries a mandatory low-denominator caveat, and the
dimension's `uncertainty` entry states how many units' change would alter the call.

**Why a minimum of 2 distinct tissues.** D2's constraint: a pair tested in only one tissue
returns `insufficient`, never `narrow`, because untested is not the same as negative. This is
the same discipline as the selectivity dimension's, whose value is that it never reads absence
of a normal-cell comparator as safety; this dimension must not read absence of cross-tissue
testing as specificity. The tissue count is reported beside every cell-line-level fraction,
because O'Neil's 39 lines span far fewer than 39 tissues: cell-line-level breadth measures
breadth across lines, and is labelled as such in every output, never as tissue breadth.

## Effect on the category, fixed here

Breadth is a **modifier**, not a fifth dimension of the `STRONG` rule (plan §7.5). `classify()`
keeps its four-dimension logic, and:

1. `broad` demotes the category by exactly **one** ordinal step of
   `evidence.prioritization.CATEGORY_ORDER`, never below the lowest classified category.
2. `narrow` never promotes, and `context_dependent` changes nothing.
3. `insufficient` breadth is recorded and reported but does **not** count towards
   `categories.max_insufficient_dimensions_for_classification`. Were it to count, adding the
   dimension would change the category of units whose other four dimensions are unchanged —
   on ALMANAC, where selectivity is already insufficient for all 836 matrices, that alone
   would reclassify the whole population, and the change would be an artefact of the
   dimension's arrival rather than of any evidence.

Item 3 is the coupling most easily got wrong and is called out for the user to override if she
wants breadth to count towards insufficiency; the default fixed here is that it does not.

## Pre-specified reporting, and the sensitivity analysis

Descriptive, with no acceptance threshold, since no toxicity reference standard exists:

1. The joint distribution of breadth fraction and denominator, per quantity, and the number of
   pairs in each status.
2. A Wilson 95 % interval on each pair's fraction, and a cluster bootstrap over drug pairs
   (2,000 resamples, seed 20261223) for any population-level proportion, following H1's and
   H4's precedent.
3. The number of units demoted by rule 1 above, with the demotions listed.
4. **Sensitivity, fixed in advance, not fitted:** the same three counts recomputed at cut-off
   pairs (1/3, 1/2), (1/3, 2/3) and (1/4, 3/4), and at synergy thresholds 7.5, 10 and 12.5 pp.
   This is published beside the primary result so that the dependence of the demotion set on
   the cut-off is visible. The primary result remains the (1/3, 2/3) pair at 10 pp whatever
   the sensitivity analysis shows; a change of default would be a separate, versioned rule-set
   release decided by the user, exactly as V9's rule provided for `synergy_threshold`.

## Pre-stated limitations

* **The cut-offs are not calibrated against anything.** They are documented heuristics with
  the same status as `min_selectivity_index: 3.0`, and the `breadth` block in
  `configs/evidence_rules.yaml` says so. No empirical result supports 1/3 and 2/3 over 1/4 and
  3/4; the argument above is one of expressibility, symmetry and asymmetric risk, not of fit.
* **The choice moves the result.** Pairs in the 4-5 of 9 band are `context_dependent` and are
  not demoted; a later move of the broad cut to 4/9 would demote exactly them. Their count is
  reported so the size of that set is visible.
* **Nine groups give wide intervals.** A status call at n = 9 will often have a Wilson interval
  spanning two statuses. Reporting the interval beside the status is mandatory, and the
  interval, not the status, is what a reader should weigh.
* **The panel median rests on few lines.** ALMANAC's panels hold five to nine cell lines, so a
  panel's synergy call is a median over a handful of matrices with one biological replicate
  each; all records share one publication, so repeats within a panel are not independent.
* **Breadth inherits the 10 pp synergy threshold.** V9 found no threshold that qualified to
  replace it, which is not the same as establishing it as optimal. The 7.5/10/12.5 pp
  sensitivity above is the honest statement of that dependence.
* **Nothing here is validated.** Breadth as a toxicity signal rests on Meyer *et al.* and on
  clinical observation, not on any analysis in this repository, and the framework has never
  validated a translational category against a clinical outcome. Until decision D1's reference
  standard is assembled and pre-specified, a `broad` status means *synergy was seen in most of
  the units tested* and nothing more.

---

# Addendum J (pre-specified 2026-12-23, before any toxicity row was curated and before any breadth value was computed)

This addendum fixes the **clinical-toxicity reference standard** of decision D1 (plan §6): what
goes into the positive set and at what level of evidence, how the negative set is built, which
pairs are curated at all, the **concordance endpoint** of breadth against the set, the
comparison with Meyer *et al.*'s published O'Neil result, and the rule for what counts as a
result. It is the addendum Addendum I deliberately deferred to, and it is written and committed
before any row of the set exists and before any breadth score, distribution or demotion count
exists.

**Lettering.** Plan §6.3 calls this document "Addendum I"; that letter was taken on the same day
by the breadth-threshold addendum above, so the toxicity reference standard is Addendum J. The
two are the pair the plan describes, in the order it requires: thresholds (I) and the standard
they will one day be tested against (J), both fixed before either is computed.

**Why it is separate from Addendum I, and why that order is not a loophole.** Pre-specifying a
cut-off and the external comparison that judges it in one document invites the second to inform
the first. Addendum I fixed the cut-offs on expressibility and asymmetric risk, with no
toxicity set in view; this addendum fixes the test, and **explicitly forbids** any revision of
Addendum I's cut-offs in response to how they perform here (§"Interpretation rule"). The
reverse order — standard first, then thresholds — would have had the same problem the other way
round.

**Already seen at this point:** everything in Addenda A–I and the committed results under
`validation/results/`, including V9's threshold curve, H4's category distribution, the H2-proxy
outcome (ρ = 0.20, CI −0.10 to 0.50) and the SynToxProfiler T-PLL design counts. **Not seen,
not retrieved and not computed in any form:** any row of the toxicity set, any candidate pair
list, any label or trial record retrieved for this purpose, any breadth fraction, any breadth
status and any concordance figure. The curation has not started; this document is what has to
exist before it does.

## 1. Unit, and what "the same pair" means

Unit = **unordered drug pair**, keyed by `harmonization.drug_normalization.normalize_name` on
both members, exactly as in V7 and Addendum F. Cell line and tissue play no part in the
reference standard: clinical toxicity is a property of the pair as given to people, and the
breadth quantities are already per pair. Salt forms, prodrugs and formulations collapse to the
parent name; where they do not collapse automatically the row records the mapping explicitly
and the mapping file is committed with the set. A pair whose members cannot both be resolved to
a screen drug is not curated (§3).

## 2. The positive set: documented, dose-limiting clinical toxicity

### 2.1 The strict criterion (D1: "strict")

A pair enters the positive set only when at least one of the following is **documented for the
two drugs given together in humans**. An increase in adverse-event frequency, a tolerability
comment, or a warning that does not constrain dose is **not** sufficient.

| Code | Criterion |
|---|---|
| **A** | A trial **of the combination** was terminated, suspended or withdrawn with a stated reason naming toxicity, intolerability or safety (ClinicalTrials.gov `whyStopped`, verbatim quote recorded). |
| **B** | An FDA label carries a **boxed warning**, a contraindication, or a mandatory dose-modification instruction that **names co-administration** of the two drugs. |
| **C** | The *Med* paper (Meyer CT *et al.*, *Med* 2026;7(5):101103) names the pair as clinically toxic. |
| **D** | A published phase I report of the combination gives a recommended phase 2 dose or MTD for at least one component that is **≤ 50 % of that component's approved or recommended single-agent dose**, attributed to combination toxicity. |

Criterion D's 50 % is a fixed, stated, uncalibrated cut: "doses were cut substantially" needs a
number to be checkable, and half the single-agent dose is the roundest defensible one. It is
recorded here as a heuristic of the same status as `min_selectivity_index`, not as a measured
boundary, and the sensitivity analysis in §6 re-runs the endpoint without tier T4 entirely.

### 2.2 The four sources, tagged and unequal (D1: "four but not equally")

Each row records its source, its criterion code, the verbatim supporting quote, a resolvable
identifier (NCT number, label set-id or DOI/PMID), the retrieval date, and a level from
`core/enums.EvidenceLevel` — the same enumeration the rest of the framework ranks evidence by.

| Tier | Source | `EvidenceLevel` | Criterion |
|---|---|---|---|
| **T1** | FDA label: boxed warnings, contraindications, dose-modification sections | `regulatory_approval` | B |
| **T2** | ClinicalTrials.gov: trials terminated/suspended/withdrawn for toxicity | `early_clinical_outcome` or `late_clinical_outcome` by phase | A |
| **T3** | The *Med* paper's named combinations (the anchor cases, in by construction) | `late_clinical_outcome` | C |
| **T4** | Published phase I dose-reduction reports | `early_clinical_outcome` | D |

**"Weighted unequally" is implemented as a strict tier ordering with tier-stratified analysis,
not as numeric weights.** The endpoint is computed on T1–T3 (the primary positive set) and
again on T1–T4 (the sensitivity set), and the tier of every positive row is reported in the
result table, so a reader can see which rows carry the set. Multiplying a tier by a number
would be a calibration nobody has performed; a stratification is the same information without
that pretence. T4 is never pooled into the primary set, as plan §6.2 requires.

**Registration is never an outcome.** A pair appears in no tier because a trial of it exists.
This is the framework's own standing rule (`biology/clinical_trials.py` returns
`CLINICAL_TRIAL_REGISTERED`, which `evidence_grading.py` excludes from clinical support), and
it holds here without exception. A *termination record* is an outcome and is admissible; a
registration is not.

## 3. The intersection, computed before the curation (plan §6.1)

A toxicity list whose pairs are not in the screens validates nothing, so the first step of the
curation — before any row is written — is the intersection, and it is a **reported output**:

1. Build the candidate pair list from the four sources' drug vocabularies.
2. Resolve both members with `normalize_name` against the ALMANAC and O'Neil drug
   vocabularies already in the repository.
3. Report the counts: candidates, resolvable, and **scoreable** — present as a pair in
   NCI-ALMANAC (for panel-level breadth) and in DrugCombDB's O'Neil blocks (for cell-line-level
   breadth), reported **separately per screen**, since a pair can be scoreable in one and not
   the other.
4. Curate only scoreable pairs. Non-scoreable candidates are listed with their source, never
   discarded silently, so a later screen can pick them up.

Panel-level breadth needs ALMANAC's `PANEL` column, which `drugcombs_scored.csv` does not
carry (Addendum I); the ALMANAC source file supplies it, and per-pair panel coverage is an
output of the run, not an input here.

## 4. The negative set: routine co-administration without excess toxicity (D1: "use the negative set")

Without a negative set any metric looks predictive against positives alone, so the negative set
is part of the standard, not an optional comparison. A pair enters it when **all** of:

* **N1** — the two drugs are given together as a matter of routine practice: they appear
  together in the Dosage and Administration section of an FDA label for either drug, or in a
  completed registered trial of the combination that has posted results.
* **N2** — **none** of criteria A–D is satisfied for the pair, on the same four sources, searched
  with the same effort as for the positive set (the search is recorded, so "not found" is a
  documented negative result and not an absence of looking).
* **N3** — at least one completed trial of the combination reports safety outcomes and was not
  terminated for toxicity.

**Absence of evidence is not a negative.** A pair with no records in any of the four sources is
**unlabelled**: it enters neither set, and the count of unlabelled scoreable pairs is reported.
This is the same discipline Addendum I fixed for breadth itself (untested is not narrow) and the
selectivity dimension's founding rule (no normal-cell data is not safety). Treating unlabelled
pairs as negatives would inflate any concordance figure computed here, which is exactly the
failure this document exists to prevent.

A pair satisfying both the positive criteria and N1–N3 is **excluded and listed** as conflicting;
it is not assigned to whichever set favours the result.

**No matching.** Negatives are not matched to positives on drug class, era or line of therapy.
Matching on class would remove much of the signal the hypothesis is about (classes with
overlapping marrow toxicity are the mechanism), and matching on anything else needs a model
nobody has fitted. The composition of both sets by drug class and approval decade is reported as
a descriptive table instead, because class imbalance is the leading confounder of the endpoint
and a reader must be able to see it.

## 5. Curation procedure, provenance and ordering

* The set is committed as `data/reference/clinical_toxicity_reference.csv` (positives, negatives
  and conflicts in one file with a `set` column), with the row schema of §2.2 plus `criterion`,
  `tier`, `quote`, `source_id`, `source_url`, `retrieved_on`, `curator` and `curation_status`.
* Every row starts at `curation_status = draft_unreviewed`, following
  `pharmacokinetics/label_curation.py`; ComboTrans reads no draft file, so nothing enters an
  analysis until the curator marks the row reviewed. Registration in `configs/datasets.yaml`
  lands with the curated file, not with this addendum.
* **One curator (Fatima Asseidali).** There is no second reader, so no inter-rater agreement can
  be reported and none will be claimed. The mitigation is that every row carries the verbatim
  quote and a resolvable identifier, so any reader can check the call without repeating the
  search.
* **Ordering rule.** The breadth run is not executed until the set is committed, and the
  curation is done without any breadth value in view. The commit order in the repository is the
  evidence of this, as it is for the eight addenda before it.

## 6. The endpoint: concordance of breadth with the reference standard

Computed **separately for the two breadth quantities** of Addendum I (ALMANAC panel-level and
O'Neil cell-line-level) and never pooled. Pairs whose breadth status is `insufficient` are
**excluded and counted**, not read as "not broad". Cluster bootstrap over drug pairs, 2,000
resamples, seed 20261223, following H1, H4 and Addendum I.

1. **Primary — risk difference.** The proportion `broad` among positives minus the proportion
   `broad` among negatives, with a cluster-bootstrap 95 % CI and Wilson intervals on each
   proportion. Reported with both denominators beside it.
2. **Secondary — ranking.** AUROC of the continuous breadth *fraction* for separating positives
   from negatives (bootstrap CI as above). The fraction carries information the three-class
   status discards, and an AUROC does not depend on Addendum I's cut-offs at all — which is the
   point of reporting it beside a figure that does.
3. **Secondary — the 2×2 table** at the `broad` cut, with Fisher's exact test, and the
   tier-stratified repetition of endpoint 1 (T1–T3 primary, T1–T4 sensitivity, and each tier
   alone where its count allows).
4. **The external comparison (deferred here by Addendum I, plan §7.6).** Cell-line-level breadth
   on O'Neil is compared with Meyer *et al.*'s published figures on the same dataset. Both
   scorings are run and both reported: DrugCombDB's published block Bliss and ComboTrans'
   recomputed Bliss. Which scoring produced which figure is stated in every sentence that gives
   one, because the two agree only moderately on ALMANAC (ρ 0.75) and disagree on which units
   are synergistic at all (report §5.6, E1). A disagreement between scorings is reported as a
   dependence on the scoring, not resolved in favour of either.
5. **Descriptive:** the §3 intersection counts, the composition tables of §4, the status
   distribution in each set, and the pairs in each cell of the 2×2 table, listed by name.

**Not-estimable rule, fixed in advance.** For a given screen, endpoints 1–3 require at least
**10 positive and 10 negative scoreable pairs with a non-`insufficient` breadth status in that
screen**. Below either count the endpoints are reported as **not estimable** for that screen and
only §3's coverage description and the listed pairs are given. Given that 583 O'Neil pairs and
41,973 ALMANAC pairs are mostly older cytotoxics and that the positive criteria are strict, a
not-estimable outcome on one or both screens is a realistic result of this design, and it is
reported as such rather than rescued by loosening the criteria.

**Interpretation rule, fixed in advance.**

* If the lower 95 % bound of the primary risk difference is above 0 **and** the lower bound of
  the AUROC is above 0.5, on **both** scorings for O'Neil, the report states that *on this
  reference standard and with its coverage*, broadly synergistic pairs are more often pairs with
  documented dose-limiting clinical toxicity. That is an association in a curated, strongly
  selected set — **not** a validation of breadth as a safety filter, not a calibration, and not a
  claim that breadth predicts toxicity for any pair outside the set.
* If the interval includes 0, the report states that no association was detectable at this
  coverage, and does not present the direction of the point estimate as a finding.
* If the interval is wholly below 0, the opposite association is reported with the same
  caution, and the breadth dimension's premise is recorded as unsupported on these data.
* **In all cases the Addendum I cut-offs stay as fixed there.** No cut-off, no synergy threshold
  and no insufficiency gate is revised in response to this endpoint. Any change would be a
  separate, versioned rule-set release decided by the user, exactly as V9 provided for
  `synergy_threshold`.
* **In all cases breadth outputs remain descriptive for classification** until the user decides
  a rule-set release. A favourable result here does not by itself switch the demotion rule on.

## 7. Pre-specified sensitivity analysis (fixed in advance, not fitted)

Each item is reported beside the primary result, never in place of it:

1. Positive set **T1–T3** (primary) versus **T1–T4** (with phase I dose-reduction reports).
2. Criterion D's dose-reduction cut at **50 %** replaced by 33 % and 25 %.
3. Addendum I's cut-off pairs **(1/3, 1/2)**, **(1/3, 2/3)** and **(1/4, 3/4)**, and synergy
   thresholds **7.5, 10 and 12.5 pp** — the same grid Addendum I fixed, so the dependence of the
   concordance on the cut-off is visible rather than hidden behind one number.
4. `insufficient`-breadth pairs excluded (primary) versus counted as not-broad (reported only as
   a sensitivity, because counting them is the error §6 forbids for the primary).
5. Both scorings on O'Neil, as §6.4.

## 8. Alternatives considered and rejected

* **Any documented excess toxicity ("loose").** Rejected per D1 and on its own merits: labelled
  warnings about overlapping toxicity are near-universal for cytotoxic pairs, so the positive set
  would approach the whole intersection and the endpoint would be uninformative by construction.
* **Pooling the four sources into one unweighted set.** Rejected: the four establish different
  things, and a reader cannot see that in a pooled count. Tiers plus stratification keep the
  distinction without inventing weights.
* **Numeric source weights.** Rejected: any number chosen would be an uncalibrated constant
  entering the headline figure, which is precisely what §2.2 avoids by stratifying.
* **FAERS / openFDA adverse-event reports as a fifth source.** Rejected: spontaneous reports have
  no denominator, strong reporting and notoriety bias, and rarely attribute an event to a
  combination rather than a drug. Attractive because it is large and machine-readable, which is
  the wrong reason.
* **Unlabelled pairs as negatives.** Rejected: it is the "absence is safety" error the framework
  exists to avoid, and it would inflate every figure in §6.
* **Matched negatives.** Rejected: see §4 — matching on class removes the mechanism under test;
  the composition tables report the imbalance instead.
* **The SynToxProfiler healthy-donor arm as the reference standard.** Rejected as a *standard*:
  one T-PLL patient and one healthy volunteer, no replicates of any kind, and an *ex vivo*
  mononuclear-cell readout is not a clinical outcome. It remains the project's one genuinely
  matched efficacy-and-toxicity measurement and a valuable **independent, non-clinical**
  comparison, but it cannot stand in for documented human dose-limiting toxicity, and conflating
  the two would be the same category error as the ChEMBL monotherapy proxy.
* **Curating the set after computing breadth, "to know which pairs are worth curating".**
  Rejected: that is fitting the reference standard to the metric. The §3 intersection is how
  curation effort is directed without seeing a single score.
* **No reference standard at all, breadth reported descriptively for ever.** Rejected as the
  status quo this addendum exists to end — but note that it remains the *outcome* if the §6
  not-estimable rule fires, and that outcome is reported plainly rather than avoided.

## 9. Pre-stated limitations

* **The reference standard is conditioned on having reached humans.** Only pairs someone chose to
  give to people can appear in either set, and those were chosen for mechanistic rationale and
  tolerability expectations. Breadth is computed on cell lines screened for other reasons
  entirely. The two populations overlap only where a pair happens to be both, and that overlap is
  small and not random.
* **Both sets are small and will stay small.** The strict criteria, the §3 intersection and
  ALMANAC's and O'Neil's largely pre-2010 drug vocabularies all push the same way. Wide intervals
  are expected, and the not-estimable rule is likely enough to be worth stating as a probable
  outcome rather than a safeguard.
* **One curator, no second reader, no inter-rater agreement.** §5.
* **Label and literature bias.** Boxed warnings accumulate on older and more widely used drugs;
  negative phase I results are under-published; a trial terminated for toxicity is more findable
  than one quietly dose-reduced. All three bias the positive set towards well-studied pairs.
* **Association is not prediction, and concordance is not validation.** Even the most favourable
  outcome in §6 is a retrospective association in a curated set. The project has never validated
  a translational category against a clinical outcome, and this endpoint does not do so either:
  it tests one dimension's signal against a reference standard assembled for that purpose.
* **Two quantities, two chances.** Reporting ALMANAC and O'Neil separately means two primary
  figures. Neither is selected on its result: both are reported whatever they show, and no
  combined figure is computed, so there is nothing to choose between.
* **The 10 pp synergy threshold is inherited**, with V9's finding that no threshold qualified to
  replace it — which is not the same as establishing it as optimal. §7.3 is the honest statement
  of that dependence.
* **Clinical toxicity is not one thing.** Marrow suppression, gut toxicity, cardiotoxicity and
  neuropathy differ in reversibility, management and how dose-limiting they are in practice. This
  standard treats "dose-limiting" as binary and records the toxicity term per row without using
  it, so a later stratification by organ system is possible but is not pre-specified here.

Script (to be written with the curation, not before): `scripts/run_breadth_concordance.py`;
outputs `validation/results/breadth_concordance/`. The curated set:
`data/reference/clinical_toxicity_reference.csv`.
