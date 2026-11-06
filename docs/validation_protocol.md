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
