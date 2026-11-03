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
