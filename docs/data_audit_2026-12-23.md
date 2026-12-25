# Data quality audit of every dataset ComboTrans depends on

**Date:** 23 December 2026. **Branch:** `new-combotrans`. **Scope:** every entry in
`configs/datasets.yaml`, every reference table under `data/reference/`, and the two data
files that sit in the project's shared folder without being registered at all
(`drugcombs_scored.csv`, `drug_protein_links.rar`).

**Nothing was cleaned, repaired or modified.** No dataset file was written to, and no
committed result under `validation/results/` was changed. This document reports what the
files are, not what they could be made into.

## What was done

Each registered dataset whose host this environment can reach was downloaded fresh from the
`download_url` in the registry, hashed, and read in full. Row and column counts, missingness,
duplicate and conflicting records, value ranges, unit and scale consistency, replicate
structure and identifier agreement across datasets were computed from the files themselves.
Every number below was computed in this audit unless it is explicitly attributed to a
committed result file or document.

**Headline.** Twelve of the thirteen registered datasets that carry a checksum were downloaded
and hashed, and **eleven matched**. The twelfth, the Sanger breast anchored screen, did not: the
portal re-exported it on 7 December 2026 and the registered byte checksum no longer verified
(§2.6). *That one has since been fixed on `new-combotrans` — pinned by content instead of by
bytes, with V5 re-run and reproducing exactly — and §2.6 records the fix and an independent
check of it.*

**Audit limits, stated up front.** Three registered datasets could not be fetched (§6), so for
those the verdict rests on the repository's own records and is marked as such. The response-level
DrugCombDB file (`drugcombs_response.csv`, 6.1 M rows) is not in the project folder and its host
is down, so the DrugCombDB findings below are from the block-level `drugcombs_scored.csv` only.
Nothing here re-validates a *method*; this is an audit of inputs.

---

## 1. Verdicts

| Dataset | Checksum | Verdict |
|---|---|---|
| `nci_almanac` | **matches** | **Usable as is** for Bliss/HSA at tested points. Not usable for Loewe/ZIP: only 1.9 % of blocks have ≥ 4 levels on both drugs. 35 rows carry a clipped `-100` floor (§2.1). |
| `nci_almanac_names` | **matches** | **Usable with a caveat**: 108 rows for 105 NSC ids — three NSCs carry two names each (§5.1). |
| `sanger_jaaks_original` | **matches** | **Usable with a named caveat**: 68.8 % of the reported IC50s lie above the highest concentration tested; 12,052 rows have an impossible doubling time (§2.2). |
| `sanger_jaaks_validation` | **matches** | **Usable with the same caveat** (70.9 % extrapolated). Replication *is* computable here (97.8 % of units have ≥ 2 plates), unlike the original screen (14.6 %). |
| `sanger_anchor_breast` | byte hash did not match; **content hash now matches** | **Usable with named caveats**, since the content pin landed on 24 December and V5 reproduced exactly. The byte checksum this audit found broken is fixed. Remaining caveats: `Library IC50` is unlabelled and not in µM, and every one of 13,794 repeated design cells disagrees (§2.6). |
| `drugcomb` | no checksum registered | **Not usable**: never imported, site unreachable, default mapping unverified. Unchanged from the repository's own record. |
| `drugcombdb` (response level) | **not verifiable here** | **Unverified.** Host unreachable; file absent from the project folder (§6). |
| `drugcombdb` (block level, project folder) | **matches** the hash recorded in `validation/results/drugcombdb_validation.json` | **Usable with named caveats**: 382 sham blocks, 10 blank drug names, scores ranging to ±1.7 million (§3.1). |
| `sanger_pancancer_2024` | no checksum registered | **Not usable**: not imported; manual access only. |
| `melanoma_ayuda_duran_activity` | **matches** | **Usable only censored**, as the registry already says. 10.6 % of ED50s are outside the tested range; ED90 reaches `inf` (§2.3). |
| `melanoma_ayuda_duran_auc` | **matches** | **Usable for ranks only.** 56 % of values exceed 1 and 103 are negative, on an unstated scale (§2.3). |
| `melanoma_ayuda_duran_combination` | **matches** | **Usable with named caveats**: mixed units in one column, 25,372 negative viabilities, a truncated final record (§2.3). |
| `melanoma_ayuda_duran_cell_lines` | **matches** | **Usable with named caveats**: 5 of 25 lines have no Cellosaurus id, 7 of 25 names do not match the data tables, disease labels are split by non-breaking spaces (§2.4). |
| `syntoxprofiler_tpll` | **matches** | **Usable with a serious, previously unrecorded caveat**: the response column is clipped at both ends — 39.7 % of all wells read exactly 0 and every top-dose corner reads exactly 100 (§2.5). |
| `chembl_normal_cell_toxicity_proxy` | n/a (API-derived, committed) | **Not usable for the purpose it is put to.** Four drugs, 44 rows, and within one cell line the values span up to 48,000-fold (§4.2). |
| `depmap_24q4_gene_effect` | **matches** | **Usable as is.** 0.854 % missing cells, plausible range. |
| `depmap_24q4_model` | **matches** | **Usable as is** for identifiers; eight annotation columns are ≥ 99.6 % empty. |
| `pk_curated` | n/a (hand-curated) | **Usable with a named caveat**: 12 of 36 drug × parameter cells are empty, and AUC units are spelled four different ways in four rows (§4.1). |
| `drug_protein_links.rar` (project folder, unregistered) | — | **Not usable as evidence of a drug target.** STITCH v5.0 human links, pre-thresholded at ≥ 150, 34.2 % of rows resting on text mining alone (§3.2). |
| API sources (ChEMBL, Reactome, Cellosaurus, ClinicalTrials.gov, PubChem, openFDA, DailyMed) | n/a | Out of scope: no fixed file to audit. |

---

## 2. Registered file datasets

### 2.1 NCI-ALMANAC (`ComboDrugGrowth_Nov2017.zip`)

**Provenance: verified end to end.** The downloaded ZIP hashes to
`69367a8b…696100`, the value registered in `configs/datasets.yaml`, at 85,966,226 bytes. The
CSV inside hashes to `085747b9…3a8ff1` — byte-for-byte the `input_sha256` recorded in
`validation/results/almanac_validation.json`. The validation results therefore were computed
on exactly this file.

**Counts.** 3,686,475 data rows, 30 columns. Nine panels, 105 distinct NSC identifiers,
2,873,514 combination rows and 812,961 monotherapy rows. `docs/data_sources.md` says "~3.7 M
rows"; correct.

**`VALID` is never anything but `Y`.** All 3,686,475 rows carry `VALID = 'Y'`. The adapter's
rejection path (`rows with VALID != 'Y' are rejected`) therefore never fires on this release,
which agrees with `n_rejected_rows: 0` in the committed validation record. It is dead code on
this file, not a working filter.

**Duplicates and conflicts: none.** `COMBODRUGSEQ` is unique across all 3,686,475 rows. No two
rows share (cell line, NSC1, concentration 1, NSC2, concentration 2, test date, plate, study),
so there are no conflicting repeats of the same designed well.

**A censored value presented as a measurement.** `PERCENTGROWTH` ranges from −100.00 to
275.98. It touches exactly −100 in **35 rows, and those are precisely the 35 rows whose raw
`TESTVALUE` is ≤ 0**. Recomputing NCI's own growth formula on those rows,
`100 × (TESTVALUE − TZVALUE) / TZVALUE`, gives values from −100.33 down to **−120.09**: the
file reports all of them as exactly −100. So −100 is a clip, not an observation. Through the
adapter's `inhibition = 1 − PG/100` those 35 rows enter the pipeline as inhibition = 2.000
exactly. 35 of 3.69 M rows is immaterial to any aggregate, but the value is a bound and
should carry a `>` qualifier, not an `=`.

Raw signals also include one negative luminescence (`TESTVALUE` min −0.046), which is the same
35 rows.

**Values outside the repository's own plausibility window.** `configs/quality_rules.yaml` sets
`response.plausible_min = -0.5`, `plausible_max = 1.5` on inhibition. **117,565 rows (3.19 %)
fall outside it** — 115,138 above 1.5 (net cell kill, `PG < −50`) and 2,427 below −0.5
(growth stimulation, `PG > 150`). A further 249,429 rows (6.77 %) have inhibition > 1. These
are flagged, not removed, by design; the point is the size of the flag, which is not recorded
anywhere in the repository.

**Design: Loewe and ZIP are not supported, for almost everything.** Over all 305,081
orientation-normalised pair × cell-line blocks:

| grid (levels of drug 1 × drug 2) | blocks |
|---|---|
| 3 × 3 | 287,920 |
| 5 × 3 | 11,397 |
| 6 × 6 | 4,305 |
| 4 × 4 | 1,055 |
| 5 × 5 | 288 |
| 4 × 5 / 6 × 4 | 58 / 58 |

Only **5,764 of 305,081 blocks (1.9 %)** reach the four-level minimum
(`quality_rules.dose_matrix.min_concentrations_for_loewe_zip`) on both drugs. The committed
V3 sample of 300 breast blocks found "limited for 298/300, not supported for 2"; the figure
across the whole file is harsher than that sample reads, because 94.4 % of all blocks are
3 × 3. Monotherapy series are deeper: 95.7 % of 6,295 (cell line, drug) monotherapy series
have ≥ 4 levels, median 8.

**Replicate structure: an interval is almost never computable.** Only 4,700 of 305,081 blocks
(1.5 %) were run on more than one test date. 287,161 blocks sit on a single plate. The
repository's rule that within-ALMANAC repeats share one publication and are not independent
units stands; this adds that even *technical* repetition is rare.

**One corrupt identifier, already handled.** The final row of the file (COMBODRUGSEQ 5,732,425)
carries the cell line `SF-539\x1a` — a DOS end-of-file character welded onto the name,
producing a 61st cell-line label. After stripping control characters there are **exactly 60**
distinct labels, as NCI-60 requires. `harmonization/text.py` already strips this and documents
this exact row; no action needed. It is the only non-ASCII value in `CELLNAME`, `PANEL`,
`STUDY` or `PLATE`.

**Inconsistent missing encoding.** Of the 812,961 monotherapy rows, 743,283 carry
`CONCUNIT2 = 'M'` with an empty `CONC2`, while 69,678 leave both empty. The same "no second
drug" state is thus written two ways. Separately, 2,070 *combination* rows have no
`EXPECTEDGROWTH` and no `SCORE`, so NCI's own expectation is absent for them; and
`PERCENTGROWTHNOTZ` is missing for exactly the 208,605 rows from screening centre `1A` — a
missingness that is entirely explained by one laboratory, not scattered.

### 2.2 Sanger anchored screens, per-plate fits (figshare)

**Provenance: verified.** `original_fitted.csv` hashes to `1188968c…ffa278` and
`validation_fitted.csv` to `dcbd4c31…57f2775` — both the registered values, and both identical
to the hashes recorded in `validation/results/within_lab_validation.json`.

`docs/data_sources.md` describes these as "figshare, MD5 checked". They are checked by
**SHA-256**, in both the registry and the committed result. The doc is wrong on the algorithm.

**Counts.** Original 296,707 rows × 46 columns (125 cell lines, 2,025 combinations, 46 anchor
and 65 library drugs, 3,106 plates, three tissues). Validation 23,505 rows × 46 columns
(97 cell lines, 131 combinations, 454 plates).

**Extrapolated potencies presented as measurements — the largest single finding here.**
`LIBRARY_XMID_uM` is a fitted IC50. Compared against the highest concentration actually
placed on a plate for that same library drug:

| | original | validation |
|---|---|---|
| IC50 above the top tested concentration | **204,012 / 296,707 (68.8 %)** | **16,672 / 23,505 (70.9 %)** |
| … above 10 × the top tested concentration | 98,746 | 7,040 |
| … above 1000 × the top tested concentration | 2,248 | 318 |
| highest value in the column | 90,514 µM | **712,374 µM** |

The combination-curve equivalent, `SYNERGY_XMID_uM`, is above the tested range in 68.8 % /
55.7 % of rows. Any analysis that treats these as potencies — including a ΔIC50 — is for the
most part comparing two extrapolations. The repository's own `secondary_delta_ic50`
(Spearman 0.680, in `within_lab_validation.json`) is computed on this column, with no
censoring step of the kind the melanoma adapter applies. **This is the same defect the
melanoma screen was caught on, in a dataset the repository already uses, and it is not
recorded anywhere.**

**Physically impossible derived values.** `DOUBLING_TIME` is ≤ 0 in 12,052 original rows and
631 validation rows, reaching **−14,859 hours**. These are exactly the rows where
`GROWTH_RATE < 0` and `DAY1_NORM_MEAN > 1`, i.e. wells that shrank; the doubling-time formula
returns a negative number rather than "not defined". A further 2,560 rows exceed 1,000 hours.

**Missingness is clean and co-located**: only the four growth columns are ever missing
(6,948 original rows, 331 validation), always together. `ANCHOR_CONC` is missing in 2,880
original rows while `LIBRARY_CONC` never is.

**No duplicates.** No two rows share (plate, combination, both concentrations, cell line) in
either file.

**Replicate structure differs sharply between the two screens.** Plates per
(cell line, combination, anchor concentration): original median 1, **14.6 %** with ≥ 2;
validation median 2, **97.8 %** with ≥ 2. An interval can legitimately be computed in the
validation screen and usually cannot in the original one. The committed within-lab analysis
uses the validation screen for exactly this, which is the right choice.

**A recorded caveat that the data do not support.** `within_lab_validation.json` lists
*"AUC metrics unused: glossary descriptions of EXP/OBS AUC appear swapped"*. Checked against
the data: all three delta columns satisfy `DELTA = EXP − OBS` to floating point
(max |residual| 1.1 × 10⁻¹⁵ original, 1.0 × 10⁻⁷ validation), the same sign convention as
`SYNERGY_DELTA_EMAX`, which the project does use. Whatever the portal glossary says, the file
is internally consistent, and the AUC columns are usable on the data's own convention. The
caveat should be narrowed to the glossary text.

### 2.3 Melanoma screen (Zenodo 18962045), three data files

All four registered files hash to their registered SHA-256.

**`Drug Activity Range.csv` (Suppl Data 09).** 1,525 rows, 25 cell lines, 61 drugs, all µM,
no missing values, no duplicated (cell line, drug) — exactly as the registry states. ED values
are monotonic (no row has ED10 > ED50 or ED50 > ED90). The extrapolation is as extreme as the
registry says and then some:

* ED50 maximum **2.04 × 10⁵⁹ µM**; ED90 contains a literal **`inf`**; `maxED90` is `inf` in 25 rows.
* At the other end, ED10 is **0** in one row and below 10⁻⁹ µM in 49; ED50 goes down to
  7.98 × 10⁻¹⁶ µM. Sub-femtomolar potency is not a measurement either.
* 135 ED50 and 367 ED90 values exceed 100 µM.

Re-deriving the censoring independently against the per-drug tested range from the combination
file: **159 of 1,500 ED50 values (10.60 %) lie outside the tested range** (137 above, 22
below), and 25 rows belong to a drug with no recorded range at all. 184/1525 = **0.120656**,
which reproduces `ed50_censored_fraction` in `melanoma-tissue-matching/tissue_matching.json`
exactly. ED90 is outside the tested range in **36.5 %** of rows and ED10 in 11.5 %, so the
registry's instruction to censor applies with more force to ED90 than to ED50.

**`AUCs.csv` (Suppl Data 11).** 60 drugs × 23 cell lines, no missing cells.
**The registry and `docs/data_sources.md` both state that the melanoma files use `;` as field
separator and `,` as decimal separator. This file does not: it is comma-separated with
quoted comma-decimals.** Parsed as documented it yields a 60 × 0 table — zero columns — which
is how this was found.

Values run from **−2.12 to 3.76**. The registry records "contains negative values" (103 of
1,380). It does not record that **773 of 1,380 (56 %) exceed 1**, so this is not a normalised
AUC on any 0–1 scale, and no unit or scale is stated for it in the deposit or in the
repository. The repository's rank-only treatment is therefore right, and is the only defensible
one.

**Identifier mismatch inside one deposit.** The AUC table omits `MM382` and `MM388` (as the
registry says) and `CHIR-98014`, and it spells one drug **`Sapitinib`** where the ED table
spells it **`Sapatinib`**. The registry describes this as the AUC file omitting "one drug"; in
fact one drug is omitted and a second is renamed, so an exact-key join yields **59** common
drugs, not 60. `run_tissue_matching.py` reports `E4_auc_rank_check.n_drugs = 59`, so the code
is right and the registry note is imprecise.

**`data.csv` (Suppl Data 12).** 1,299,594 rows, 22 cell lines, 30,746 combination IDs, 63 drug
names, 31,638 single-drug wells and 633,978 two-drug well-rows — every one of these matches the
registry note exactly, including the absence of Hermes 3. Three findings:

1. **Two units share one column.** `Unit` takes values `μM` (1,295,660 rows) and `%`
   (3,934 rows). The `%` rows are all DMSO vehicle at 0.2 %. Any code reading
   `Drug Concentration` without filtering on `Unit` treats 0.2 % DMSO as 0.2 µM of a drug
   called "DMSO". `concentration_ranges_tested()` escapes this only because DMSO is not in the
   ED table; it is a live hazard for any future use of the column.
4. **Signals that cannot be what they claim.** 25,372 wells have negative
   `CPS (normalized)` (to −128,740) and therefore negative viability (to −0.080); 167,232
   wells have viability above 1 (to 1.975).
5. **A truncated final record.** The last row (Melmet 1, plate 22, entospletinib 20 µM)
   has `Viability` = 0.78 — two decimal places where every other row has fifteen — and empty
   `Viability (%)`, `Inhibition` and `Inhibition (%)`. It is the only row in the file with any
   missing value. As with ALMANAC, the damage is in the last record of the file.

**One drug cannot be censored at all.** `Sapatinib` appears in the ED table and in no
combination well, so it has no tested range and `censor_to_tested_range` correctly gives it
qualifier `?` and drops it: hence `tissue_matching.json`'s `n_drugs = 60` against
`drugs_in_activity_table = 61`. Consistent.

### 2.4 Melanoma cell-line annotation (Suppl Data 01.xlsx)

25 rows × 24 columns. The registry says it gives "Cellosaurus IDs, disease, site and driver
mutations for the 25 lines". Three qualifications:

* **5 of the 25 lines have no Cellosaurus id at all** (the `CVCL` cell is empty). The column is
  not unique, because of those blanks.
* **7 of 25 cell-line names do not match the names used in the deposit's own data tables**:
  `WM115*`, `WM239A*`, `WM266.4*`, `FEMXV**` (footnote asterisks inside the name),
  `WM1341B` vs `WM1341`, and `Hermes 3C` / `Hermes 4C` vs `Hermes 3` / `Hermes 4`. An exact-key
  join of annotation to data resolves 18 of 25 lines.
* **Disease labels are silently split by non-breaking spaces.** Six of 25 rows end in U+00A0,
  so `Melanoma` and `Melanoma\xa0`, `Amelanotic melanoma` and `Amelanotic melanoma\xa0`, and
  `Cutaneous melanoma` and `Cutaneous melanoma\xa0` are four extra labels for three diseases.
  Grouping by disease gives 8 categories where there are 5. This is the same class of defect as
  ALMANAC's `SF-539\x1a` — which `harmonization/text.py` already strips — but in a column no
  adapter passes through `clean_identifiers`.

**A biological caveat that bears on the whole tissue-matching measurement.** Both comparators
carry `HPV E6/E7: Genetic Integration: Transduction`, and `Age at sampling` for one is `<1M`
(neonatal foreskin). An E6/E7-transduced melanocyte has p53 and Rb function disabled. As a
"matched normal" it is therefore not normal with respect to exactly the pathways several of
the screened drugs act through. `docs/tissue_matching.md` should say so; the registry calls
them "immortalised" without saying how.

### 2.5 SynToxProfiler T-PLL set (`AnnotExample.xlsx`)

Checksum matches. **Every structural claim in the registry is confirmed exactly**: 2,560 rows;
20 pairs over 21 drugs; 1,280 `sample` and 1,280 `control` rows; 8 × 8 per pair per arm;
49 combination + 14 monotherapy + 1 untreated well per pair per arm (1,960 / 560 / 40 in
total); every concentration in nM; **exactly one well per concentration pair per arm**, so no
replicate in the usual sense; no duplicate rows; no missing values.

**The scale claim is confirmed.** `Response` runs 0.0000 to 100.0000, median 2.3155. It is
percent inhibition, not a fraction. The report's correction of §9.1 is right.

**The response column is clipped at both ends, and this is recorded nowhere.**

* **1,017 of 2,560 responses (39.7 %) are exactly 0.0000** — 627 of 1,280 in the patient arm
  (**49.0 %**) and 390 of 1,280 in the healthy arm (30.5 %). Inhibition cannot be negative in
  this file, so every well where the treated signal exceeded the control has been floored.
  Only 1,523 of 2,560 values (59.5 %) are strictly inside (0, 100).
* **20 responses are exactly 100.0000, and all 20 are the top-dose-of-both corner** — exactly
  one per pair per arm, 10 in each arm. That corner is pinned to the ceiling, not measured at it.
  `server.R` caps at 100, which the report already quotes as evidence for the 0–100 scale; the
  same cap is also what produces these values.

This matters because the registry presents this dataset as the first one that "supports Loewe
and ZIP as well as Bliss and HSA". Loewe and ZIP both fit dose-response curves. Fitting a curve
to a patient arm in which half the wells sit on a floor will bias the fit, and the direction of
that bias differs between the two arms because the floored fraction differs (49.0 % vs 30.5 %)
— which is exactly the comparison the dataset is being imported to make. **This belongs in
`docs/syntoxprofiler.md` as a condition on E1–E4, not as a footnote.**

**29 of 42 monotherapy dose-response curves are not monotonic in concentration.** With one well
per point and no replicate, that is expected noise rather than an error, but it quantifies how
much curve-fitting is being asked to do.

**There is more replication here than the registry says, and it is measurable.** The registry
and `ComboTrans_report_2026-12-22.md` §5.9 both state "no replicates, no pairing, one
reproducibility unit". But ten of the 21 drugs appear in more than one pair (clofarabine in 5,
omacetaxine and ibrutinib in 4 each), and each pair carries its own monotherapy arm. So **140 of
294 (drug, concentration, arm) monotherapy cells are measured in more than one pair block**.
48 of those 140 agree to the last digit — the same well reported twice. **92 disagree, by a
median of 2.25 pp and up to 22.15 pp.** That is a genuine, if small, estimate of well-to-well
reproducibility inside this experiment, available for the monotherapy arms. The claim that no
interval whatever can be computed is too strong; the claim that no *donor-to-donor* interval can
be computed stands.

**Vehicle behaviour is sound.** Untreated wells read 0.0 to 6.40 pp inhibition, median 0.196 —
comfortably inside `quality_rules.controls.vehicle_max_abs_mean_inhibition` (0.10 on a 0–1
scale, i.e. 10 pp).

### 2.6 Sanger breast anchored screen, curve-level summaries (`sanger_anchor_breast`)

The GDSC combinations portal was not reachable when the rest of this audit was run; it was
allowed partway through and the file was then fetched. **This is the one registered dataset
whose checksum does not match.**

| | value |
|---|---|
| registered `expected_sha256` | `aee131238bb21f8cac72886fc300d84918cdd0283e6a95b711a58fc3de5ccc2b` |
| hash of the gzip served on 2026-12-23 | `c74c8c1ff28281db6933eca5d55962993cdc8149d86f599cc1d67bbf53675c26` |
| hash of the CSV inside it | `21768877…eba2b7` |

Neither matches. The gzip member's own stored timestamp is **7 December 2026 11:57 UTC**,
i.e. the portal re-exported this file **after** the V5 run of 3 November 2026, whose
`cross_screen_validation.json` records the registered hash under the filename
`breast_anchor_combo.csv.gz`.

> **Resolved after this audit was written (24 December 2026).** `new-combotrans` now pins this
> dataset by *content* rather than by bytes: `expected_content_sha256`
> `b56169cc…d51523`, computed by `core.provenance.sha256_content_rows` over the header plus the
> data rows in sorted order, with `filename` and `version` recorded. V5 was re-run against the
> 7 December export and **reproduced exactly** — 203 units, 35 pairs, 6 cell lines, ρ = 0.21
> (CI 0.08–0.34), 37 % direction agreement, κ = 0.02, 2/82 and 2/3 replication. So the content
> did not change; the portal regenerates the download on request, and the gzip timestamp and the
> row order differ between identical exports.
>
> Checked here against this audit's own copy: the file fetched on **23 December** and the one the
> fix was pinned from on **24 December** have different byte hashes but the **same**
> `expected_content_sha256`, `b56169cc…d51523`, over 163,470 data rows. Two independent downloads
> on different days agree on content, which is the evidence that the content pin is stable and
> the byte pin never could have been. The open question below is therefore answered; the rest of
> this section still describes the file.

**What this does and does not establish.** gzip stores an mtime in its header, so a re-export
of byte-identical content would also change the hash. Without the November copy — which is not
committed, by design — it cannot be told from here whether the *content* changed or only the
wrapper. What is certain is that:

* `combotrans datasets download sanger_anchor_breast` now **fails its own verification**, so
  the dataset is not currently fetchable through the registry.
* **V5 cannot be reproduced from the live source.** The cross-screen reproducibility result
  (ρ = 0.21, κ = 0.02, 2/82 replication) rests on a file the portal no longer serves.
* The registry entry carries no `filename` and no `version` for this dataset, while the
  committed result names `breast_anchor_combo.csv.gz`. There is nothing in the registry to say
  which release the registered hash belongs to.

This needed a decision from a person, which is why it was reported and not acted on. It was
taken the next day, and taken the right way round: re-pinned to the December export *and* V5
re-run against it, rather than the hash quietly swapped. See the note above.

**The file as served today**: 163,470 rows × 20 columns, no missing values, 52 cell lines,
25 anchors, 52 library drugs, 1,275 anchor–library pairs, breast only. 6,870 rows carry
`Synergy? = 1`.

**A unit trap.** `Library IC50` and `Combo IC50` carry no unit in the header and sit beside
`Anchor Conc` and `Maxc`, which are in µM. They are not in µM: they run from **−3.71 to 19.50**,
with **446 negative values**, which no concentration can take. They are the log-scale `XMID`
quantity that the figshare release publishes as *two* columns — `LIBRARY_XMID` (log) and
`LIBRARY_XMID_uM` (µM) — where this release publishes one, unlabelled. Worse, **no value
exceeds 30, the largest `Maxc` in the file**, so a naive reading as µM looks plausible and
produces no out-of-range warning. Any µM comparison or ΔIC50 computed from these columns is
wrong by a change of scale. The extrapolation finding of §2.2 stands on the figshare files,
where the µM column is explicit; it cannot be restated from this file without the portal's
conversion.

**Every repeated design cell disagrees.** 13,794 (cell line, anchor, anchor concentration,
library drug) combinations appear more than once, covering 49,664 rows, and **not one of the
13,794 has two agreeing `Delta Emax` values** — median spread 0.0605, maximum 0.5385. No row is
a duplicate of another in all 20 columns. These are genuine replicate curve fits, so an
interval *is* computable in this screen; it also means any code keying on that 4-tuple picks
one of several conflicting records without being told there were others.

**The vendor's own synergy flag does not agree with ΔEmax in direction.** Rows flagged
`Synergy? = 1` include `Delta Emax` down to **−0.3233**, and unflagged rows reach **+0.4899**.
V5 used ΔEmax, which is the defensible choice, but the two cannot be used interchangeably and
nothing records that.

### 2.7 DepMap 24Q4 Public

Both files hash to their registered SHA-256. `CRISPRGeneEffect.csv` is 1,178 models × 17,916
genes, gene effect from −5.48 to 4.86, **0.854 % of cells missing** (180,307), spread over 973
models and 829 genes. `Model.csv` has 2,105 rows, `ModelID` unique, and **all 1,178 models in
the gene-effect matrix are present in it**. Clean.

Eight `Model.csv` columns are ≥ 99.6 % empty, `TissueOrigin` entirely so (2,105 of 2,105), and
`PatientTumorGrade`, `StagingSystem`, `PlateCoating`, `PatientTreatmentDetails`,
`PatientTreatmentType`, `CulturedResistanceDrug`, `PatientTreatmentResponse` nearly so. Any
code reading them will get nothing; that is the file, not a download error.

---

## 3. The two unregistered files in the project folder

### 3.1 `drugcombs_scored.csv` (32,289,774 bytes)

**Provenance: verified.** SHA-256 `e821d366…0b7302` — the value `docs/validation.md` §2i and
`validation/results/drugcombdb_validation.json` record as "the file used for V6/V7". The copy
in the project folder *is* that file.

498,865 rows × 8 columns. `ID` runs 1…498,865 with **no gaps and no duplicates**. 123 cell-line
labels; 6,224 distinct `Drug1` values against 931 `Drug2` values, which is the shape of an
anchor-plus-library design, not a symmetric matrix.

**The ID-range source assignment in `scripts/run_h3.py` is correct, and verified by content as
well as by count.** Block counts come out at ALMANAC 311,604, O'Neil 92,208, CLOUD 40,160,
other 54,893 — the values in `EXPECTED_BLOCKS` and in `docs/validation.md`. Independently, the
ALMANAC ID range contains **exactly 60 cell-line labels, 58 of which match an NCI-60 label
character for character**, while the CLOUD range contains one label and the "other" range
contains none of the NCI-60 panel. Two separate checks agree.

The 311,604 figure is also, independently, the number of orientation-normalised
pair × cell-line blocks I counted in the raw ALMANAC file itself (§2.1). The two derivations
agree exactly.

**Problems found:**

* **382 blocks pair a drug with itself** (ALMANAC range 117, other 264, CLOUD 1). These are
  sham combinations, not combinations. `run_h3.py` builds its pair key as
  `sorted([drug1, drug2])` with no self-pair exclusion, so each becomes a unit `X | X`. Checked:
  **none of the 382 reaches a cross-source unit**, so the headline replication rates in §2i are
  untouched; they do enter `pooled_replicate_variance`, which feeds the sensitivity analysis.
* **10 blocks have a blank drug name** (two amodiaquine, two clomiphene, six azithromycin,
  all in Huh-7 or Mak). Under `normalize_name` a blank becomes the literal string `"nan"`, so
  three pair keys of the form `drug | nan` are formed and treated as real pairs. None reaches a
  cross-source unit either.
* **Scores run far beyond any physical range**: ZIP −216,627 to **+1,781,337**; Bliss −221,233
  to +1,689,573; Loewe −9,663 to 2,696; HSA −11,718 to 2,169. 546 ZIP, 548 Bliss, 436 Loewe and
  181 HSA values have magnitude above 100 percentage points. One `Loewe` cell is empty.
  These are DrugCombDB's published scores, not ComboTrans', and they are used directly in §2i
  by deliberate deviation (Addendum F) — so the deviation imports these outliers too.
* 420,762 distinct (drug 1, drug 2, cell line) triples for 498,865 rows, up to 14 blocks per
  triple; **169 rows are identical to another row in all seven non-`ID` fields**.

**Independent reproduction:** grouping by normalised pair and cell line gives **612 units
tested by two sources**, exactly the figure in `docs/validation.md` §2i.

**It is not in `configs/datasets.yaml` as a file of its own.** It appears only inside the
`drugcombdb` entry's `manual_instructions` prose, with no `expected_sha256` field, even though
a hash for it is recorded in two other places in the repository. That is the registry gap worth
closing.

### 3.2 `drug_protein_links.rar` (62,383,769 bytes)

SHA-256 `9da09ce1…1345a6`. A single-member RAR5 archive holding
`drug_protein_links.tsv`, 745,016,311 bytes, dated 16 August 2016. Its contents are
**STITCH v5.0 human chemical–protein links, detailed**: 15,473,939 rows,
787,039 chemicals, 19,195 proteins, every protein in taxon 9606, columns
`experimental / prediction / database / textmining / combined_score`.

* No missing values; **no duplicated (chemical, protein) pair**; `combined_score` is never
  below any component.
* **`combined_score` has a minimum of 150**, so the file is already thresholded — it is a
  filtered view of STITCH, not the full association set, and any "number of targets" counted
  from it is a count at that cutoff.
* **34.2 % of rows (5,285,093) rest on text mining alone**, with zero experimental, predicted
  and database evidence. 57.1 % have some experimental score.
* Chemical ids appear under **both** `CIDs` (stereo-specific, 8,037,386 rows) and `CIDm`
  (flat, 7,436,553), so the same compound can occur under two identifiers. Nothing in
  `data/reference/drugs.csv` carries a STITCH id to join on.

**No code in the repository reads this file.** It is named once, in
`docs/validation_protocol.md` line 324, in a list of DrugCombDB auxiliary files that were *not*
used. The verdict is therefore not that it is broken but that it is unregistered, undated in
the registry, and — given the text-mining share and the pre-applied threshold — not fit to be
used as evidence that a drug hits a target without a much higher cutoff and an evidence-channel
filter.

---

## 4. Committed reference tables

### 4.1 `data/reference/pk_curated.csv`

24 rows × 21 columns, 9 drugs, every row carrying a `source_citation` and a DailyMed URL, no
synthetic rows. Verified against the registry's coverage claim: cisplatin, crizotinib and
docetaxel indeed have no Cmax, and paclitaxel no protein-binding point estimate.

**Coverage is thinner than the registry's description.** Across 9 drugs × 4 parameters there
are 24 rows, so **12 of 36 cells are empty**:

| drug | AUC | Cmax | half-life | protein binding |
|---|---|---|---|---|
| axitinib | — | ✓ | **—** | ✓ |
| bortezomib | — | ✓ | **—** | ✓ |
| cisplatin | **—** | — | ✓ | **—** |
| crizotinib | **—** | — | ✓ | ✓ |
| docetaxel | **—** | — | ✓ | ✓ |
| nilotinib | ✓ | ✓ | ✓ | ✓ |
| paclitaxel | ✓ | ✓ | ✓ | — |
| temozolomide | ✓ | ✓ | ✓ | ✓ |
| vorinostat | ✓ | ✓ | ✓ | ✓ |

The registry names four of these gaps. The ones in bold are real and unnamed: axitinib and
bortezomib have no half-life, and five of nine drugs have no AUC. Only four of the nine drugs
have all four parameters.

**Unit strings are not consistent.** The nine distinct `unit` values for 24 rows include
`ng∙h/mL` (U+2219) and `ng.h/mL` as two spellings of the same AUC unit, and `mcg·hr/mL`
alongside `mcg/mL`, plus `µM` and `µM∙h`. Four AUC rows are written in four different unit
strings. Any grouping or conversion keyed on the unit string will treat them as four units.

### 4.2 `data/reference/normal_cell_toxicity_proxy.csv` (the H2 proxy)

44 activity rows, 10 columns, no missing values. The registry's coverage claim is exact: five
of the nine curated-PK drugs (axitinib, cisplatin, crizotinib, nilotinib, temozolomide)
returned nothing.

**But the four drugs that did return something do not support a toxicity comparison.**

| drug | rows |
|---|---|
| paclitaxel | 25 |
| vorinostat | 16 |
| docetaxel | 2 |
| bortezomib | 1 |

Paclitaxel alone is 57 % of the table, and within a single cell line the values span orders of
magnitude:

| drug | cell line | n | min (nM) | max (nM) | fold |
|---|---|---|---|---|---|
| paclitaxel | MRC5 | 7 | 0.52 | 25,000 | **48,077×** |
| paclitaxel | HUVEC | 13 | 1.30 | 9,390 | **7,223×** |
| vorinostat | MRC5 | 4 | 3,650 | 68,700 | 19× |
| vorinostat | HUVEC | 8 | 1,600 | 26,400 | 17× |

Assay types are mixed (20 `A`, 14 `T`, 10 `F`). On top of that there is **pseudo-replication**:
paclitaxel MRC5 carries the identical value 0.52 nM in three rows from three different ChEMBL
documents, and 7.00 nM (HUVEC) and 24.00 nM (HaCaT) each appear twice from two documents — the
same underlying measurement re-curated, counted as separate activities.

A 48,000-fold spread inside one cell line means any summary of this table is a statement about
which publications ChEMBL happens to hold, not about toxicity. The repository already labels it
a proxy and `validation.md` §2h already says it supports "a labelled proxy and nothing
stronger". **This audit's verdict is that it does not support even that**: it should be
reported as evidence that non-malignant potency for these drugs is unknown within four orders
of magnitude, not as a number.

### 4.3 `data/reference/drugs.csv`

9 rows. Every `nsc_id` resolves: all nine NSC numbers are present in ALMANAC, and each maps
through `ComboCompoundNames_small.txt` to a name matching `canonical_name` (Axitinib,
Bortezomib, Cisplatin, Crizotinib, Docetaxel, Nilotinib, Paclitaxel, Temozolomide,
Vorinostat). Molecular weights all carry a PubChem CID and an access date. `chembl_id`,
`synonyms`, `drugbank_id`, `salt_form` and `inchikey`-adjacent provenance columns are empty
for all nine, so no ChEMBL join is possible from this table.

---

## 5. Identifier and unit consistency across datasets

### 5.1 NSC identifiers (ALMANAC)

Every one of the 105 NSC ids in the data appears in `ComboCompoundNames_small.txt`, and vice
versa — a perfect reconciliation. But the name file has **108 rows for 105 ids**: three NSCs
carry two names each.

| NSC | names |
|---|---|
| 752 | Thioguanine / 6-Thioguanine |
| 24559 | Plicamycin / Mithramycin |
| 49842 | Vinblastine sulfate / Vinblastine Sulfate Hydrate |

The adapter is documented as "exact keys only". A dictionary built id → name keeps whichever
row is read last; a dictionary built name → id is fine. `cross_screen_validation.json` records
`ambiguous_name_keys: {}`, which is true in the name → id direction and does not cover this one.
Three of 105 compounds — including plicamycin, which is in ALMANAC — can be looked up under a
name the map does not return.

### 5.2 Cell-line labels: ALMANAC ↔ DepMap

Matching ALMANAC's 60 cleaned labels to `Model.csv` on a punctuation-stripped key:
35 match a model that has CRISPR data, 16 match a model without CRISPR data, and **9 do not
match any DepMap name at all**: `786-0`, `A549/ATCC`, `HL-60(TB)`, `MDA-MB-231/ATCC`,
`MDA-MB-435`, `NCI/ADR-RES`, `OVCAR-3`, `SR`, `U251`.

`docs/data_sources.md` claims 41 with CRISPR, 16 in DepMap without CRISPR and 3 not in DepMap.
The **16 agrees exactly**; the split between the other two differs because the repository
resolves names through Cellosaurus synonyms and this check did not. The repository's figure is
the better one. The finding to carry forward is the size of the exposure: **9 of 60 NCI-60
labels (15 %) cannot be matched without a synonym service**, and the repository's own
documentation says Cellosaurus is used with "exact name/synonym matches only".

### 5.3 Cell-line labels: ALMANAC ↔ DrugCombDB

The ALMANAC-derived blocks inside `drugcombs_scored.csv` carry 60 cell-line labels, of which
58 match an NCI-60 label exactly. The two that do not are **`A549` and `MDA-MB-231`**, where
ALMANAC itself writes `A549/ATCC` and `MDA-MB-231/ATCC`. The same records, re-distributed,
carry different labels. An exact-key join across the two sources silently drops two of the most
heavily used lines in the panel.

### 5.4 Drug names inside the melanoma deposit

`Sapatinib` (ED table) vs `Sapitinib` (AUC table) — §2.3. Seven cell-line names differ between
the annotation file and the data tables — §2.4.

### 5.5 Response scales are on four different conventions

| dataset | response column | scale |
|---|---|---|
| NCI-ALMANAC | `PERCENTGROWTH` | percent **growth**, 0 = dead, 100 = untreated, negative = net kill |
| Sanger anchored fits | `*_EMAX`, `ANCHOR_VIABILITY` | **viability fraction**, 0–1 |
| Melanoma combination | `Viability` / `Viability (%)` | both, in parallel columns |
| SynToxProfiler | `Response` | percent **inhibition**, 0–100 |
| DrugCombDB scored | ZIP/Bliss/Loewe/HSA | percentage points of synergy |

Four of the five are "percent something", and the direction reverses between ALMANAC
(growth) and SynToxProfiler (inhibition). The harmonisation layer handles this; the point is
that no single column name or unit string in any of these files tells a reader which convention
it is on, and the melanoma AUC column (§2.3) has no stated convention at all.

---

## 6. What could not be checked, and why

| Dataset | Why not |
|---|---|
| `sanger_anchor_breast` | Was blocked when the rest of the audit ran; the host was allowed partway through and the file **was** fetched. It does not match its registered checksum — see §2.6, which supersedes this row. |
| `drugcombdb` response level | `drugcombdb.denglab.org` did not resolve or connect. The registered `expected_sha256` `3f67aab5…9bf73` equals the hash recorded in `drugcombdb_validation.json`, so again the two internal records agree; the 6.1 M-row file itself was not seen. |
| `drugcomb` | Manual access; site unreachable since 2026-11-03 per the registry; no checksum registered; never imported. |
| `sanger_pancancer_2024` | Manual access; no `download_url`, no checksum, no `filename`; not imported. |
| API sources | No fixed artefact. `chembl_normal_cell_toxicity_proxy` was audited through its committed CSV instead (§4.2). |

One of these remains genuinely unverifiable from here: the DrugCombDB response-level file,
whose host is down. It is load-bearing — V6 and V7 rest on it — and its registered
`expected_sha256` agrees with the hash in `drugcombdb_validation.json`, so the repository's two
internal records are consistent with each other; the file itself was not seen.

The Sanger breast screen started in this table and did not stay there: once the host was
allowed, the file was fetched and **its checksum does not match the registry** (§2.6). That is
the single most consequential finding of this audit, because V5 rests on a file the portal no
longer serves.

---

## 7. Where this audit contradicts or qualifies the repository's own record

Twelve items, heaviest first.

1. **`configs/datasets.yaml`: `sanger_anchor_breast`'s `expected_sha256`.** The portal served a
   different file as of 7 December 2026 and the registered download no longer verified.
   **Fixed on `new-combotrans` on 24 December**, by a content hash rather than a byte hash, with
   V5 re-run and reproducing exactly. Listed here because it was the heaviest finding and
   because §2.6 records an independent check of the fix. (§2.6)
2. **The Sanger breast file's `Library IC50` / `Combo IC50` columns are not in µM** and carry no
   unit, while `Maxc` and `Anchor Conc` beside them are. 446 values are negative. No value
   exceeds the largest `Maxc`, so a wrong reading raises no warning. (§2.6)
3. **`docs/data_sources.md`: the figshare Sanger files are "MD5 checked".** They are SHA-256
   checked, in both the registry and the committed result. (§2.2)
4. **`docs/data_sources.md` and `configs/datasets.yaml`: the melanoma files "use `;` as field
   separator and `,` as decimal separator".** `AUCs.csv` is comma-separated. Parsed as
   documented it yields zero columns. (§2.3)
5. **`configs/datasets.yaml`: the melanoma AUC file "omits MM382, MM388 and one drug relative
   to the ED table".** It omits two cell lines and one drug *and renames a second*
   (`Sapatinib` → `Sapitinib`), leaving 59 joinable drugs. The code already uses 59. (§2.3)
6. **`configs/datasets.yaml`: the melanoma annotation gives "Cellosaurus IDs … for the 25
   lines".** Five of 25 have no Cellosaurus id, and seven of 25 names do not match the data
   tables. (§2.4)
7. **`configs/datasets.yaml` and the live report §5.9: SynToxProfiler has "no replicates …
   one reproducibility unit".** Shared monotherapy arms give 140 repeated (drug, concentration,
   arm) cells, 92 of which disagree, median 2.25 pp, max 22.15 pp. A well-to-well interval
   *is* computable for the monotherapy arms. (§2.5)
8. **Nothing in the repository records that SynToxProfiler's `Response` is clipped.** 39.7 % of
   all wells read exactly 0 and every top-dose corner reads exactly 100. This qualifies the
   registry's claim that the dataset supports Loewe and ZIP. (§2.5)
9. **`within_lab_validation.json` caveat: "glossary descriptions of EXP/OBS AUC appear
   swapped".** The data are internally consistent as `DELTA = EXP − OBS`, the same convention as
   the ΔEmax the project uses. The caveat applies to the glossary, not the file. (§2.2)
10. **Nothing records that 68.8 % of the Sanger `LIBRARY_XMID_uM` values are extrapolated beyond
   the tested range**, while the melanoma ED values are censored for exactly this reason. The
   repository's `secondary_delta_ic50` endpoint is computed on the uncensored column. (§2.2)
11. **`configs/datasets.yaml`: curated PK "coverage is incomplete even for these nine:
   cisplatin, crizotinib and docetaxel have no Cmax, and paclitaxel no protein-binding point
   estimate".** True but partial: 12 of 36 cells are empty, and only four of nine drugs have
   all four parameters. (§4.1)
12. **`validation.md` §2h: the ChEMBL proxy supports "a labelled proxy and nothing stronger".**
    On the numbers it supports less than that; a 48,000-fold within-cell-line spread over four
    drugs is an absence of knowledge, not a weak measurement. (§4.2)

**Checked and found correct** (worth recording, because previous threads found contradictions
here): the ALMANAC provenance chain, `n_rejected_rows: 0`, the `SF-539\x1a` handling, the
melanoma censoring fraction of 0.120656, every structural count in the SynToxProfiler registry
note, every structural count in the melanoma combination registry note, the 0–100 response
scale, the DrugCombDB ID-range source assignment and all four of its block counts, the 612
cross-source units, and the hash of the project folder's `drugcombs_scored.csv` against the
file V6/V7 used.

---

## 8. What this audit did not do

* It did not re-validate any synergy method, null model or statistical procedure. Inputs only.
* It did not fetch the four datasets in §6, so their quality is asserted from the repository's
  records, not observed.
* It read the block-level DrugCombDB file only. Statements about DrugCombDB's dose-level
  behaviour (vehicle rule, 3 × 3 grids, viability conversion) come from
  `docs/validation.md` §2c and were not re-derived.
* Identifier matching across datasets used a punctuation-stripped exact key, with no synonym
  service. Where the repository uses Cellosaurus, its figures are better than this audit's
  (§5.2); the counts here measure exposure to the name problem, not the repository's residual
  error.
* It did not check whether the published papers' reported row counts match these files, except
  where the registry already records a count; several of these deposits state counts only in
  supplementary legends that were not retrieved.
