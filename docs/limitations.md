# Limitations

## Data
* **Curated human PK covers nine drugs only** (axitinib, bortezomib, cisplatin, crizotinib,
  docetaxel, nilotinib, paclitaxel, temozolomide, vorinostat; FDA labels verified against
  DailyMed). Cisplatin, crizotinib and docetaxel have no Cmax, and paclitaxel no protein
  binding point estimate. Other drugs return *insufficient PK evidence* until curated in
  `data/reference/pk_curated.csv` with citations. Label values are typical-patient means;
  between-patient variability is recorded, not propagated.
* DrugComb, DrugCombDB and the Sanger 2024 screen were not reachable from the development
  environment; their adapters use documented default column mappings that must be checked
  against the actual download.
* NCI-ALMANAC exposure duration is not stored per row; it is left missing unless supplied.
* Public combination screens rarely include non-malignant models, so selectivity is often
  *insufficient* — this reflects the evidence base, not a software default. A search of the
  major combination repositories found no normal-cell combination matrix in them (see data
  sources); one dataset outside them does exist, qualified in the bullet below.
* **A tissue-matched normal comparator is not a solution to that gap.** Measured on the one
  public screen that provides one (melanoma lines versus melanocytes, Ayuda-Durán *et al.*
  2026; `docs/tissue_matching.md`): median selectivity index 1.13, 42 of 60 drugs
  non-selective by this repository's own threshold, and the verdict flips between the two
  matched comparator lines for 5 of 60 drugs — including all 3 of the drugs called selective
  on uncensored numbers. Whether a haematopoietic or gut-epithelial comparator does better is
  **untested**: no public dataset runs one through the same assay as a tumour *panel*. The one
  matched haematopoietic dataset that does exist — SynToxProfiler, the bullet below — is a
  single patient against a single healthy donor, not a panel, so it qualifies this gap rather
  than closing it.
* **No standardised normal-cell panel exists; one small matched primary-cell dataset does, and
  it is haematopoietic.** None of ALMANAC, the Sanger anchored screens, O'Neil/DrugCombDB,
  DrugComb or SYNERGxDB contains a dose matrix of a drug pair on a non-malignant model with
  both monotherapies under matched conditions. One dataset outside those sources does:
  SynToxProfiler's `AnnotExample.xlsx` (Ianevski *et al.*, *PLoS Comput Biol* 2020;16(2):e1007604,
  doi:10.1371/journal.pcbi.1007604), 20 drug pairs as full 8 × 8 matrices on T-PLL patient
  cells and healthy control cells, with both monotherapy arms — 20 pairs from one study on
  primary cells, so not a panel and one reproducibility unit, but in the right compartment and
  downloadable. **It is now imported** (`syntoxprofiler_tpll`,
  [SynToxProfiler](syntoxprofiler.md)), and three things about it qualify any use: the arms are
  **one T-PLL patient and one healthy volunteer, different individuals**, so the comparison is
  unpaired and confounds disease state with donor; there is **one well per concentration point
  and no replicate of any kind**, so no pair carries an interval; and across the 20 pairs
  **efficacy and toxicity rise together** (Spearman ρ = 0.81, 95 % CI 0.50 to 0.95), so what the
  data support is a margin, not independence. The earlier wording of this bullet — *no public dataset
  tests drug pairs on healthy cells at scale* — overstated the absence; the accurate claim is
  that no **standardised** panel exists. Four independent groups confirmed that in December
  2026, and two of them observed that building one would need industrial-scale effort. See
  [scientific methodology §2.1](scientific_methodology.md#21-the-selectivity-dimension-which-comparator-and-what-does-not-exist).
* **A tissue-matched normal model is not the right comparator.** Dose-limiting toxicities of
  cancer medicines are frequently in tissues other than the tumour's origin, so selectivity is
  assessed against haematopoietic and gut-epithelial comparators; out-of-compartment
  comparators are reported as context and cannot set the status. Earlier versions of
  `selectivity/engine.py` and `evidence/recommendations.py` stated the opposite.
* **The H2 substitute is a proxy, and a thin one.** H2-proxy (validation protocol Addendum G,
  validation §2h) replaces the missing normal-cell *combination* matrix with *single-drug*
  potency on five non-malignant human cell lines taken from ChEMBL. It measures a monotherapy
  window, not combination selectivity, and cannot support any statement about clinical safety.
  Its inputs come from unrelated publications with different readouts, exposure durations,
  passages and laboratories, are not matched to the ALMANAC protocol, and are subject to
  publication bias toward compounds reported as selective; one "non-malignant" line (HaCaT) is
  immortalised. Coverage is sparse: five of the nine curated-PK drugs have no qualifying value
  (recorded as missing, never as non-toxic), and the pre-specified endpoints were not
  estimable because no cell line had acceptable ALMANAC monotherapy fits for both drugs of a
  pair. Clinical toxicity as a second proxy (label-derived dose-limiting toxicities) has not
  been curated.
* **The widened proxy run buys coverage with precision.** Addendum H re-ran H2-proxy with a
  model-free cancer potency (first 50 % crossing of the median monotherapy curve) instead of a
  4PL fit. That made 318 matrices across six drug pairs estimable and found no detectable
  association (ρ = 0.20, CI −0.10 to 0.50), but the crossing ignores curve shape, 529 of 540
  median curves are non-monotone because wells are pooled across plates and partner drugs, the
  bootstrap has only six clusters, and the strict 4PL definition yields no matrices at all —
  so the computability of this result, not just its value, depends on the potency definition.
  Only four drugs (bortezomib, docetaxel, paclitaxel, vorinostat) ever enter it.

* The Sanger breast file is served from a generated portal export, not a dated release, so
  its bytes change between identical exports and only its *content* can be pinned
  (`expected_content_sha256`). The export V5 was first run on (2026-11-03) is not recoverable;
  V5 reproduced exactly on the 2026-12-07 export, but only the 630 rows V5 uses could be
  compared, and a future re-export that changes a value will be caught at download, not
  reconciled with the earlier one.
* The cross-screen comparison (V5) relies on curve-level Sanger summaries. The Sanger
  per-plate fits (figshare) are used for the within-laboratory baseline (V8) but not yet
  re-analysed with ComboTrans' own curve fitting, and raw well intensities are not imported.
* Synergy calls from a single plate are only moderately reliable even within one laboratory
  (V8: about half recur on a replicate plate); conclusions from one replicate should be
  treated as provisional.

* DrugCombDB `Response` is treated as percent of control after a per-source vehicle check;
  sources processed differently by DrugCombDB could still differ in normalisation.

* Cell-line identity: DepMap matching uses Cellosaurus RRIDs when a name resolves to exactly
  one human entry, otherwise the name. Names Cellosaurus finds ambiguous (NCI-60 M14, PC-3,
  TK-10) fall back to name matching. Five NCI-60 lines are flagged problematic by Cellosaurus
  (MDA-MB-435, NCI/ADR-RES, OVCAR-5, SF-268, SNB-19); assessments note this, but
  ComboTrans does not merge or exclude them.

## Methods
* The 4PL model assumes monotone sigmoidal responses.
* Loewe is undefined above the lower monotherapy Emax; such cells are reported, not imputed.
* ZIP depends on directional curve fits: on irregular surfaces two implementations can reach
  different fits in high-dose cells (observed differences up to 15 pp in individual cells
  versus the `synergy` package); summary means are more robust than single cells.
* Bootstrap intervals with 2–4 biological replicates are coarse.
* Random-effects estimates with k = 2–3 units are imprecise; HKSJ intervals are wide by design.
* Exposure: plasma ≠ tumour exposure; in-vitro media protein binding is not corrected;
  active metabolites are listed, not modelled; one-compartment duration estimates ignore
  absorption and distribution phases; inter-individual variability is reported, not
  propagated.
* Selectivity in 2D normal-cell cultures does not capture organ, immune or cumulative
  toxicity.
* Thresholds (activity 0.5, synergy 10 pp, exposure ratios 1/10, Δ 0.10/0.20, I² 0.75) are
  documented heuristics; they are configurable and versioned. Only the synergy threshold has
  been checked against data (V9: consistent with an independent re-screen); the others are
  not calibrated.
* Independence detection relies on metadata (study, publication, parent dataset,
  measurement fingerprints); unrecorded re-use of data cannot be detected.

## Scope
* Evaluates preclinical evidence only; no clinical recommendations or dosing.
* Translational categories have not been validated against clinical outcomes.
* Comparison with SIR and Combocat (named in the brief) has not been documented.
