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
  *insufficient* — this reflects the evidence base, not a software default. A search for
  public normal-cell combination matrices found none accessible (see data sources).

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
