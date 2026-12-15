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
* **No public dataset tests drug pairs on healthy cells at scale.** None of ALMANAC, the
  Sanger anchored screens, O'Neil/DrugCombDB, DrugComb or SYNERGxDB contains a dose matrix of
  a drug pair on a non-malignant model with both monotherapies under matched conditions, so
  hypothesis H2 (combination selectivity) cannot be tested on public data at all. What it
  needs is a combination matrix plus both single agents on a normal model, run under the same
  conditions as the cancer screen; collecting that requires a screen nobody has published.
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
