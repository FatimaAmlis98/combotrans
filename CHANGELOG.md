# Changelog

## Unreleased
* **The tissue-matching assumption is removed from the selectivity dimension** (implementation plan Phase B). Dose-limiting toxicities of cancer medicines are frequently in tissues other than the tumour's origin — bone marrow and gut epithelium above all — so a tissue-matched normal model measures the wrong compartment, and the framework no longer treats one as preferable. Four user-facing sites changed: the missing-experiment text (`selectivity/toxicity_evidence.py`) and the `MISSING_NORMAL_CELL` recommendation (`evidence/recommendations.py`) now name a haematopoietic readout (bone-marrow colony-forming units, or primary mononuclear cells) and a gut-epithelial readout instead of a tissue-matched model; the hard-coded limitation string in `selectivity/engine.py` is reversed rather than deleted; and `configs/evidence_rules.yaml` gains `selectivity.permitted_comparator_tissues`. The cancer model's tissue is still recorded in the gap details but no longer chooses the comparator. Basis: Adam Palmer (UNC Chapel Hill), December 2026; Meyer CT *et al.*, *Med* 2026;7(5):101103.
* Comparators are **partitioned, not filtered**: `normal_models_for_pair()` flags each non-malignant model `in_permitted_compartment`, and `assess_selectivity()` scores and reports out-of-compartment comparators as context with an explicit note, while only in-compartment comparators set the status. Where every comparator is out of compartment the status is *insufficient*, never favourable. Partitioning is deliberate — an entirely out-of-list dataset (melanoma lines versus melanocytes) is the contrast case for measuring how much tissue matching changes a selectivity estimate.
* **Rule set stays 1.0.0, with a pending bump recorded.** The comparator restriction can change a classification for data with out-of-compartment comparators, but no committed result under `validation/results/` is affected (selectivity was insufficient across all 836 matrices) and the demo regression snapshot is unchanged, so the bump is deferred to land with the breadth dimension as 2.0.0 (plan §5.2, §7.5). A marker in `configs/evidence_rules.yaml` records this.
* Demo dataset: the synthetic non-malignant comparator is haematopoietic (`DEMO-NORM-HAEM`) rather than tissue-matched mammary. Every measurement value is unchanged; only the cell line's name and tissue differ, and the regression snapshot is untouched.
* Docs: the selectivity dimension's framing limitation moved into `docs/scientific_methodology.md` §2.1, with the four independent expert confirmations behind it. H2 is described as retired and replaced by two successors that must not be conflated. The claim that *no public dataset tests drug pairs on healthy cells at scale* is qualified in `docs/limitations.md` and `docs/data_sources.md` to **no standardised normal-cell panel exists; one small matched primary-cell dataset does, and it is haematopoietic** (SynToxProfiler's `AnnotExample.xlsx`). Dated addenda in `docs/validation_protocol.md` are left as written, being a record of what was pre-specified at the time.
* Corrected the stale `pk_curated` note in `configs/datasets.yaml`, which said ComboTrans ships no real PK values. It ships curated, label-verified PK for nine drugs, verified against DailyMed on 2026-12-12 (audit in `data/reference/pk_review/VERIFICATION.md`). The equally stale H1 row in the methodology hypothesis table is corrected too.
* Citations: noted the published corrections to DrugCombDB (doi:10.1093/nar/gkab836), SynergyFinder (doi:10.1093/bioinformatics/btaa102) and SynergyFinder 2.0 (doi:10.1093/nar/gkac552) beside the papers they correct; gave the DrugComb and SynergyFinder citations full author lists, DOIs and PMIDs. **The Teicher reference is deliberately not added**: at least five Teicher papers share the design described, so the exact reference must come from Palmer's email. The gap is marked in `selectivity/engine.py` and `docs/scientific_methodology.md`.
* H2-proxy widened and re-run (validation protocol Addendum H; `scripts/run_h2_proxy.py --potency interpolated`, `validation/results/h2_proxy_wider/`, docs/validation.md §2j). Only the cancer-side potency definition changed — the first 50 % crossing of the median pooled monotherapy curve instead of a 4PL fit — which lifts coverage from 91 to 448 of 540 drug × cell-line potencies and makes 318 matrices across 6 drug pairs estimable. Primary Spearman ρ between mean Bliss and the narrower proxy window: 0.20, cluster-bootstrap 95 % CI −0.10 to 0.50, i.e. **no association detectable**; secondary 0.08 (−0.18 to 0.44). Under Addendum G's strict fit the same pipeline yields 0 matrices, so computability depends on the definition; 529 of 540 median curves are non-monotone. A scan of nine further non-malignant ChEMBL lines for the five drugs without a proxy value found one censored value (axitinib > 25 µM on NHDF), now in `data/reference/normal_cell_toxicity_proxy_censored.csv` and used nowhere.
* Formal H3 run on DrugCombDB block scores as pre-specified (validation protocol Addendum F; `scripts/run_h3.py`, `validation/results/h3/`, docs/validation.md §2i). 612 ALMANAC + O'Neil units; held-out synergy concordance 4/25 (16 %) ALMANAC → O'Neil and 4/55 (7 %) O'Neil → ALMANAC; across-unit I² 52 %. The replicated-vs-single-unit comparison is not estimable (no unit with ≥ 3 independent sources). Deviation: DrugCombDB's published Bliss is used because the dose-level file was not available.
* H2 reframed as **H2-proxy** and run (validation protocol Addendum G; `scripts/run_h2_proxy.py`, `validation/results/h2_proxy/`, docs/validation.md §2h). H2 itself stays not testable: no public dataset screens drug pairs on healthy cells at scale. The proxy replaces the missing normal-cell *combination* matrix with single-drug potency on five non-malignant human cell lines from ChEMBL (`data/reference/normal_cell_toxicity_proxy.csv`, 44 activities with ids); it measures a monotherapy window only and is labelled a proxy in every output. Pre-specified endpoints not estimable: five of nine drugs have no non-malignant value, 91/540 ALMANAC monotherapy fits were acceptable, and no cell line had both drugs of a pair usable (0 matrices). Reported findings are the coverage gap and, descriptively, bortezomib's proxy window of 0.12–0.35 and vorinostat's of 5.1–8.4.
* H4 run on NCI-ALMANAC as pre-specified (validation protocol Addendum E; `scripts/run_h4.py`, `validation/results/h4/`, docs/validation.md §2g): Kendall τ-b 0.40 (95 % CI 0.15–0.55) between mean Bliss and translational category in 836 matrices with PK; 50/278 top-third matrices demoted, all exposure-driven (45 with axitinib). The pre-specified re-prioritisation rule was not met.
* Fix: `efficacy_dimension` crashed when a synergy metric was available but scored no dose cell (Loewe on some 3×3 ALMANAC grids); now reported as not estimable.
* H1 run on NCI-ALMANAC (`scripts/run_h1.py`, results in `validation/results/h1/`, docs/validation.md §2f): 15/201 matrices with mean Bliss/ZIP > 10 pp and curated Cmax for both drugs have a limiting ratio > 10 (7.5 %, Wilson 95 % CI 4.6–11.9 %); all 15 contain axitinib. Pair level: 5/14; against total Cmax for both drugs 1/201.
* Fix: drugs in processed files are now renamed to registry canonical names when a workspace loads (`workflow.canonicalize_drugs`, pairs re-oriented). NCI-ALMANAC rows keep `NSC<id>` identifiers while PK, targets and molecular weights are keyed by name, so before this no ALMANAC combination could meet its curated PK. `data/reference/drugs.csv` now carries the NSC ids of the nine PK drugs (checked against NCI ComboCompoundNames and PubChem).
* PK review: the 22 draft label rows were checked against DailyMed (`data/reference/pk_review/VERIFICATION.md`, `pk_curated_VERIFIED.csv`). Cisplatin binding (platinum, not parent) and paclitaxel binding (nab-paclitaxel label) rejected; conventional paclitaxel label added; axitinib AUC0–24 excluded; dose, regimen and matrix fields corrected. After curator sign-off (2026-12-12) the 24 accepted rows were copied to `data/reference/pk_curated.csv` and the nine drugs (PubChem CIDs, molecular weights) to `data/reference/drugs.csv`: the first real, cited human PK shipped with ComboTrans.
* Database: Alembic migrations (`combotrans db current|upgrade|history`). Revision 0001 is
  the schema 1.0 baseline; existing databases are stamped and upgraded with their data.
  Revision 0002 (schema 1.1) makes names, labels and free-text columns unbounded `TEXT`:
  PostgreSQL rejected values over the old `VARCHAR` widths (DrugCombDB lists drug names of
  up to 184 characters), which SQLite had silently accepted.
* Database: measurements load in insertion order on every backend (PostgreSQL returned
  them unordered); `is_synthetic`/`is_duplicate` load as booleans on SQLite; timestamps are
  reported in UTC on SQLite as on PostgreSQL.
* PostgreSQL is now tested (CI job with a PostgreSQL 16 service); driver in the optional
  `postgres` extra. `COMBOTRANS_AUTO_MIGRATE=0` leaves schema changes to `combotrans db upgrade`.
* PK label curation: DailyMed fallback; special-population and non-standard-dose flags.
* Validation V8 (pre-specified, Addendum C): within-laboratory replication of the Sanger
  anchored screens (original vs validation screen, 9,154 units): ρ 0.66, κ 0.45, the same as
  replicate plates (κ 0.44) and far above cross-laboratory agreement (V5/V7, κ ≈ 0).
* Validation V9/V10 (pre-specified, Addendum D): the 10 pp synergy threshold is consistent
  with an independent re-screen (91 % of calls keep their direction; no alternative threshold
  met the pre-set rule); averaging two replicate plates improves synergy-call agreement with
  a held-out plate (κ +0.07, 95 % CI 0.06–0.08). Rules unchanged; requiring ≥ 2 replicates
  for "strong" is left to the user.
* DepMap: `combotrans biology depmap-import` (gene effects for the analysed cell lines,
  coverage report, release provenance); DepMap 24Q4 registered with SHA-256. Cell lines are
  matched by Cellosaurus RRID (new `biology/cellosaurus.py`, exact matches only, sublines kept
  apart), which raises NCI-60 coverage from 35 to 41 lines with no mismatches; the adapter no
  longer drops input names that share a key.
* Assessments note when Cellosaurus flags the cell line as problematic (e.g. MDA-MB-435,
  a melanoma M14 derivative).
* Harmonization strips control and zero-width characters from cell-line and drug names (raw
  text kept in `*_original`): NCI-ALMANAC's single `"SF-539\x1a"` row had formed a separate
  one-row cell line.
* `combotrans.reproducibility.agreement`: κ, Wilson, Spearman, replication rate and a cluster
  bootstrap with paired resamples (used by V8–V10).
* Registry: Sanger figshare per-plate files (`sanger_jaaks_original`, `sanger_jaaks_validation`)
  with SHA-256; optional `filename` for downloads whose URL ends in an opaque id.

## 0.1.0 — 2026-11-03 (first release)
* Core models, harmonisation, provenance, manifests, SQLite/PostgreSQL storage.
* QC engine; efficacy engine (4PL, Bliss, HSA, Loewe, ZIP, bootstrap, disagreement).
* PK exposure compatibility; selectivity; reproducibility with DL/HKSJ meta-analysis.
* Biological context clients (ChEMBL, Reactome, ClinicalTrials.gov, DepMap import).
* Evidence integration rules 1.0.0, evidence hierarchy, gap detection, recommendations,
  provenance graph.
* CLI, FastAPI, Streamlit dashboard, PDF/CSV/JSON reports.
* NCI-ALMANAC adapter and pre-specified validation (V1/V2 acceptance met).
* Synthetic six-scenario demonstration dataset.

Known limitations: see docs/limitations.md (no real PK shipped; DrugComb/DrugCombDB
adapters unverified on real downloads; H1–H4 not yet tested on real data).
