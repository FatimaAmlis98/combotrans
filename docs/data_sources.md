# Data sources

Status as of 2026-11-03 (development environment). Raw data are never committed.

| Source | Access | Adapter | Status |
|---|---|---|---|
| NCI-ALMANAC (`ComboDrugGrowth_Nov2017.zip`) | automatic, SHA-256 verified | `ingestion/nci_almanac.py` | **Working**: downloaded, imported and used for validation |
| DrugComb | manual import | `ingestion/drugcomb.py` | Site unreachable from environment (connection reset); default mapping unverified |
| DrugCombDB | automatic (http://drugcombdb.denglab.org/download/) | `ingestion/drugcombdb.py` | **Working**: real format verified (cell lines joined from the scored file; Response = % of control); used in V6/V7. The idrblab.cn mirror is unreachable |
| Sanger anchored screens (GDSC combinations portal; breast/colon/pancreas: Jaaks et al., Nature 2022) | automatic (curve-level summaries), **content**-SHA-256 verified | `ingestion/sanger_anchor.py` | **Working** for summary files; used in V5. The portal generates the download on request, so it is pinned by content, not bytes (see below). Well-level data (figshare) and the 2024 pan-cancer screen not imported |
| Sanger anchored screens, per-plate fits (figshare project 117084; original and validation screens) | automatic (figshare, MD5 checked) | `scripts/validate_within_lab.py` | **Used** for V8 (within-laboratory replication). CC BY 4.0 with the provider's research-use terms: internal research and education only; no resale or commercial services. Not redistributed |
| NCI-ALMANAC compound names (`ComboCompoundNames_small.txt`) | automatic | used by V5 | NSC → name map (exact keys only) |
| Melanoma screen, Ayuda-Durán et al. (Zenodo 18962045): monotherapy ED values, AUCs, combination wells, cell-line annotation | automatic (Zenodo, SHA-256) | `ingestion/melanoma_screen.py`, `scripts/run_tissue_matching.py` | **Working**: the tissue-matching measurement (`docs/tissue_matching.md`). 23 melanoma + 2 melanocyte lines. ED values are curve extrapolations and MUST be censored to the tested range. Deposit records no licence; not redistributed |
| SynToxProfiler T-PLL example set (`AnnotExample.xlsx`; Ianevski et al., PLoS Comput Biol 2020) | automatic (GitHub raw, SHA-256, commit-pinned) | `ingestion/syntoxprofiler.py`, `scripts/run_syntox_matched.py` | **Working**: the only matched efficacy-and-toxicity dataset here — 20 pairs as full 8 × 8 matrices in T-PLL patient and healthy-donor mononuclear cells, both monotherapy arms present. Response is percent inhibition (0–100), not a fraction. One donor per arm, no replicates. Licence for the data unclear (repository is GPL-3.0 but its README scopes that to code); not redistributed |
| ChEMBL REST | API (cached) | `biology/chembl.py` | Reachable; tested with mocks; live test optional |
| Reactome ContentService | API (cached) | `biology/pathways.py` | Reachable; tested with mocks |
| ClinicalTrials.gov API v2 | API (cached) | `biology/clinical_trials.py` | Reachable; tested with mocks |
| DepMap CRISPRGeneEffect / Model (24Q4 Public registered; any release can be imported) | automatic (figshare, SHA-256) or manual | `biology/depmap.py`, `combotrans biology depmap-import` | **Working** on 24Q4: 41 of the 60 NCI-60 lines have CRISPR data (16 in DepMap without CRISPR, 3 not in DepMap). Release and checksums recorded in `gene_effects_provenance.json` |
| Cellosaurus | API (cached) | `biology/cellosaurus.py` | Resolves cell-line names to RRIDs (exact name/synonym matches only); flags problematic (misidentified/contaminated) lines |
| PubChem | API | (molecular weights) | Reachable; MW must be recorded with source in drugs.csv |
| openFDA drug labels | API (cached) | `pharmacokinetics/label_curation.py` | **Curation aid only**: lists candidate PK values with label provenance for review; never writes PK values |
| DailyMed SPL documents | API (cached) | `pharmacokinetics/label_curation.py` | Fallback when openFDA has no label for a name (e.g. crizotinib); pharmacokinetics section read by its LOINC code (43682-4) |
| Human PK (labels, regulatory reviews, PK papers, NCATS Inxight) | manual curation | `ingestion/pharmacokinetics.py` | 9 drugs from FDA labels, verified 2026-12-12 (`pk_review/VERIFICATION.md`) |

## NCI-ALMANAC
* URL: https://wiki.nci.nih.gov/download/attachments/338237347/ComboDrugGrowth_Nov2017.zip
* SHA-256: `69367a8b654908ebf70a752548c8d240fda2b751336eff0241a5986628696100` (85,966,226 bytes)
* Citation: Holbeck SL et al. *Cancer Res* 2017;77(13):3564–3576. doi:10.1158/0008-5472.CAN-17-0489
* `combotrans datasets download nci_almanac` then
  `combotrans data import --source nci_almanac --file data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv`
  (the full file is 3.7 M rows; use `import_almanac(path, panels=[...])` in Python to subset).

## Sanger breast anchored screen: pinned by content, not by bytes
The GDSC combinations portal serves `breast_anchor_combo.csv.gz` from a generated export, not
from a dated release. Its bytes therefore change between exports of the same data: the gzip
header carries the export time and the data rows come back in a different order. The data
quality audit of 2026-12-23 (`docs/data_audit_2026-12-23.md`, pull request 10) found the registered byte hash
`aee13123…`, recorded with the V5 run of 2026-11-03, no longer matching the served file
(`c74c8c1f…`, portal `Last-Modified` 2026-12-07 11:57 UTC), which made
`combotrans datasets download sanger_anchor_breast` fail its own verification.

No dated copy of the November export exists to compare against (searched 2026-12-24: the
Sanger FTP release tree `pub/project/cancerrxgene/releases/` and the `cancerrxgene` object
store hold only the single-agent GDSC 8.x releases; figshare project 117084 publishes the
per-plate fits, a different and larger table; the portal itself serves no archive). The
registry therefore pins `expected_content_sha256`
`b56169ccb82a9d78e19f7271675e5f6ba259ec98df6cfb9a7602f5e2add51523`: SHA-256 of the header line
followed by the 163,470 data rows in sorted order
(`combotrans.core.provenance.sha256_content_rows`), which is invariant to the compression
wrapper and to row order and changes if any value, column or row changes. The byte digest of
each download is still recorded in the dataset manifest, and V5's result file records both.

**What the November and December exports share.** V5 uses 630 of the 163,470 rows. All 203 of
its pair × cell-line effect values are reproduced by the December export to within
1.8 × 10⁻¹⁵ pp, so every V5 endpoint is unchanged (§2b of `docs/validation.md`). The rows V5
does not use cannot be compared, so this is not a statement that the whole file is unchanged —
the download was 5,334,963 bytes on 2026-11-14 by a third party's record and is 5,321,061 bytes
now.

## Manual import workflow (DrugComb / DrugCombDB / Sanger / any lab file)
1. Download in a browser following the provider's terms; note the release/date.
2. Check the column names; write a mapping YAML if they differ from the defaults.
3. `combotrans data import --source drugcomb --file response.csv [--mapping m.yaml]`.
4. Inspect `data/interim/<dataset_id>/rejected_rows.csv` and the mapping reports.
5. Re-distributed records receive `parent_dataset` so they are not counted as independent.

## PK curation
Start with `combotrans pk label-candidates --drug <generic name>`: it retrieves FDA label
pharmacokinetics sections from openFDA and writes every number-with-unit in sentences that
mention Cmax, AUC, half-life, Tmax or protein binding to
`data/reference/pk_label_candidates/<drug>.csv`, with the full sentence, a dose hint, a
steady-state hint, a flag for values inside parentheses (often CI or range bounds), and the
label's set ID, effective date, manufacturer and DailyMed link. `combotrans pk review-package --drugs A,B,C` goes one step further: it drafts at most one
row per drug × parameter (unflagged candidates only, steady state preferred) in the
`pk_curated.csv` layout, adds PubChem molecular weights, and writes a `REVIEW.md` checklist.
When openFDA has no label for a name, DailyMed structured product labels are used instead.
Candidates from special-population sentences (paediatric, hepatic or renal impairment —
including a population named in the preceding sentence) or non-standard doses ("2 times the
recommended dose") are flagged and never drafted. The drafts carry
`curation_status = draft_unreviewed`; ComboTrans never reads them. Candidates
include
look-alikes (e.g. "steady state within 7 days" read as a half-life), so each must be read in
context before being copied into `pk_curated.csv`.

Add one row per reported value to `data/reference/pk_curated.csv` with the citation,
population, regimen, dose and route. Prefer unbound Cmax or a plasma-protein-binding value
from the same population. Add the molecular weight (with source) to `drugs.csv` if values
are in mass units. Rows without citations are rejected.

## Licensing
Respect each provider's terms; aggregated databases inherit the licences of their source
studies. ComboTrans does not scrape websites and respects API rate limits (≤ 3 req/s/host,
cached responses).


## Non-malignant (normal-cell) combination data — search record (2026-11-09)

Hypothesis H2 needs combination dose matrices measured in non-malignant models. A search for
public sources found none that are accessible from the development environment:

* NCI-ALMANAC, O'Neil et al. (via DrugCombDB), CLOUD and the Sanger anchored/matrix screens
  contain cancer cell lines only.
* A kinase-inhibitor selectivity study used the normal fibroblast line IMR-90 as a
  comparator (arXiv:1307.4802), but no downloadable combination matrix was identified.
* The NCATS Matrix portal (matrix.ncats.nih.gov) refused connections, and the former
  tripod.nih.gov/matrix-client address redirects to the NCATS home page.

Normal-cell data therefore have to come from users' own experiments or from collaborators;
the selectivity module is ready for them (see the data dictionary, `model_type = normal`).

### Re-checked 2026-12-15, and the proxy that replaced it

The search was repeated on 2026-12-15 over DrugComb, SYNERGxDB and the sources above: still no
public dose matrix of a drug pair on a non-malignant model with both monotherapies, so H2 was
not testable on those sources and the gap was recorded as a limitation.

**Qualified 2026-12-22.** The conclusion drawn from that search — *no public dataset tests drug
pairs on healthy cells at scale* — overstated the absence and should read: **no standardised
normal-cell panel exists; one small matched primary-cell dataset does, and it is
haematopoietic.** SynToxProfiler's `AnnotExample.xlsx` (Ianevski *et al.*, *PLoS Comput Biol*
2020;16(2):e1007604, doi:10.1371/journal.pcbi.1007604, PMID 32012154) holds 20 drug pairs as
full 8 × 8 dose matrices on T-PLL patient cells and healthy control cells, with both
monotherapy arms, and was not covered by the sources searched above. It is not yet imported.
See [scientific methodology §2.1](scientific_methodology.md#21-the-selectivity-dimension-which-comparator-and-what-does-not-exist).

As a substitute, **single-drug** potency on non-malignant human cell lines was taken from
ChEMBL (release ChEMBL_37, retrieved 2026-12-15) for the nine curated-PK drugs and committed to
`data/reference/normal_cell_toxicity_proxy.csv` (one row per ChEMBL activity, with activity,
assay and document ids). Query, fixed in validation protocol Addendum G before retrieval:
`standard_type` ∈ {IC50, GI50, CC50}, `standard_units` = nM, `standard_relation` = '=', and
`target_chembl_id` in MRC5, WI-38, IMR-90, HUVEC or HaCaT; HEK293 was excluded as a comparator.
These literature values come from unrelated publications and are **not** matched to the
ALMANAC protocol: they support a labelled proxy (validation §2h) and nothing stronger. Five of
the nine drugs (axitinib, cisplatin, crizotinib, nilotinib, temozolomide) returned no
qualifying value; they are reported as missing, never as non-toxic.

## Melanoma screen (Ayuda-Durán P, Hanes R et al., Commun Med 2026)
* Deposit: https://zenodo.org/records/18962045 (doi:10.5281/zenodo.18962045), published
  2026-03-26, retrieved 2026-12-23.
* Citation: Ayuda-Durán P, Hanes R, Rønneberg L, Alver TN, Øy GF, Hauge S, *et al.*
  *Commun Med* 2026;6(1). doi:10.1038/s43856-026-01583-w (PMID 42062484).
* Four of the sixteen deposit files are registered, each with its own SHA-256:
  `melanoma_ayuda_duran_activity` (Suppl Data 09.zip, ED10/ED50/ED90),
  `melanoma_ayuda_duran_auc` (Suppl Data 11.zip),
  `melanoma_ayuda_duran_combination` (Suppl Data 12.zip, well-level) and
  `melanoma_ayuda_duran_cell_lines` (Suppl Data 01.xlsx). The remaining files are figure
  source data and two large imaging archives (515 MB and 8.8 GB), not used.
* **Licence: none recorded in the deposit's metadata** (checked 2026-12-23). Open access, but
  terms unstated — treat as unknown rather than permissive. Nothing is redistributed here.
* `combotrans datasets download melanoma_ayuda_duran_activity` (and the other three keys),
  then `python scripts/run_tissue_matching.py` — see `docs/tissue_matching.md`.
* Files use `;` as field separator and `,` as decimal separator. The ED values are curve
  extrapolations: `melanoma_screen.censor_to_tested_range` clips them to the concentrations
  actually tested and records the censoring qualifier. Do not use them uncensored.
## SynToxProfiler T-PLL example set (Ianevski A, Timonen S et al., PLoS Comput Biol 2020)
* Source: `AnnotExample.xlsx` in https://github.com/IanevskiAleksandr/SynToxProfiler, commit
  `fdfd83ed912cb33bf76a08ccd725bc8f60b94c70` (2019-07-08), retrieved 2026-12-23. The registry
  pins that commit, so the checksum is stable even if the default branch moves.
* Citation: Ianevski A, Timonen S, Kononov A, Aittokallio T, Giri AK. *PLoS Comput Biol*
  2020;16(2):e1007604. doi:10.1371/journal.pcbi.1007604 (PMID 32012154). Pointed to by
  Prof. Tero Aittokallio (17 December 2026) and Sanna Timonen (21 December 2026), both authors.
* **Licence: unclear for the data.** The repository carries a GPL-3.0 `LICENSE`, but its README
  scopes the grant to code ("Code copyright 2019 SynToxProfiler") and states no terms for the
  example data file (checked 2026-12-23). Treated as unknown rather than permissive; nothing is
  redistributed. Redistribution terms must be confirmed with the authors.
* `combotrans datasets download syntoxprofiler_tpll`, then
  `python scripts/run_syntox_matched.py --annotation <file>` — see
  [SynToxProfiler](syntoxprofiler.md).
* `Response` is **percent inhibition on a 0–100 scale**, verified against the file, the tool's
  own `server.R` and the paper's Methods. The project report and implementation plan record a
  0–1 scale; the adapter refuses a fraction-scaled file rather than rescaling it.
* Assay (CellTiter-Glo) and exposure duration (72 h) are **not in the file**; they are curated
  from the publication and recorded as curated, never filled in silently.
