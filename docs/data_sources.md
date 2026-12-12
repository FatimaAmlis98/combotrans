# Data sources

Status as of 2026-11-03 (development environment). Raw data are never committed.

| Source | Access | Adapter | Status |
|---|---|---|---|
| NCI-ALMANAC (`ComboDrugGrowth_Nov2017.zip`) | automatic, SHA-256 verified | `ingestion/nci_almanac.py` | **Working**: downloaded, imported and used for validation |
| DrugComb | manual import | `ingestion/drugcomb.py` | Site unreachable from environment (connection reset); default mapping unverified |
| DrugCombDB | automatic (http://drugcombdb.denglab.org/download/) | `ingestion/drugcombdb.py` | **Working**: real format verified (cell lines joined from the scored file; Response = % of control); used in V6/V7. The idrblab.cn mirror is unreachable |
| Sanger anchored screens (GDSC combinations portal; breast/colon/pancreas: Jaaks et al., Nature 2022) | automatic (curve-level summaries) | `ingestion/sanger_anchor.py` | **Working** for summary files; used in V5. Well-level data (figshare) and the 2024 pan-cancer screen not imported |
| Sanger anchored screens, per-plate fits (figshare project 117084; original and validation screens) | automatic (figshare, MD5 checked) | `scripts/validate_within_lab.py` | **Used** for V8 (within-laboratory replication). CC BY 4.0 with the provider's research-use terms: internal research and education only; no resale or commercial services. Not redistributed |
| NCI-ALMANAC compound names (`ComboCompoundNames_small.txt`) | automatic | used by V5 | NSC → name map (exact keys only) |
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
