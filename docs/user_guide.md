# User guide

## Installation

```bash
git clone https://github.com/FatimaAmlis98/combotrans.git
cd combotrans
uv sync --extra api --extra dashboard     # add "--extra dev" for tests
uv run combotrans init
```

Without uv: `python3.12 -m venv .venv && source .venv/bin/activate && pip install -e ".[api,dashboard]"`.

Docker:

```bash
docker compose up --build    # API on :8000, dashboard on :8501
```

## Quick demo (synthetic data)

```bash
combotrans combinations --demo
combotrans translational assess --all --demo --n-resamples 50
combotrans report generate -c DEMO-01+DEMO-02 --demo
streamlit run app/Home.py
```

Every output on demo data is labelled *SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL
EVIDENCE*.

## Importing your data

```bash
combotrans data import --file experiment.csv --dataset-id lab2026 --response-type viability_percent
combotrans quality run --dataset lab2026
```

See [data dictionary](data_dictionary.md) for the template. For other layouts provide a
mapping YAML (`--mapping`). Rejected rows and reasons are written to
`data/interim/<dataset_id>/rejected_rows.csv`.

Add reference information in `data/reference/`: `drugs.csv` (identifiers, MW),
`cell_lines.csv` (model type normal/cancer), `pk_curated.csv` (cited PK), `drug_targets.csv`.

## CLI reference

| Command | Purpose |
|---|---|
| `combotrans init` | create data folders and database |
| `combotrans datasets list` / `download <id>` / `validate` | registered sources, verified downloads, checksum re-check |
| `combotrans data import --file F [--source drugcomb\|drugcombdb\|nci_almanac] [--mapping m.yaml]` | import and harmonise |
| `combotrans combinations [--demo]` | list analysable blocks with combination ids |
| `combotrans quality run [--dataset D] [--output qc.json]` | QC report |
| `combotrans efficacy run -c ID` | fits, Bliss/HSA/Loewe/ZIP, uncertainty, disagreement |
| `combotrans exposure assess -c ID` | PK compatibility |
| `combotrans selectivity assess -c ID` | cancer vs normal |
| `combotrans reproducibility assess -c ID` | independence, meta-analysis |
| `combotrans translational assess -c ID \| --all` | full assessment with gaps |
| `combotrans report generate -c ID [--formats pdf,csv,json]` | reports |
| `combotrans demo generate` | regenerate synthetic dataset |
| `combotrans biology depmap-import --gene-effect F --model F --release R [--genes] [--cell-lines]` | DepMap gene effects for the analysed cell lines (matched by Cellosaurus RRID), coverage report, release provenance |
| `combotrans db current` / `upgrade` / `history` | database schema revision, migration (SQLite or PostgreSQL), revision list |
| `combotrans pk review-package --drugs A,B,C` | draft PK rows (FDA labels) and PubChem molecular weights in `data/reference/pk_review/` for curator review; never read by analyses |
| `combotrans pk label-candidates --drug NAME` | candidate PK values from FDA labels for curator review (never written to pk_curated.csv) |

`-c` accepts a combination id (`COMB-xxxxxxxx`) or `DRUG_A+DRUG_B`; `--cell-line` selects
the cancer model.

## Dashboard
`streamlit run app/Home.py`. Choose the data source in the sidebar. Pages: Data Explorer
(search, filters, upload, provenance), Data Quality, Combination Efficacy, Exposure
Compatibility, Therapeutic Selectivity, Reproducibility, Biological Context, Translational
Assessment (main result with reasons and gaps), Research Reports (downloads).

## Reading an assessment
1. Read the category *and* the rule that assigned it.
2. Inspect each dimension: status, rationale, uncertainty, conflicts, limitations.
3. Use the ranked gaps: the first gaps are those whose resolution could change the category.
4. Completeness ≠ quality; a combination can be complete and still unfavourable.

## Troubleshooting
| Symptom | Cause / fix |
|---|---|
| `response_type is required` | state what the response means (`--response-type` or a column) |
| `Cannot convert mass concentration … without a verified molecular weight` | add `molecular_weight` (+ source) to `drugs.csv` |
| Exposure always *insufficient* | no cited PK records for one drug — curate `pk_curated.csv` |
| Loewe/ZIP "not available" | fewer than 4 doses, anchored/sparse design, or poor monotherapy fit (see QC) |
| No bootstrap CI | fewer than 2 biological replicates, or resamples set to 0 |
| `Raw file … already exists with different content` | raw files are immutable: use a new dataset id or file name |
| DrugComb download fails | use the manual import workflow (see data sources) |

## Non-editable installs
Configuration YAML files live in `configs/`. With a non-editable install, set
`COMBOTRANS_HOME` to the project directory (the Docker image sets `COMBOTRANS_HOME=/app`)
and optionally `COMBOTRANS_DATA_DIR` for data.
