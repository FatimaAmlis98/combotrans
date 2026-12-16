# ComboTrans

https://combotrans-m9wsv2u2pjhlz378zhccui.streamlit.app/

[![CI](https://github.com/FatimaAmlis98/combotrans/actions/workflows/ci.yml/badge.svg)](https://github.com/FatimaAmlis98/combotrans/actions/workflows/ci.yml)
[![Docs](https://github.com/FatimaAmlis98/combotrans/actions/workflows/docs.yml/badge.svg)](https://github.com/FatimaAmlis98/combotrans/actions/workflows/docs.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](.python-version)

**An evidence-based bioinformatics framework for assessing the translational potential of
preclinical cancer drug combinations through efficacy, pharmacokinetic exposure
compatibility, cancer selectivity, reproducibility, and uncertainty-aware evidence
integration.**

> ComboTrans assesses *preclinical* evidence only. It does not recommend treatment,
> predict individual patient outcomes, calculate clinical doses, establish clinical
> efficacy, or replace medical or regulatory evaluation.

## The dashboard

| Overview | Per-combination assessment |
|---|---|
| ![ComboTrans dashboard home](docs/img/dashboard_home.png) | ![Translational assessment page](docs/img/dashboard_assessment.png) |

Ten Streamlit pages over the same analysis engine as the CLI and API. Every verdict carries
the rule that produced it, the evidence behind it and what is missing — shown here on the
synthetic demonstration dataset.

## Why

A synergistic dose matrix is not evidence that a combination is worth translating. Activity
may need concentrations patients never reach, may hit normal cells as hard as cancer cells,
or may not reproduce. ComboTrans evaluates each combination on **four separate evidence
dimensions** — efficacy, exposure compatibility, selectivity and reproducibility — with
explicit, versioned rules, and explains what evidence is missing and which experiment would
resolve it. There is no universal score; missing evidence is never treated as favourable.

## What is implemented

| Area | Capability |
|---|---|
| Data | Generic CSV/TSV/XLSX import, NCI-ALMANAC adapter (checksum-verified download), DrugComb/DrugCombDB manual-import adapters, manifests with SHA-256 and processing history, immutable raw layer |
| Harmonisation | Exact, ambiguity-aware drug and cell-line mapping; µM unit system (mass→molar only with verified MW); schedules; pair orientation; duplicate flags |
| QC | Missingness, duplicates, implausible values, replicate CV/correlation, outliers, controls/Z′, batch diagnostics, dose-matrix design and per-analysis suitability |
| Efficacy | 4PL fits with censored IC50; Bliss, HSA, Loewe, ZIP; replicate bootstrap; metric disagreement; efficacy vs synergy |
| Exposure | Cited PK ingestion, unbound derivation, per-cell exposure ratios, one-compartment duration context, explicit compatibility rules |
| Selectivity | Normal-model comparisons on shared grids, SI with censoring bounds, comparability checks |
| Reproducibility | Study matching, independence graph (derived datasets, shared publications, copies), DL/HKSJ random effects, schedule stratification, sensitivity |
| Biology | ChEMBL, Reactome, ClinicalTrials.gov (cached, rate-limited, provenance), DepMap import; direct vs inferred statements |
| Evidence | Ordered decision rules, evidence hierarchy, provenance graph, counterfactual gap ranking, specific recommendations |
| Interfaces | CLI, FastAPI (`/api/v1`), Streamlit dashboard (10 pages), PDF/CSV/JSON reports, SQLite/PostgreSQL |

## Quick start

```bash
git clone https://github.com/FatimaAmlis98/combotrans.git
cd combotrans
uv sync --extra api --extra dashboard --extra dev  # pinned environment from uv.lock (Python 3.12)
uv run combotrans init
uv run combotrans translational assess --all --demo --n-resamples 50
uv run streamlit run app/Home.py                   # dashboard
uv run uvicorn combotrans.api.main:app --port 8000 # API, docs at /docs
uv run pytest -q                                   # test suite
```

Without [uv](https://docs.astral.sh/uv/): `python3.12 -m venv .venv && source .venv/bin/activate && pip install -e ".[api,dashboard,dev]"`
(unpinned versions).

Docker: `docker compose up --build` (API :8000, dashboard :8501).

The dashboard also deploys to Streamlit Community Cloud as-is: point it at `app/Home.py`,
which installs `app/requirements.txt` and starts on the committed demo dataset with no
setup step.

The demo dataset (`data/demo`) is **SYNTHETIC DEMONSTRATION DATA — NOT EXPERIMENTAL
EVIDENCE**: six scenarios (strong; synergy only above human exposure; missing normal-cell
data; contradictory studies; insufficient dose coverage; missing PK).

## Real data and validation

The NCI-ALMANAC screen is downloaded and verified by checksum
(`combotrans datasets download nci_almanac`). In a validation protocol committed before
execution, ComboTrans' harmonisation and Bliss expectation reproduced NCI's published
expected growth for **143,768** breast-panel wells (max abs. difference 0.0014 growth
units; r > 0.99999). The same analysis showed that ALMANAC alone cannot test the
translational hypotheses (3-dose grids, no normal models, no curated PK, no independent
second study). See [docs/validation.md](docs/validation.md).

**Curated human PK ships for nine drugs only** (FDA labels, verified against DailyMed;
see `data/reference/pk_review/VERIFICATION.md`). Add others with citations in
`data/reference/pk_curated.csv`.

## Documentation

[Methodology](docs/scientific_methodology.md) ·
[Statistical methods](docs/statistical_methods.md) · [Validation](docs/validation.md) ·
[Limitations](docs/limitations.md) · [Data sources](docs/data_sources.md) ·
[Data dictionary](docs/data_dictionary.md) · [Architecture](docs/architecture.md) ·
[User guide](docs/user_guide.md) · [API](docs/api_reference.md) ·
[Developer guide](docs/developer_guide.md) ·
[Implementation walkthrough](docs/IMPLEMENTATION_WALKTHROUGH.md) ·
[Progress](docs/DEVELOPMENT_PROGRESS.md)

## Licence and citation

MIT licence (see `LICENSE`). Data sources keep their own terms. Citation metadata:
`CITATION.cff` (GitHub shows a "Cite this repository" button); tagged releases are archived
on Zenodo with a DOI.

ComboTrans was first developed in the `combo-trans/` folder of a multi-project repository
(DrugResponse-Omics-bioinformatics-pipeline) and moved to its own repository on 2026-11-15
with its full commit history.
