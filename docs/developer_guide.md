# Developer guide

```bash
pip install -e ".[all]"
pre-commit install
make test        # pytest (unit, integration, scientific_validation, regression)
make lint        # ruff + mypy
make docs        # mkdocs build --strict
```

## Test layout
| Folder | Purpose |
|---|---|
| `tests/unit` | module-level behaviour (units, normalisation, QC, PK, selectivity, reproducibility, evidence, biology with mocked HTTP) |
| `tests/scientific_validation` | analytic reference tests for synergy models; meta-analysis vs statsmodels and coverage simulation |
| `tests/integration` | upload → report, API, CLI, demo scenarios, ALMANAC-format fixture (`realdata` test runs if the real file exists) |
| `tests/regression` | frozen outputs on the deterministic demo dataset |

Live web-service tests are marked `live` and run only with `COMBOTRANS_LIVE_TESTS=1`.

## Rules for contributors
* No scientific calculation in `app/` or `api/` — add it to the engine and test it.
* Never introduce default values for missing evidence (PK, normal-cell data, replication).
* New thresholds go to `configs/*.yaml`; bump `rule_set_version` when evidence rules change.
* Changing a scientific output requires regenerating the regression snapshot
  (`python -m tests.regression.snapshot > tests/regression/expected_demo.json`) in a
  reviewed commit that explains why.
* Synthetic data must be flagged `is_synthetic=True`.

## Type checking
`mypy` runs on `src/combotrans` with Optional-narrowing codes disabled (pandas/numpy
dynamic types); it checks undefined names, attributes, signatures and imports.

## Adding a source adapter
1. Add an entry to `configs/datasets.yaml` (access, URL, licence, publication).
2. Implement `ingestion/<source>.py` returning the canonical schema (reuse
   `harmonization.pipeline.harmonize` with a `ColumnMapping` when possible).
3. Set `parent_dataset` for re-distributed records.
4. Add a fixture in the real file format and an integration test.
