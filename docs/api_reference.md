# API reference

Start: `uvicorn combotrans.api.main:app --port 8000`. Interactive OpenAPI docs: `/docs`.
All analysis requests accept `source` = `processed` (imported data, default) or `demo`.

| Method | Path | Body / params | Returns |
|---|---|---|---|
| GET | `/api/v1/health` | — | status, version, disclaimer |
| GET | `/api/v1/datasets` | — | registered sources and imported manifests |
| POST | `/api/v1/datasets/upload` | multipart: `file`, `dataset_id`, `response_type?`, `is_synthetic?` | import counts, rejection reasons, manifest |
| GET | `/api/v1/drugs/search` | `q`, `source` | matching drugs (+ registry details) |
| GET | `/api/v1/combinations/search` | `drug`, `cell_line`, `source` | combination blocks with ids |
| POST | `/api/v1/analysis/quality` | `{dataset_id?, source}` | QualityReport |
| POST | `/api/v1/analysis/efficacy` | CombinationRequest | fits, synergy matrices and summaries, efficacy status |
| POST | `/api/v1/analysis/exposure` | CombinationRequest | ExposureAssessment |
| POST | `/api/v1/analysis/selectivity` | CombinationRequest | SelectivityAssessment |
| POST | `/api/v1/analysis/reproducibility` | CombinationRequest | ReproducibilityAssessment |
| POST | `/api/v1/analysis/translational` | CombinationRequest | TranslationalAssessment (stored) |
| POST | `/api/v1/reports` | `{combination, cell_line?, source, n_resamples}` | report id, formats |
| GET | `/api/v1/reports/{report_id}` | — | report metadata |
| GET | `/api/v1/reports/{report_id}/download` | `format=pdf\|json\|csv` | file |
| GET | `/api/v1/provenance/{combination_id}` | `source`, `cell_line?` | evidence graph (node-link JSON) |

`CombinationRequest`: `combination` (`COMB-…` or `A+B`), `cell_line?`, `schedule?`,
`source`, `n_resamples` (0–2000; 0 disables bootstrap).

Errors: 404 not found, 413 upload too large, 415 unsupported type, 409 raw-file conflict,
422 validation / insufficient data, 400 other ComboTrans errors — each with
`{"error", "detail"}`.

Security: uploads are size-limited (`COMBOTRANS_MAX_UPLOAD_MB`), extension-checked, file
names sanitised, dataset ids restricted to `[A-Za-z0-9_-]`; downloads are restricted to the
data directory; CORS origins come from `configs/app.yaml`; no environment values are
returned.

Example:

```bash
curl -X POST localhost:8000/api/v1/analysis/translational \
  -H 'content-type: application/json' \
  -d '{"combination": "DEMO-05+DEMO-06", "source": "demo", "n_resamples": 100}'
```
