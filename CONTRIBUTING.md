# Contributing to ComboTrans

1. Open an issue describing the scientific or technical change.
2. Work on a branch; run `make lint test` before pushing.
3. Scientific changes must include tests against an analytic or external reference and an
   update to `docs/statistical_methods.md`.
4. Changes to evidence rules require a new `rule_set_version` and a documented rationale.
5. Never commit raw data, credentials, patient information or unverified PK values.
6. Synthetic data must be labelled `is_synthetic=true`.
7. If a change alters outputs on the demo dataset, regenerate the regression snapshot in a
   separate, explained commit.

See `docs/developer_guide.md` for details.
