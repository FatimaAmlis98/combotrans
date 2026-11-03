PY ?= python
.PHONY: install test lint docs demo api dashboard validate docker
install:
	$(PY) -m pip install -e ".[all]"
test:
	$(PY) -m pytest -q
lint:
	ruff check src tests app scripts && mypy
docs:
	mkdocs build --strict
demo:
	combotrans demo generate && $(PY) scripts/run_analysis.py --demo --out results/demo_run
api:
	uvicorn combotrans.api.main:app --reload --port 8000
dashboard:
	streamlit run app/Home.py
validate:
	$(PY) scripts/validate_almanac.py --file data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv --out validation/results
docker:
	docker compose up --build
