# Commands run inside the uv-managed environment (uv.lock). Use `make RUN=` to run
# them in an already-activated virtual environment instead.
RUN ?= uv run
PY ?= $(RUN) python
.PHONY: install test lint docs demo api dashboard validate docker
install:
	uv sync --all-extras
	$(RUN) pre-commit install
test:
	$(PY) -m pytest -q
lint:
	$(RUN) ruff check . && $(RUN) mypy
docs:
	$(RUN) mkdocs build --strict
demo:
	$(RUN) combotrans demo generate && $(PY) scripts/run_analysis.py --demo --out results/demo_run
api:
	$(RUN) uvicorn combotrans.api.main:app --reload --port 8000
dashboard:
	$(RUN) streamlit run app/Home.py
validate:
	$(PY) scripts/validate_almanac.py --file data/raw/nci_almanac/ComboDrugGrowth_Nov2017.csv --out validation/results
docker:
	docker compose up --build
