"""DrugComb adapter (manual-import workflow).

DrugComb (https://drugcomb.fimm.fi/; Zheng S et al. NAR 2021) distributes dose-response
("response") tables with one row per dose cell. Automatic download was not reachable from the
development environment (connection reset on 2026-11-03), so the adapter imports a file the
user downloaded in a browser.

Default column mapping (DrugComb response tables, v1.5 naming — **verify against your
download**; override with ``--mapping`` YAML if the release differs):

    block_id → experiment_id      drug_row → drug_a        drug_col → drug_b
    conc_r   → conc_a             conc_c   → conc_b        conc_r_unit → conc_unit_a
    conc_c_unit → conc_unit_b     inhibition → response (inhibition_percent)
    cell_line_name → cell_line    study_name → study_id

DrugComb aggregates many original studies (including NCI-ALMANAC). When a ``study_name``
identifies an aggregated source, set ``parent_dataset`` (``ALMANAC`` → ``nci_almanac``) so
that re-distributed records are not counted as independent replication.
"""

from __future__ import annotations

from pathlib import Path

from combotrans.harmonization.pipeline import ColumnMapping
from combotrans.ingestion.generic_upload import ImportResult, import_file, read_table

DEFAULT_MAPPING = ColumnMapping(
    columns={"experiment_id": "block_id", "drug_a": "drug_row", "drug_b": "drug_col",
             "conc_a": "conc_r", "conc_b": "conc_c", "conc_unit_a": "conc_r_unit",
             "conc_unit_b": "conc_c_unit", "response": "inhibition",
             "cell_line": "cell_line_name", "study_id": "study_name"},
    constants={"response_type": "inhibition_percent", "schedule": "simultaneous"},
)

#: DrugComb study names that re-distribute another dataset ComboTrans can import directly
PARENT_STUDIES = {"ALMANAC": "nci_almanac"}


def import_drugcomb(path: str | Path, dataset_id: str = "drugcomb",
                    mapping: ColumnMapping | None = None, **kw) -> ImportResult:
    raw = read_table(path)
    study_col = (mapping or DEFAULT_MAPPING).columns.get("study_id", "study_name")
    if study_col in raw:
        raw["parent_dataset"] = raw[study_col].map(PARENT_STUDIES).fillna("")
    return import_file(path, dataset_id, mapping or DEFAULT_MAPPING, source_key="drugcomb",
                       raw=raw, **kw)
