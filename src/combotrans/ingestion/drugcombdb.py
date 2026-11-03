"""DrugCombDB adapter (manual-import workflow).

DrugCombDB (http://drugcombdb.denglab.org / https://drugcombdb.idrblab.cn; Liu H et al.
NAR 2020) provides dose-response tables aggregated from several screens. The website was not
reachable from the development environment, so the adapter imports a user-downloaded file.

Default mapping (DrugCombDB dose-response table naming — **verify against your download**):

    BlockID → experiment_id     DrugRow → drug_a      DrugCol → drug_b
    ConcRow → conc_a            ConcCol → conc_b      ConcRowUnit / ConcColUnit → units
    Response → response (inhibition_percent)          CellLine → cell_line
    Source → study_id

Because DrugCombDB integrates NCI-ALMANAC and other screens, every record is tagged with
``parent_dataset`` derived from its source (default: the source name), preventing
re-distributed data from being counted as independent evidence.
"""

from __future__ import annotations

from pathlib import Path

from combotrans.harmonization.pipeline import ColumnMapping
from combotrans.ingestion.generic_upload import ImportResult, import_file, read_table

DEFAULT_MAPPING = ColumnMapping(
    columns={"experiment_id": "BlockID", "drug_a": "DrugRow", "drug_b": "DrugCol",
             "conc_a": "ConcRow", "conc_b": "ConcCol", "conc_unit_a": "ConcRowUnit",
             "conc_unit_b": "ConcColUnit", "response": "Response", "cell_line": "CellLine",
             "study_id": "Source"},
    constants={"response_type": "inhibition_percent", "schedule": "simultaneous"},
)
SOURCE_TO_DATASET = {"NCI-ALMANAC": "nci_almanac", "ALMANAC": "nci_almanac"}


def import_drugcombdb(path: str | Path, dataset_id: str = "drugcombdb",
                      mapping: ColumnMapping | None = None, **kw) -> ImportResult:
    raw = read_table(path)
    src_col = (mapping or DEFAULT_MAPPING).columns.get("study_id", "Source")
    if src_col in raw:
        raw["parent_dataset"] = raw[src_col].map(
            lambda s: SOURCE_TO_DATASET.get(str(s), str(s).lower()))
    return import_file(path, dataset_id, mapping or DEFAULT_MAPPING, source_key="drugcombdb",
                       raw=raw, **kw)
