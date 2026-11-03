"""Report orchestration: one analysis bundle → JSON / CSV (zip) / PDF with a stable id."""

from __future__ import annotations

from datetime import UTC, datetime
from pathlib import Path

from combotrans.config import data_dir
from combotrans.core.provenance import stable_hash
from combotrans.ingestion.manifest import list_manifests
from combotrans.reporting.csv import write_csv_zip
from combotrans.reporting.json import to_jsonable, write_json
from combotrans.reporting.pdf import write_pdf

FORMATS = ("json", "csv", "pdf")


def reports_dir() -> Path:
    d = data_dir() / "reports"
    d.mkdir(parents=True, exist_ok=True)
    return d


def generate_report(analysis, formats: tuple[str, ...] = FORMATS, outdir: Path | None = None,
                    register: bool = True) -> dict:
    """``analysis`` is a :class:`combotrans.workflow.CombinationAnalysis`."""
    bundle = to_jsonable(analysis.to_dict())
    a = bundle["assessment"]
    report_id = "RPT-" + stable_hash([a["combination_id"], a["cell_line"],
                                      datetime.now(UTC).isoformat()])[:12]
    out = (outdir or reports_dir()) / report_id
    out.mkdir(parents=True, exist_ok=True)
    datasets = bundle["efficacy"]["provenance"].get("dataset_ids", [])
    manifests = {m.dataset_id: m.model_dump(mode="json") for m in list_manifests()
                 if m.dataset_id in datasets}
    meta = {"report_id": report_id, "datasets": datasets, "dataset_manifests": manifests}
    bundle["report_metadata"] = meta
    paths: dict[str, str] = {}
    if "json" in formats:
        paths["json"] = str(write_json(bundle, out / f"{report_id}.json"))
    if "csv" in formats:
        paths["csv"] = str(write_csv_zip(bundle, out / f"{report_id}_tables.zip"))
    if "pdf" in formats:
        paths["pdf"] = str(write_pdf(bundle, out / f"{report_id}.pdf", meta))
    if register:
        from combotrans.database.repositories import save_report
        save_report(report_id, a["combination_id"], paths, a["contains_synthetic_data"])
    return {"report_id": report_id, "paths": paths}
