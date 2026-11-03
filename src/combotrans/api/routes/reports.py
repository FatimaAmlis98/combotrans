"""Report and provenance endpoints."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

from fastapi import APIRouter, HTTPException
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

from combotrans.api.state import Source, resolve_pair, workspace
from combotrans.config import data_dir
from combotrans.database.repositories import get_report
from combotrans.reporting.report_generator import generate_report
from combotrans.workflow import assess_combination

router = APIRouter(tags=["reports"])
MEDIA = {"pdf": "application/pdf", "json": "application/json", "csv": "application/zip"}


class ReportRequest(BaseModel):
    combination: str = Field(..., max_length=200)
    cell_line: str | None = Field(None, max_length=128)
    source: Source = "processed"
    n_resamples: int = Field(100, ge=0, le=2000)


@router.post("/reports")
def create_report(req: ReportRequest) -> dict:
    ws = workspace(req.source)
    a, b = resolve_pair(ws, req.combination)
    r = assess_combination(ws, a, b, req.cell_line, n_resamples=req.n_resamples or None,
                           bootstrap=req.n_resamples > 0)
    out = generate_report(r)
    return {"report_id": out["report_id"], "formats": list(out["paths"])}


@router.get("/reports/{report_id}")
def report_meta(report_id: str) -> dict:
    r = get_report(report_id)
    if r is None:
        raise HTTPException(404, f"Report {report_id} not found")
    return {k: v for k, v in r.items() if k != "paths"} | {"formats": list(r["paths"])}


@router.get("/reports/{report_id}/download")
def download(report_id: str, format: Literal["pdf", "json", "csv"] = "pdf"):
    r = get_report(report_id)
    if r is None or format not in r["paths"]:
        raise HTTPException(404, "Report or format not found")
    p = Path(r["paths"][format]).resolve()
    if not p.is_relative_to(data_dir().resolve()) or not p.exists():
        raise HTTPException(404, "Report file unavailable")
    return FileResponse(p, media_type=MEDIA[format], filename=p.name)


@router.get("/provenance/{combination_id}")
def provenance(combination_id: str, source: Source = "processed",
               cell_line: str | None = None) -> dict:
    ws = workspace(source)
    a, b = resolve_pair(ws, combination_id)
    r = assess_combination(ws, a, b, cell_line, bootstrap=False)
    return {"combination_id": r.assessment.combination_id, "graph": r.graph,
            "is_synthetic": r.assessment.contains_synthetic_data}
