"""Analysis endpoints. Request bodies are validated with Pydantic."""

from __future__ import annotations

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from combotrans.api.state import Source, resolve_pair, workspace
from combotrans.database.repositories import save_analysis
from combotrans.efficacy.engine import run_efficacy
from combotrans.harmonization.deduplication import combination_id
from combotrans.pharmacokinetics.compatibility import assess_exposure
from combotrans.quality.data_quality import run_quality
from combotrans.reporting.json import to_jsonable
from combotrans.reproducibility.engine import assess_reproducibility
from combotrans.selectivity.engine import assess_selectivity
from combotrans.workflow import assess_combination

router = APIRouter(prefix="/analysis", tags=["analysis"])


class CombinationRequest(BaseModel):
    combination: str = Field(..., max_length=200,
                             description="COMB-xxxxxxxx id or 'DRUG_A+DRUG_B'",
                             examples=["DEMO-01+DEMO-02"])
    cell_line: str | None = Field(None, max_length=128)
    schedule: str | None = Field(None, max_length=32)
    source: Source = "processed"
    n_resamples: int = Field(100, ge=0, le=2000, description="Bootstrap resamples")


class QualityRequest(BaseModel):
    dataset_id: str | None = Field(None, max_length=64)
    source: Source = "processed"


def _eff(req: CombinationRequest, bootstrap: bool = True):
    ws = workspace(req.source)
    a, b = resolve_pair(ws, req.combination)
    cl = req.cell_line or ws.default_cell_line(a, b)
    return ws, run_efficacy(ws.data, a, b, cl, req.schedule, bootstrap=bootstrap and
                            req.n_resamples > 0, n_resamples=req.n_resamples or None)


@router.post("/quality")
def quality(req: QualityRequest) -> dict:
    ws = workspace(req.source)
    df = ws.data if not req.dataset_id else ws.data[ws.data["dataset_id"] == req.dataset_id]
    if df.empty:
        raise HTTPException(404, f"Dataset {req.dataset_id!r} not found")
    return run_quality(df).model_dump(mode="json")


@router.post("/efficacy")
def efficacy(req: CombinationRequest) -> dict:
    _, eff = _eff(req)
    return to_jsonable(eff.to_dict())


@router.post("/exposure")
def exposure(req: CombinationRequest) -> dict:
    ws, eff = _eff(req, bootstrap=False)
    return to_jsonable(assess_exposure(eff, ws.pk_records, ws.drugs, ws.pk_profiles).to_dict())


@router.post("/selectivity")
def selectivity(req: CombinationRequest) -> dict:
    ws, eff = _eff(req, bootstrap=False)
    return to_jsonable(assess_selectivity(ws.data, eff).to_dict())


@router.post("/reproducibility")
def reproducibility(req: CombinationRequest) -> dict:
    ws = workspace(req.source)
    a, b = resolve_pair(ws, req.combination)
    return to_jsonable(assess_reproducibility(ws.data, a, b,
                                              n_resamples=max(req.n_resamples, 20)).to_dict())


@router.post("/translational")
def translational(req: CombinationRequest) -> dict:
    ws = workspace(req.source)
    a, b = resolve_pair(ws, req.combination)
    r = assess_combination(ws, a, b, req.cell_line, req.schedule,
                           n_resamples=req.n_resamples or None,
                           bootstrap=req.n_resamples > 0)
    A = r.assessment
    save_analysis("translational", combination_id(a, b), a, b, A.cell_line,
                  A.model_dump(mode="json"), A.category.value, A.contains_synthetic_data)
    return to_jsonable({"assessment": A.model_dump(mode="json")})
