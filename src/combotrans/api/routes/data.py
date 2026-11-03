"""Dataset, drug and combination endpoints (including safe upload)."""

from __future__ import annotations

import re
import tempfile
from pathlib import Path

from fastapi import APIRouter, File, Form, HTTPException, Query, UploadFile

from combotrans.api.state import Source, invalidate, workspace
from combotrans.config import load_config, max_upload_mb
from combotrans.ingestion.generic_upload import import_file
from combotrans.ingestion.manifest import list_manifests

router = APIRouter(tags=["data"])
_SAFE = re.compile(r"[^A-Za-z0-9._-]")


@router.get("/datasets")
def datasets() -> dict:
    reg = load_config("datasets")["datasets"]
    imported = [m.model_dump(mode="json") for m in list_manifests()]
    return {"registered_sources": [{"id": k, "name": v["name"], "access": v["access"],
                                    "official_url": v.get("official_url")}
                                   for k, v in reg.items()],
            "imported": imported}


@router.post("/datasets/upload")
async def upload(file: UploadFile = File(...), dataset_id: str = Form(...),
                 response_type: str | None = Form(None),
                 is_synthetic: bool = Form(False)) -> dict:
    name = _SAFE.sub("_", Path(file.filename or "upload.csv").name)
    ext = Path(name).suffix.lower()
    if ext not in load_config("app")["allowed_upload_extensions"]:
        raise HTTPException(415, f"Unsupported file type {ext}")
    if not re.fullmatch(r"[A-Za-z0-9_-]{1,64}", dataset_id):
        raise HTTPException(422, "dataset_id must be 1-64 characters [A-Za-z0-9_-]")
    limit = int(max_upload_mb() * 1024 * 1024)
    content = await file.read(limit + 1)
    if len(content) > limit:
        raise HTTPException(413, f"File exceeds {max_upload_mb():g} MB limit")
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / name
        p.write_bytes(content)
        try:
            res = import_file(p, dataset_id, is_synthetic=is_synthetic,
                              default_response_type=response_type)
        except FileExistsError as exc:
            raise HTTPException(409, str(exc)) from exc
    invalidate("processed")
    h = res.harmonization
    return {"dataset_id": dataset_id, "records_imported": h.n_imported,
            "records_rejected": h.n_rejected,
            "rejection_reasons": h.rejected["rejection_reason"].value_counts().to_dict()
            if h.n_rejected else {},
            "manifest": res.manifest.model_dump(mode="json")}


@router.get("/drugs/search")
def drugs_search(q: str = Query("", max_length=100), source: Source = "processed") -> dict:
    ws = workspace(source)
    names = sorted({*ws.data["drug_a"], *ws.data["drug_b"]} - {""})
    hits = [n for n in names if q.lower() in n.lower()]
    out = []
    for n in hits[:100]:
        d = ws.drugs.get(n).model_dump() if ws.drugs and n in ws.drugs else {"canonical_name": n}
        out.append(d)
    return {"query": q, "n": len(hits), "drugs": out, "is_synthetic": ws.is_synthetic}


@router.get("/combinations/search")
def combinations_search(drug: str = Query("", max_length=100), cell_line: str = "",
                        source: Source = "processed") -> dict:
    ws = workspace(source)
    c = ws.combinations()
    if drug:
        c = c[(c["drug_a"].str.contains(drug, case=False, regex=False)) |
              (c["drug_b"].str.contains(drug, case=False, regex=False))]
    if cell_line:
        c = c[c["cell_line"].str.contains(cell_line, case=False, regex=False)]
    return {"n": len(c), "combinations": c.head(500).to_dict("records"),
            "is_synthetic": ws.is_synthetic}
