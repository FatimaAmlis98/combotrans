"""ComboTrans REST API (FastAPI).

Run: ``uvicorn combotrans.api.main:app --port 8000`` — OpenAPI docs at ``/docs``.

Design notes
------------
* Endpoints are synchronous functions: FastAPI executes them in a worker thread pool, so a
  long analysis does not block the event loop. A job queue was not added because a single
  translational assessment completes in seconds to tens of seconds (bootstrap size is a
  request parameter); see docs/architecture.md.
* Data source per request: ``source=demo`` (synthetic, labelled) or ``source=processed``.
* Uploads: extension allow-list, size limit (``COMBOTRANS_MAX_UPLOAD_MB``), sanitised file
  names, stored under data/raw/<dataset_id>/ without overwriting.
* No environment variables or filesystem paths outside the data directory are exposed.
"""

from __future__ import annotations

import logging
import time

from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse

from combotrans import DISCLAIMER, __version__
from combotrans.api.routes import analysis, data, reports
from combotrans.config import load_config
from combotrans.core.exceptions import (
    ComboTransError,
    InsufficientDataError,
    SchemaValidationError,
)

log = logging.getLogger("combotrans.api")

app = FastAPI(
    title="ComboTrans API",
    version=__version__,
    description="Evidence-based assessment of the translational potential of preclinical "
                f"cancer drug combinations. {DISCLAIMER}",
)
app.add_middleware(CORSMiddleware, allow_origins=load_config("app").get("cors_origins", []),
                   allow_methods=["GET", "POST"], allow_headers=["*"])


@app.middleware("http")
async def log_requests(request: Request, call_next):
    t0 = time.perf_counter()
    response = await call_next(request)
    log.info("%s %s -> %s (%.0f ms)", request.method, request.url.path, response.status_code,
             1000 * (time.perf_counter() - t0))
    return response


@app.exception_handler(SchemaValidationError)
async def _schema(_: Request, exc: SchemaValidationError):
    return JSONResponse(status_code=422, content={"error": "schema_validation", "detail": str(exc)})


@app.exception_handler(InsufficientDataError)
async def _insufficient(_: Request, exc: InsufficientDataError):
    return JSONResponse(status_code=422, content={"error": "insufficient_data",
                                                  "detail": str(exc)})


@app.exception_handler(KeyError)
async def _notfound(_: Request, exc: KeyError):
    return JSONResponse(status_code=404, content={"error": "not_found", "detail": str(exc)})


@app.exception_handler(ComboTransError)
async def _generic(_: Request, exc: ComboTransError):
    return JSONResponse(status_code=400, content={"error": type(exc).__name__,
                                                  "detail": str(exc)})


@app.get("/api/v1/health", tags=["meta"])
def health() -> dict:
    return {"status": "ok", "version": __version__, "disclaimer": DISCLAIMER}


app.include_router(data.router, prefix="/api/v1")
app.include_router(analysis.router, prefix="/api/v1")
app.include_router(reports.router, prefix="/api/v1")
