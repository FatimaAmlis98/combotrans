"""Repository functions: the only place that reads/writes the database."""

from __future__ import annotations

from datetime import UTC, datetime
from typing import Any

import pandas as pd
from sqlalchemy import delete, select, text

from combotrans import __version__
from combotrans.core.models import MEASUREMENT_COLUMNS, DatasetManifestEntry
from combotrans.database.connection import init_db, session
from combotrans.database.schema import AnalysisRow, DatasetRow, MeasurementRow, ReportRow

BOOL_COLUMNS = ("is_synthetic", "is_duplicate")


def _iso(dt: datetime) -> str:
    """ISO timestamp in UTC. SQLite returns naive datetimes for timezone-aware columns; the
    values were written in UTC (``schema._now``), so the zone is restored rather than lost."""
    return (dt.replace(tzinfo=UTC) if dt.tzinfo is None else dt.astimezone(UTC)).isoformat()


def save_dataset(manifest: DatasetManifestEntry, data: pd.DataFrame, replace: bool = True,
                 url: str | None = None) -> int:
    with session(url) as s:
        if replace:
            s.execute(delete(MeasurementRow).where(MeasurementRow.dataset_id ==
                                                   manifest.dataset_id))
            s.execute(delete(DatasetRow).where(DatasetRow.dataset_id == manifest.dataset_id))
        s.add(DatasetRow(dataset_id=manifest.dataset_id, name=manifest.name,
                         provider=manifest.provider, manifest=manifest.model_dump(mode="json"),
                         is_synthetic=manifest.is_synthetic))
        s.commit()
    cols = [*MEASUREMENT_COLUMNS, "is_duplicate"]
    d = data.copy()
    if "is_duplicate" not in d:
        d["is_duplicate"] = False
    d = d[cols].astype(object).where(d[cols].notna(), None)
    for c in ("drug_a", "drug_b", "publication", "laboratory", "parent_dataset", "bio_replicate",
              "tech_replicate", "plate", "batch", "assay", "tissue", "cancer_type"):
        d[c] = d[c].map(lambda v: "" if v is None else str(v))
    d.to_sql("measurements", init_db(url), if_exists="append", index=False, chunksize=5000)
    return len(d)


def list_datasets(url: str | None = None) -> list[dict]:
    with session(url) as s:
        return [dict(dataset_id=r.dataset_id, name=r.name, provider=r.provider,
                     is_synthetic=r.is_synthetic, manifest=r.manifest,
                     created_at=_iso(r.created_at))
                for r in s.scalars(select(DatasetRow).order_by(DatasetRow.dataset_id))]


def load_measurements(dataset_ids: list[str] | None = None, url: str | None = None
                      ) -> pd.DataFrame:
    """Measurements in insertion order. ``ORDER BY id`` matters: PostgreSQL does not return
    rows in insertion order, and analyses must not depend on backend row order. Boolean flags
    are returned as bool (SQLite stores them as 0/1)."""
    q = "SELECT * FROM measurements"
    params: dict[str, Any] = {}
    engine = init_db(url)
    if dataset_ids:
        names = ",".join(f":d{i}" for i in range(len(dataset_ids)))
        q += f" WHERE dataset_id IN ({names})"
        params = {f"d{i}": d for i, d in enumerate(dataset_ids)}
    q += " ORDER BY id"
    with engine.connect() as c:
        df = pd.read_sql(text(q), c, params=params)
    for col in BOOL_COLUMNS:
        if col in df:
            df[col] = df[col].astype(bool)
    return df.drop(columns=["id"], errors="ignore").reset_index(drop=True)


def save_analysis(analysis_type: str, combination_id: str, drug_a: str, drug_b: str,
                  cell_line: str, result: dict, summary: str = "", is_synthetic: bool = False,
                  url: str | None = None) -> int:
    with session(url) as s:
        row = AnalysisRow(analysis_type=analysis_type, combination_id=combination_id,
                          drug_a=drug_a, drug_b=drug_b, cell_line=cell_line, result=result,
                          summary=summary, is_synthetic=is_synthetic,
                          software_version=__version__)
        s.add(row)
        s.commit()
        return int(row.id)


def recent_analyses(limit: int = 10, url: str | None = None) -> list[dict]:
    with session(url) as s:
        rows = s.scalars(select(AnalysisRow).order_by(AnalysisRow.id.desc()).limit(limit))
        return [dict(id=r.id, analysis_type=r.analysis_type, combination_id=r.combination_id,
                     drug_a=r.drug_a, drug_b=r.drug_b, cell_line=r.cell_line,
                     summary=r.summary, is_synthetic=r.is_synthetic,
                     created_at=_iso(r.created_at)) for r in rows]


def save_report(report_id: str, combination_id: str, paths: dict, is_synthetic: bool,
                url: str | None = None) -> None:
    with session(url) as s:
        s.merge(ReportRow(report_id=report_id, combination_id=combination_id, paths=paths,
                          is_synthetic=is_synthetic))
        s.commit()


def get_report(report_id: str, url: str | None = None) -> dict | None:
    with session(url) as s:
        r = s.get(ReportRow, report_id)
        if r is None:
            return None
        return dict(report_id=r.report_id, combination_id=r.combination_id, paths=r.paths,
                    is_synthetic=r.is_synthetic, created_at=_iso(r.created_at))
