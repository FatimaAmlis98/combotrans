"""Relational schema (SQLAlchemy 2.0). Works with SQLite (default) and PostgreSQL."""

from __future__ import annotations

from datetime import UTC, datetime

from sqlalchemy import JSON, Boolean, DateTime, Float, Integer, String, Text
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column

SCHEMA_VERSION = "1.0"


def _now() -> datetime:
    return datetime.now(UTC)


class Base(DeclarativeBase):
    pass


class SchemaInfo(Base):
    __tablename__ = "schema_info"
    key: Mapped[str] = mapped_column(String(64), primary_key=True)
    value: Mapped[str] = mapped_column(String(256))


class DatasetRow(Base):
    __tablename__ = "datasets"
    dataset_id: Mapped[str] = mapped_column(String(128), primary_key=True)
    name: Mapped[str] = mapped_column(String(256))
    provider: Mapped[str] = mapped_column(String(256))
    manifest: Mapped[dict] = mapped_column(JSON)
    is_synthetic: Mapped[bool] = mapped_column(Boolean, default=False)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=_now)


class MeasurementRow(Base):
    __tablename__ = "measurements"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    measurement_id: Mapped[str] = mapped_column(String(128), index=True)
    dataset_id: Mapped[str] = mapped_column(String(128), index=True)
    study_id: Mapped[str] = mapped_column(String(128))
    experiment_id: Mapped[str] = mapped_column(String(256), index=True)
    publication: Mapped[str] = mapped_column(String(256), default="")
    laboratory: Mapped[str] = mapped_column(String(256), default="")
    parent_dataset: Mapped[str] = mapped_column(String(128), default="")
    bio_replicate: Mapped[str] = mapped_column(String(64), default="")
    tech_replicate: Mapped[str] = mapped_column(String(64), default="")
    plate: Mapped[str] = mapped_column(String(128), default="")
    batch: Mapped[str] = mapped_column(String(128), default="")
    assay: Mapped[str] = mapped_column(String(128), default="")
    cell_line: Mapped[str] = mapped_column(String(128), index=True)
    cell_line_original: Mapped[str] = mapped_column(String(128))
    model_type: Mapped[str] = mapped_column(String(16))
    tissue: Mapped[str] = mapped_column(String(128), default="")
    cancer_type: Mapped[str] = mapped_column(String(128), default="")
    drug_a: Mapped[str] = mapped_column(String(128), index=True)
    drug_a_original: Mapped[str] = mapped_column(String(128), default="")
    drug_b: Mapped[str] = mapped_column(String(128), index=True)
    drug_b_original: Mapped[str] = mapped_column(String(128), default="")
    conc_a_um: Mapped[float] = mapped_column(Float)
    conc_b_um: Mapped[float] = mapped_column(Float)
    conc_a_original: Mapped[str] = mapped_column(String(64), default="")
    conc_b_original: Mapped[str] = mapped_column(String(64), default="")
    schedule: Mapped[str] = mapped_column(String(32))
    duration_h: Mapped[float | None] = mapped_column(Float, nullable=True)
    response_type: Mapped[str] = mapped_column(String(32))
    response_original: Mapped[float] = mapped_column(Float)
    inhibition: Mapped[float] = mapped_column(Float)
    control_type: Mapped[str] = mapped_column(String(16))
    is_synthetic: Mapped[bool] = mapped_column(Boolean, default=False)
    is_duplicate: Mapped[bool] = mapped_column(Boolean, default=False)


class AnalysisRow(Base):
    __tablename__ = "analyses"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    analysis_type: Mapped[str] = mapped_column(String(32), index=True)
    combination_id: Mapped[str] = mapped_column(String(32), index=True)
    drug_a: Mapped[str] = mapped_column(String(128))
    drug_b: Mapped[str] = mapped_column(String(128))
    cell_line: Mapped[str] = mapped_column(String(128))
    summary: Mapped[str] = mapped_column(Text, default="")
    result: Mapped[dict] = mapped_column(JSON)
    is_synthetic: Mapped[bool] = mapped_column(Boolean, default=False)
    software_version: Mapped[str] = mapped_column(String(32))
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=_now)


class ReportRow(Base):
    __tablename__ = "reports"
    report_id: Mapped[str] = mapped_column(String(64), primary_key=True)
    combination_id: Mapped[str] = mapped_column(String(32), index=True)
    paths: Mapped[dict] = mapped_column(JSON)
    is_synthetic: Mapped[bool] = mapped_column(Boolean, default=False)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=_now)
