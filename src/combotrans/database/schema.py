"""Relational schema (SQLAlchemy 2.0). Works with SQLite (default) and PostgreSQL.

Schema changes are made with Alembic migrations (``combotrans/database/migrations``); a change
here must come with a new revision, and ``SCHEMA_VERSION`` must match the latest one. The
migration test compares these models with a freshly migrated database on every backend.

Bounded ``String`` columns hold identifiers and fixed vocabularies. Names, labels and other
free text are ``Text``: PostgreSQL enforces ``VARCHAR(n)`` limits (SQLite does not), and drug
names in public datasets exceed 128 characters (e.g. full IUPAC names in DrugCombDB).
"""

from __future__ import annotations

from datetime import UTC, datetime

from sqlalchemy import JSON, Boolean, DateTime, Float, Integer, String, Text
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column

SCHEMA_VERSION = "1.1"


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
    name: Mapped[str] = mapped_column(Text)
    provider: Mapped[str] = mapped_column(Text)
    manifest: Mapped[dict] = mapped_column(JSON)
    is_synthetic: Mapped[bool] = mapped_column(Boolean, default=False)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=_now)


class MeasurementRow(Base):
    __tablename__ = "measurements"
    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    measurement_id: Mapped[str] = mapped_column(Text, index=True)
    dataset_id: Mapped[str] = mapped_column(String(128), index=True)
    study_id: Mapped[str] = mapped_column(Text)
    experiment_id: Mapped[str] = mapped_column(Text, index=True)
    publication: Mapped[str] = mapped_column(Text, default="")
    laboratory: Mapped[str] = mapped_column(Text, default="")
    parent_dataset: Mapped[str] = mapped_column(Text, default="")
    bio_replicate: Mapped[str] = mapped_column(Text, default="")
    tech_replicate: Mapped[str] = mapped_column(Text, default="")
    plate: Mapped[str] = mapped_column(Text, default="")
    batch: Mapped[str] = mapped_column(Text, default="")
    assay: Mapped[str] = mapped_column(Text, default="")
    cell_line: Mapped[str] = mapped_column(Text, index=True)
    cell_line_original: Mapped[str] = mapped_column(Text)
    model_type: Mapped[str] = mapped_column(String(16))
    tissue: Mapped[str] = mapped_column(Text, default="")
    cancer_type: Mapped[str] = mapped_column(Text, default="")
    drug_a: Mapped[str] = mapped_column(Text, index=True)
    drug_a_original: Mapped[str] = mapped_column(Text, default="")
    drug_b: Mapped[str] = mapped_column(Text, index=True)
    drug_b_original: Mapped[str] = mapped_column(Text, default="")
    conc_a_um: Mapped[float] = mapped_column(Float)
    conc_b_um: Mapped[float] = mapped_column(Float)
    conc_a_original: Mapped[str] = mapped_column(Text, default="")
    conc_b_original: Mapped[str] = mapped_column(Text, default="")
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
    drug_a: Mapped[str] = mapped_column(Text)
    drug_b: Mapped[str] = mapped_column(Text)
    cell_line: Mapped[str] = mapped_column(Text)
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
