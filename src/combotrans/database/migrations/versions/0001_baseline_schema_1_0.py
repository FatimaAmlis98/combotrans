"""Baseline: schema 1.0, exactly as ``Base.metadata.create_all`` built it before migrations.

Databases created before Alembic was introduced have these tables but no ``alembic_version``
table; ``combotrans.database.migrate`` stamps them at this revision instead of re-creating.

Revision ID: 0001
Revises:
Create Date: 2026-11-14
"""

from __future__ import annotations

import sqlalchemy as sa
from alembic import op

revision = "0001"
down_revision = None
branch_labels = None
depends_on = None


def upgrade() -> None:
    op.create_table(
        "schema_info",
        sa.Column("key", sa.String(64), primary_key=True),
        sa.Column("value", sa.String(256), nullable=False))
    op.create_table(
        "datasets",
        sa.Column("dataset_id", sa.String(128), primary_key=True),
        sa.Column("name", sa.String(256), nullable=False),
        sa.Column("provider", sa.String(256), nullable=False),
        sa.Column("manifest", sa.JSON, nullable=False),
        sa.Column("is_synthetic", sa.Boolean, nullable=False),
        sa.Column("created_at", sa.DateTime(timezone=True), nullable=False))
    op.create_table(
        "measurements",
        sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
        sa.Column("measurement_id", sa.String(128), nullable=False),
        sa.Column("dataset_id", sa.String(128), nullable=False),
        sa.Column("study_id", sa.String(128), nullable=False),
        sa.Column("experiment_id", sa.String(256), nullable=False),
        sa.Column("publication", sa.String(256), nullable=False),
        sa.Column("laboratory", sa.String(256), nullable=False),
        sa.Column("parent_dataset", sa.String(128), nullable=False),
        sa.Column("bio_replicate", sa.String(64), nullable=False),
        sa.Column("tech_replicate", sa.String(64), nullable=False),
        sa.Column("plate", sa.String(128), nullable=False),
        sa.Column("batch", sa.String(128), nullable=False),
        sa.Column("assay", sa.String(128), nullable=False),
        sa.Column("cell_line", sa.String(128), nullable=False),
        sa.Column("cell_line_original", sa.String(128), nullable=False),
        sa.Column("model_type", sa.String(16), nullable=False),
        sa.Column("tissue", sa.String(128), nullable=False),
        sa.Column("cancer_type", sa.String(128), nullable=False),
        sa.Column("drug_a", sa.String(128), nullable=False),
        sa.Column("drug_a_original", sa.String(128), nullable=False),
        sa.Column("drug_b", sa.String(128), nullable=False),
        sa.Column("drug_b_original", sa.String(128), nullable=False),
        sa.Column("conc_a_um", sa.Float, nullable=False),
        sa.Column("conc_b_um", sa.Float, nullable=False),
        sa.Column("conc_a_original", sa.String(64), nullable=False),
        sa.Column("conc_b_original", sa.String(64), nullable=False),
        sa.Column("schedule", sa.String(32), nullable=False),
        sa.Column("duration_h", sa.Float, nullable=True),
        sa.Column("response_type", sa.String(32), nullable=False),
        sa.Column("response_original", sa.Float, nullable=False),
        sa.Column("inhibition", sa.Float, nullable=False),
        sa.Column("control_type", sa.String(16), nullable=False),
        sa.Column("is_synthetic", sa.Boolean, nullable=False),
        sa.Column("is_duplicate", sa.Boolean, nullable=False))
    for col in ("measurement_id", "dataset_id", "experiment_id", "cell_line", "drug_a", "drug_b"):
        op.create_index(f"ix_measurements_{col}", "measurements", [col])
    op.create_table(
        "analyses",
        sa.Column("id", sa.Integer, primary_key=True, autoincrement=True),
        sa.Column("analysis_type", sa.String(32), nullable=False),
        sa.Column("combination_id", sa.String(32), nullable=False),
        sa.Column("drug_a", sa.String(128), nullable=False),
        sa.Column("drug_b", sa.String(128), nullable=False),
        sa.Column("cell_line", sa.String(128), nullable=False),
        sa.Column("summary", sa.Text, nullable=False),
        sa.Column("result", sa.JSON, nullable=False),
        sa.Column("is_synthetic", sa.Boolean, nullable=False),
        sa.Column("software_version", sa.String(32), nullable=False),
        sa.Column("created_at", sa.DateTime(timezone=True), nullable=False))
    op.create_index("ix_analyses_analysis_type", "analyses", ["analysis_type"])
    op.create_index("ix_analyses_combination_id", "analyses", ["combination_id"])
    op.create_table(
        "reports",
        sa.Column("report_id", sa.String(64), primary_key=True),
        sa.Column("combination_id", sa.String(32), nullable=False),
        sa.Column("paths", sa.JSON, nullable=False),
        sa.Column("is_synthetic", sa.Boolean, nullable=False),
        sa.Column("created_at", sa.DateTime(timezone=True), nullable=False))
    op.create_index("ix_reports_combination_id", "reports", ["combination_id"])
    op.bulk_insert(sa.table("schema_info", sa.column("key"), sa.column("value")),
                   [{"key": "schema_version", "value": "1.0"}])


def downgrade() -> None:
    for t in ("reports", "analyses", "measurements", "datasets", "schema_info"):
        op.drop_table(t)
