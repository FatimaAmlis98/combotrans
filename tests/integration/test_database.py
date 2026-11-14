"""Database schema migrations and repository round-trips, on SQLite and PostgreSQL.

PostgreSQL cases run when ``COMBOTRANS_TEST_POSTGRES_URL`` points at a disposable database
(e.g. ``postgresql+psycopg://user:pw@localhost/combotrans_test``); every table in it is dropped
before each test. CI runs them against a PostgreSQL service container.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest
from alembic.autogenerate import compare_metadata
from alembic.runtime.migration import MigrationContext
from sqlalchemy import MetaData, text
from typer.testing import CliRunner

from combotrans.cli import app as cli_app
from combotrans.core.models import MEASUREMENT_COLUMNS, DatasetManifestEntry
from combotrans.database import connection, migrate
from combotrans.database.repositories import (
    get_report,
    list_datasets,
    load_measurements,
    recent_analyses,
    save_analysis,
    save_dataset,
    save_report,
)
from combotrans.database.schema import SCHEMA_VERSION, Base
from combotrans.workflow import Workspace

PG_URL = os.environ.get("COMBOTRANS_TEST_POSTGRES_URL")
BACKENDS = ["sqlite", pytest.param("postgresql", marks=pytest.mark.skipif(
    not PG_URL, reason="set COMBOTRANS_TEST_POSTGRES_URL to run PostgreSQL tests"))]
LONG_NAME = ("[8S-(4E,6Z,8R*,9R*,10E,12R*,13S*,14R*,16S*)]-9-[(Aminocarbonyl)oxy]-13-hydroxy-"
             "8,14,19-trimethoxy-4,10,12,16-tetramethyl-2-azabicyclo[16.3.1]docosa-4,6,10,18,21-"
             "pentaene-3,20,22-trione")  # 189 characters; DrugCombDB lists names of this length


def _wipe(url: str) -> None:
    connection.reset_cache()
    engine = connection.get_engine(url)
    md = MetaData()
    md.reflect(engine)
    md.drop_all(engine)
    connection.reset_cache()


@pytest.fixture(params=BACKENDS)
def db_url(request, tmp_path):
    url = f"sqlite:///{tmp_path / 'db.sqlite'}" if request.param == "sqlite" else PG_URL
    _wipe(url)
    yield url
    connection.reset_cache()


def _manifest(dataset_id: str) -> DatasetManifestEntry:
    return DatasetManifestEntry(dataset_id=dataset_id, name="Demo (synthetic)",
                                provider="ComboTrans", is_synthetic=True)


def _demo(dataset_id: str = "demo") -> pd.DataFrame:
    return Workspace.load_demo().data.assign(dataset_id=dataset_id).reset_index(drop=True)


def test_migrated_schema_matches_models(db_url):
    engine = connection.init_db(db_url)
    assert migrate.current_revision(engine) == migrate.head_revision()
    with engine.connect() as conn:
        diffs = compare_metadata(MigrationContext.configure(conn, opts={"compare_type": True}),
                                 Base.metadata)
        version = conn.execute(text("SELECT value FROM schema_info "
                                    "WHERE key = 'schema_version'")).scalar_one()
    assert diffs == []
    assert version == SCHEMA_VERSION


def test_round_trip_keeps_order_values_and_types(db_url):
    df = _demo()
    assert save_dataset(_manifest("demo"), df, url=db_url) == len(df)
    back = load_measurements(["demo"], url=db_url)
    assert back["measurement_id"].tolist() == df["measurement_id"].tolist()  # insertion order
    for col in MEASUREMENT_COLUMNS:
        a, b = df[col], back[col]
        if pd.api.types.is_float_dtype(a):
            assert np.allclose(a.astype(float), b.astype(float), equal_nan=True), col
        elif col in ("is_synthetic",):
            assert b.dtype == bool and (a.astype(bool) == b).all(), col
        else:
            assert (a.fillna("").astype(str) == b.fillna("").astype(str)).all(), col
    assert back["is_duplicate"].dtype == bool
    # replacing a dataset does not duplicate it
    save_dataset(_manifest("demo"), df, url=db_url)
    assert len(load_measurements(["demo"], url=db_url)) == len(df)
    assert [d["dataset_id"] for d in list_datasets(url=db_url)] == ["demo"]


def test_long_names_are_stored_unchanged(db_url):
    df = _demo("long").head(20).copy()
    df["drug_a"] = df["drug_a_original"] = LONG_NAME
    df["experiment_id"] = df["experiment_id"] + "|" + LONG_NAME
    save_dataset(_manifest("long"), df, url=db_url)
    back = load_measurements(["long"], url=db_url)
    assert len(back) == 20 and (back["drug_a"] == LONG_NAME).all()
    assert back["experiment_id"].tolist() == df["experiment_id"].tolist()
    save_analysis("efficacy", "COMB-00000000", LONG_NAME, "B", "CELL", {"x": 1}, url=db_url)


def test_json_payloads_and_utc_timestamps(db_url):
    payload = {"values": [1, 2.5, None], "text": "inhibition ≥ 50 %", "nested": {"ok": True}}
    save_analysis("translational", "COMB-1", "A", "B", "X", payload, summary="s",
                  is_synthetic=True, url=db_url)
    a = recent_analyses(1, url=db_url)[0]
    assert a["is_synthetic"] is True
    assert a["created_at"].endswith("+00:00")
    save_report("RPT-1", "COMB-1", {"pdf": "a.pdf"}, True, url=db_url)
    save_report("RPT-1", "COMB-1", {"pdf": "b.pdf"}, True, url=db_url)  # upsert
    r = get_report("RPT-1", url=db_url)
    assert r is not None and r["paths"] == {"pdf": "b.pdf"} and r["created_at"].endswith("+00:00")


def _make_legacy(url: str) -> None:
    """A database as ComboTrans built it before migrations: schema 1.0, no alembic_version."""
    engine = connection.get_engine(url)
    migrate.upgrade(engine, migrate.BASELINE)
    with engine.begin() as conn:
        conn.execute(text("DROP TABLE alembic_version"))
        conn.execute(text(
            "INSERT INTO datasets (dataset_id, name, provider, manifest, is_synthetic, created_at)"
            " VALUES ('old', 'Old', 'lab', '{}', false, CURRENT_TIMESTAMP)"))
    connection.reset_cache()


def test_pre_migration_database_is_stamped_and_upgraded(db_url):
    _make_legacy(db_url)
    engine = connection.get_engine(db_url)
    assert migrate.current_revision(engine) is None
    connection.init_db(db_url)
    assert migrate.current_revision(engine) == migrate.head_revision()
    assert [d["dataset_id"] for d in list_datasets(url=db_url)] == ["old"]  # data kept
    df = _demo("new").head(5).assign(drug_a=LONG_NAME)
    save_dataset(_manifest("new"), df, url=db_url)  # widened columns accept long names
    new = load_measurements(["new"], url=db_url)
    assert len(new) == 5 and (new["drug_a"] == LONG_NAME).all()


def test_auto_migration_can_be_disabled(db_url, monkeypatch):
    _make_legacy(db_url)
    monkeypatch.setenv("COMBOTRANS_AUTO_MIGRATE", "0")
    with pytest.raises(migrate.SchemaVersionError, match="combotrans db upgrade"):
        connection.init_db(db_url)
    monkeypatch.delenv("COMBOTRANS_AUTO_MIGRATE")
    connection.init_db(db_url)


def test_database_from_newer_software_is_refused(db_url):
    engine = connection.init_db(db_url)
    with engine.begin() as conn:
        conn.execute(text("UPDATE alembic_version SET version_num = '9999'"))
    connection.reset_cache()
    with pytest.raises(migrate.SchemaVersionError, match="newer ComboTrans"):
        connection.init_db(db_url)


def test_downgrade_and_upgrade_round_trip(db_url):
    engine = connection.init_db(db_url)
    save_dataset(_manifest("demo"), _demo().head(10), url=db_url)
    migrate.downgrade(engine, migrate.BASELINE)
    assert migrate.current_revision(engine) == migrate.BASELINE
    migrate.upgrade(engine)
    assert migrate.current_revision(engine) == migrate.head_revision()
    assert len(load_measurements(["demo"], url=db_url)) == 10


def test_db_cli(db_url, monkeypatch):
    monkeypatch.setenv("COMBOTRANS_DATABASE_URL", db_url)
    runner = CliRunner()
    hist = runner.invoke(cli_app, ["db", "history"])
    assert hist.exit_code == 0 and "0001" in hist.output and "0002" in hist.output
    before = runner.invoke(cli_app, ["db", "current"])
    assert before.exit_code == 0 and "revision none" in before.output
    up = runner.invoke(cli_app, ["db", "upgrade"])
    assert up.exit_code == 0, up.output
    after = runner.invoke(cli_app, ["db", "current"])
    assert "up to date" in after.output
    if PG_URL and db_url == PG_URL:
        password = connection.get_engine(db_url).url.password
        assert ":***@" in after.output and f":{password}@" not in after.output + up.output
