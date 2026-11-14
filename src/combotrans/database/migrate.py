"""Schema migrations (Alembic), driven from Python so no ``alembic.ini`` is needed.

``ensure_schema(engine)`` is called once per database URL by ``init_db``:

* empty database → migrate to the latest revision;
* tables from before migrations existed (schema 1.0, no ``alembic_version``) → stamp the
  baseline revision, then migrate;
* behind the latest revision → migrate, unless ``COMBOTRANS_AUTO_MIGRATE=0`` (e.g. a shared
  PostgreSQL server where an administrator runs ``combotrans db upgrade``), in which case an
  error explains what to run;
* ahead of this software (a newer ComboTrans migrated it) → error, never a silent downgrade.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

from alembic import command
from alembic.config import Config
from alembic.runtime.migration import MigrationContext
from alembic.script import ScriptDirectory
from sqlalchemy import inspect
from sqlalchemy.engine import Engine

from combotrans.core.exceptions import ComboTransError

log = logging.getLogger(__name__)
MIGRATIONS = Path(__file__).parent / "migrations"
BASELINE = "0001"


class SchemaVersionError(ComboTransError):
    """The database schema does not match this version of ComboTrans."""


def _scripts() -> ScriptDirectory:
    cfg = Config()
    cfg.set_main_option("script_location", str(MIGRATIONS))
    return ScriptDirectory.from_config(cfg)


def alembic_config(engine: Engine) -> Config:
    """Alembic config for ``engine``. The open connection is handed to ``env.py`` through
    ``config.attributes``, so the URL (and any password in it) is never written to a file."""
    cfg = Config()
    cfg.set_main_option("script_location", str(MIGRATIONS))
    cfg.set_main_option("sqlalchemy.url", engine.url.render_as_string(hide_password=False)
                        .replace("%", "%%"))
    return cfg


def head_revision() -> str:
    head = _scripts().get_current_head()
    assert head is not None
    return head


def history() -> list[tuple[str, str]]:
    """(revision, first line of its description), oldest first."""
    revs = list(_scripts().walk_revisions())[::-1]
    return [(r.revision, (r.doc or "").splitlines()[0]) for r in revs]


def current_revision(engine: Engine) -> str | None:
    with engine.connect() as conn:
        return MigrationContext.configure(conn).get_current_revision()


def _run(engine: Engine, fn, *args) -> None:
    cfg = alembic_config(engine)
    with engine.begin() as conn:
        cfg.attributes["connection"] = conn
        fn(cfg, *args)


def upgrade(engine: Engine, revision: str = "head") -> None:
    if current_revision(engine) is None and _has_legacy_tables(engine):
        log.info("Database has schema 1.0 tables without migration history: stamping %s",
                 BASELINE)
        _run(engine, command.stamp, BASELINE)
    _run(engine, command.upgrade, revision)


def downgrade(engine: Engine, revision: str) -> None:
    _run(engine, command.downgrade, revision)


def _has_legacy_tables(engine: Engine) -> bool:
    return "measurements" in set(inspect(engine).get_table_names())


def auto_migrate_enabled() -> bool:
    return os.environ.get("COMBOTRANS_AUTO_MIGRATE", "1").strip().lower() not in ("0", "false", "no")


def ensure_schema(engine: Engine) -> None:
    head = head_revision()
    cur = current_revision(engine)
    if cur == head:
        return
    known = {r for r, _ in history()}
    if cur is not None and cur not in known:
        raise SchemaVersionError(
            f"Database is at schema revision {cur}, which this version of ComboTrans does not "
            f"know (latest: {head}). It was probably migrated by a newer ComboTrans; upgrade "
            "the software rather than the database.")
    if cur is not None or _has_legacy_tables(engine):
        if not auto_migrate_enabled():
            raise SchemaVersionError(
                f"Database schema is at revision {cur or 'pre-migration (1.0)'}; this version "
                f"needs {head}. Run `combotrans db upgrade` (automatic migration is disabled by "
                "COMBOTRANS_AUTO_MIGRATE=0).")
        log.info("Migrating database schema from %s to %s", cur or "1.0 (unversioned)", head)
    upgrade(engine)
