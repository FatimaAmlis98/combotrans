"""Database engine/session management. URL from ``COMBOTRANS_DATABASE_URL`` (default SQLite).

The schema is created and upgraded by Alembic migrations (``combotrans.database.migrate``),
checked once per URL per process.
"""

from __future__ import annotations

from pathlib import Path

from sqlalchemy import create_engine
from sqlalchemy.engine import Engine
from sqlalchemy.orm import Session, sessionmaker

from combotrans.config import database_url
from combotrans.database.migrate import ensure_schema

_ENGINES: dict[str, Engine] = {}
_READY: set[str] = set()


def get_engine(url: str | None = None) -> Engine:
    url = url or database_url()
    if url not in _ENGINES:
        if url.startswith("sqlite:///"):
            Path(url.removeprefix("sqlite:///")).parent.mkdir(parents=True, exist_ok=True)
        _ENGINES[url] = create_engine(url, future=True)
    return _ENGINES[url]


def init_db(url: str | None = None) -> Engine:
    """Create or migrate the schema to the latest revision (idempotent; once per URL)."""
    url = url or database_url()
    engine = get_engine(url)
    if url not in _READY:
        ensure_schema(engine)
        _READY.add(url)
    return engine


def reset_cache() -> None:
    """Forget engines and schema checks (tests, or after migrating outside this process)."""
    for e in _ENGINES.values():
        e.dispose()
    _ENGINES.clear()
    _READY.clear()


def session(url: str | None = None) -> Session:
    return sessionmaker(bind=init_db(url), future=True)()
