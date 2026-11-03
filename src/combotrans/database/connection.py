"""Database engine/session management. URL from ``COMBOTRANS_DATABASE_URL`` (default SQLite)."""

from __future__ import annotations

from pathlib import Path

from sqlalchemy import create_engine, select
from sqlalchemy.engine import Engine
from sqlalchemy.orm import Session, sessionmaker

from combotrans.config import database_url
from combotrans.database.schema import SCHEMA_VERSION, Base, SchemaInfo

_ENGINES: dict[str, Engine] = {}


def get_engine(url: str | None = None) -> Engine:
    url = url or database_url()
    if url not in _ENGINES:
        if url.startswith("sqlite:///"):
            Path(url.removeprefix("sqlite:///")).parent.mkdir(parents=True, exist_ok=True)
        _ENGINES[url] = create_engine(url, future=True)
    return _ENGINES[url]


def init_db(url: str | None = None) -> Engine:
    """Create tables if missing and record the schema version (idempotent)."""
    engine = get_engine(url)
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        row = s.scalar(select(SchemaInfo).where(SchemaInfo.key == "schema_version"))
        if row is None:
            s.add(SchemaInfo(key="schema_version", value=SCHEMA_VERSION))
            s.commit()
    return engine


def session(url: str | None = None) -> Session:
    return sessionmaker(bind=init_db(url), future=True)()
