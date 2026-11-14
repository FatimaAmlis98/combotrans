"""Alembic environment. Driven programmatically by ``combotrans.database.migrate``; the
connection (or URL) is passed in ``config.attributes`` so no ``alembic.ini`` is needed."""

from __future__ import annotations

from alembic import context
from sqlalchemy import create_engine

from combotrans.database.schema import Base

config = context.config
target_metadata = Base.metadata


def _configure(connection) -> None:
    # batch mode lets ALTER COLUMN work on SQLite (table copy-and-move)
    context.configure(connection=connection, target_metadata=target_metadata,
                      render_as_batch=connection.dialect.name == "sqlite",
                      compare_type=True)


def run_migrations_online() -> None:
    connection = config.attributes.get("connection")
    if connection is not None:
        _configure(connection)
        with context.begin_transaction():
            context.run_migrations()
        return
    engine = create_engine(config.get_main_option("sqlalchemy.url"))
    with engine.begin() as conn:
        _configure(conn)
        with context.begin_transaction():
            context.run_migrations()


if context.is_offline_mode():
    context.configure(url=config.get_main_option("sqlalchemy.url"), target_metadata=target_metadata,
                      literal_binds=True)
    with context.begin_transaction():
        context.run_migrations()
else:
    run_migrations_online()
