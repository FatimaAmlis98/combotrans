"""Workspace cache shared by API routes (reloaded after uploads)."""

from __future__ import annotations

from threading import Lock
from typing import Literal

from fastapi import HTTPException

from combotrans.workflow import Workspace

Source = Literal["demo", "processed"]
_cache: dict[str, Workspace] = {}
_lock = Lock()


def workspace(source: Source) -> Workspace:
    with _lock:
        if source not in _cache:
            _cache[source] = Workspace.load_demo() if source == "demo" else Workspace.load()
        ws = _cache[source]
    if ws.data.empty:
        raise HTTPException(404, f"No data available for source '{source}'. Upload data or "
                                 "use source=demo.")
    return ws


def invalidate(source: Source | None = None) -> None:
    with _lock:
        if source is None:
            _cache.clear()
        else:
            _cache.pop(source, None)


def resolve_pair(ws: Workspace, combination: str) -> tuple[str, str]:
    if "+" in combination:
        a, b = (x.strip() for x in combination.split("+", 1))
        return tuple(sorted([a, b]))  # type: ignore[return-value]
    return ws.resolve_combination(combination)
