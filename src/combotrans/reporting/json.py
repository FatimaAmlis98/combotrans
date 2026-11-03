"""JSON report: the complete analysis bundle, NaN-safe."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np


def _clean(o: Any) -> Any:
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return None if math.isnan(f) or math.isinf(f) else f
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if hasattr(o, "value") and hasattr(o, "name") and not isinstance(o, str):  # Enum
        return o.value
    if hasattr(o, "model_dump"):
        return _clean(o.model_dump(mode="json"))
    if hasattr(o, "__dict__") and not isinstance(o, (str, bytes)):
        return _clean(o.__dict__)
    return o if isinstance(o, (str, int, bool)) or o is None else str(o)


def to_jsonable(payload: Any) -> Any:
    return _clean(payload)


def write_json(payload: dict, path: str | Path) -> Path:
    p = Path(path)
    p.write_text(json.dumps(to_jsonable(payload), indent=2))
    return p
