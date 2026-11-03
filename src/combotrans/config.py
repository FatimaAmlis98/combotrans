"""Configuration loading.

Settings come from YAML files in ``configs/`` (scientific rules and thresholds, versioned
with the code) and environment variables (deployment settings, never committed). The
project root is discovered from ``COMBOTRANS_HOME`` or by walking up from this file.
"""

from __future__ import annotations

import os
from functools import cache
from pathlib import Path
from typing import Any

import yaml


def project_root() -> Path:
    env = os.environ.get("COMBOTRANS_HOME")
    if env:
        return Path(env).resolve()
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "configs").is_dir() and (parent / "pyproject.toml").exists():
            return parent
    return Path.cwd()


def configs_dir() -> Path:
    return project_root() / "configs"


def data_dir() -> Path:
    return Path(os.environ.get("COMBOTRANS_DATA_DIR", project_root() / "data"))


@cache
def load_config(name: str) -> dict[str, Any]:
    """Load ``configs/<name>.yaml`` (cached)."""
    path = configs_dir() / f"{name}.yaml"
    if not path.exists():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def evidence_rules() -> dict[str, Any]:
    return load_config("evidence_rules")


def quality_rules() -> dict[str, Any]:
    return load_config("quality_rules")


def analysis_defaults() -> dict[str, Any]:
    return load_config("analysis_defaults")


def database_url() -> str:
    default = f"sqlite:///{data_dir() / 'combotrans.db'}"
    return os.environ.get("COMBOTRANS_DATABASE_URL", default)


def max_upload_mb() -> float:
    return float(os.environ.get("COMBOTRANS_MAX_UPLOAD_MB", load_config("app").get("max_upload_mb", 50)))
