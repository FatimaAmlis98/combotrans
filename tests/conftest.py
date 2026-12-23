"""Shared test fixtures. All data here are synthetic and generated analytically."""

from __future__ import annotations

import os
from collections.abc import Callable

import numpy as np
import pandas as pd
import pytest

from combotrans.core.models import MEASUREMENT_COLUMNS


def hill(x, ec50, h, top=1.0):
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(x > 0, top / (1 + (ec50 / np.where(x > 0, x, 1)) ** h), 0.0)


def make_block(
    surface: Callable[[float, float], float],
    conc_a=(0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
    conc_b=(0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
    drug_a="DrugA",
    drug_b="DrugB",
    cell_line="CL1",
    n_bio=1,
    noise=0.0,
    seed=0,
    model_type="cancer",
    tissue="",
    study_id="S1",
    dataset_id="test",
    schedule="simultaneous",
    duration_h=72.0,
    assay="CTG",
    response_type="inhibition_fraction",
    include_vehicle=True,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    k = 0
    for r in range(n_bio):
        for a in conc_a:
            for b in conc_b:
                if a == 0 and b == 0:
                    if not include_vehicle:
                        continue
                    ctrl, da, db = "vehicle", "", ""
                else:
                    ctrl, da, db = "none", drug_a, drug_b
                y = 0.0 if a == 0 and b == 0 else float(surface(a, b))
                y += rng.normal(0, noise) if noise else 0.0
                rows.append({
                    "measurement_id": f"{dataset_id}:{study_id}:{k}", "dataset_id": dataset_id,
                    "study_id": study_id,
                    "experiment_id": f"{dataset_id}::{study_id}::{cell_line}::{drug_a}+{drug_b}",
                    "publication": "", "laboratory": "", "parent_dataset": "",
                    "bio_replicate": str(r + 1), "tech_replicate": "1", "plate": f"P{r}",
                    "batch": f"B{r}", "assay": assay, "cell_line": cell_line,
                    "cell_line_original": cell_line, "model_type": model_type,
                    "tissue": tissue,
                    "cancer_type": "", "drug_a": da, "drug_a_original": da, "drug_b": db,
                    "drug_b_original": db, "conc_a_um": float(a), "conc_b_um": float(b),
                    "conc_a_original": f"{a} uM", "conc_b_original": f"{b} uM",
                    "schedule": schedule, "duration_h": duration_h,
                    "response_type": response_type, "response_original": y,
                    "inhibition": y, "control_type": ctrl, "is_synthetic": True,
                })
                k += 1
    df = pd.DataFrame(rows)[MEASUREMENT_COLUMNS]
    df["is_duplicate"] = False
    return df


@pytest.fixture
def block_factory():
    return make_block


@pytest.fixture(autouse=True)
def _isolated_data_dir(tmp_path, monkeypatch):
    monkeypatch.setenv("COMBOTRANS_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setenv("COMBOTRANS_DATABASE_URL", f"sqlite:///{tmp_path / 'test.db'}")
    yield


def pytest_collection_modifyitems(config, items):
    if os.environ.get("COMBOTRANS_LIVE_TESTS") != "1":
        skip = pytest.mark.skip(reason="live web-service test; set COMBOTRANS_LIVE_TESTS=1")
        for item in items:
            if "live" in item.keywords:
                item.add_marker(skip)
