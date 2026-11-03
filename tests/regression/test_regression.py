"""Guards against silent changes in scientific outputs on the deterministic demo dataset."""

import json
from pathlib import Path

import pytest

from tests.regression.snapshot import snapshot

EXPECTED = json.loads((Path(__file__).parent / "expected_demo.json").read_text())


@pytest.fixture(scope="module")
def current():
    return snapshot()


@pytest.mark.parametrize("key", sorted(EXPECTED))
def test_matches_snapshot(current, key):
    exp, cur = EXPECTED[key], current[key]
    for field in ("cell_line", "category", "dimensions", "gaps"):
        assert cur[field] == exp[field], field
    for k, v in exp["synergy_mean"].items():
        if v is None:
            assert cur["synergy_mean"][k] is None, k
        else:
            assert cur["synergy_mean"][k] == pytest.approx(v, rel=1e-6, abs=1e-6), k
    assert cur["max_combination_inhibition"] == pytest.approx(exp["max_combination_inhibition"])
    for k, v in exp["ec50"].items():
        if v is None:
            assert cur["ec50"][k] is None, k
        else:
            assert cur["ec50"][k] == pytest.approx(v, rel=1e-4), k
