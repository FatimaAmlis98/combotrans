"""Reference tests for synergy models using analytically known cases.

Each test constructs data that are *exactly* consistent with one model's null hypothesis
(or with a hand-computable expectation) and checks that the implementation recovers it.
"""

from __future__ import annotations

import numpy as np
import pytest

from combotrans.efficacy.bliss import bliss_expected, bliss_matrix
from combotrans.efficacy.dose_response import fit_hill
from combotrans.efficacy.engine import run_efficacy
from combotrans.efficacy.hsa import hsa_matrix
from combotrans.efficacy.loewe import loewe_expected_point, loewe_matrix
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.efficacy.zip import zip_matrix
from tests.conftest import hill

EC_A, H_A = 0.3, 1.2
EC_B, H_B = 1.0, 0.9


def bliss_null(a, b):
    ya, yb = hill(a, EC_A, H_A), hill(b, EC_B, H_B)
    return float(ya + yb - ya * yb)


def test_bliss_textbook_values():
    # 50% and 50% -> 75% expected; 20% and 40% -> 52%
    assert bliss_expected(0.5, 0.5) == pytest.approx(0.75)
    assert bliss_expected(0.2, 0.4) == pytest.approx(0.52)
    assert bliss_expected(0.0, 0.7) == pytest.approx(0.7)
    assert bliss_expected(1.0, 0.3) == pytest.approx(1.0)


def test_bliss_null_surface_scores_zero(block_factory):
    df = block_factory(bliss_null)
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    syn, _ = bliss_matrix(m)
    assert np.nanmax(np.abs(syn)) < 1e-9


def test_bliss_detects_known_excess(block_factory):
    df = block_factory(lambda a, b: min(1.0, bliss_null(a, b) + (0.1 if a > 0 and b > 0 else 0)))
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    syn, _ = bliss_matrix(m)
    expected_cells = [min(1.0, bliss_null(a, b) + 0.1) - bliss_null(a, b)
                      for a in m.conc_a[1:] for b in m.conc_b[1:]]
    assert np.allclose(syn[1:, 1:].ravel(), 100 * np.array(expected_cells), atol=1e-9)


def test_hsa_hand_computed(block_factory):
    # combination equals the best single agent -> HSA = 0; +0.05 above -> +5
    def surf(a, b):
        return float(max(hill(a, EC_A, H_A), hill(b, EC_B, H_B)) + 0.05)
    df = block_factory(surf)
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    syn, _ = hsa_matrix(m)
    # monotherapy cells carry the +0.05 too, so HSA expected = max(mono)+0.05 -> 0 synergy?
    # compute explicitly
    exp = np.maximum(m.mean[:, 0][:, None], m.mean[0, :][None, :])
    assert np.allclose(syn[1:, 1:], 100 * (m.mean - exp)[1:, 1:])


def test_hsa_simple_numbers(block_factory):
    df = block_factory(lambda a, b: 0.6 if (a > 0 and b > 0) else (0.3 if a > 0 else 0.4),
                       conc_a=(0, 1), conc_b=(0, 1))
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    syn, _ = hsa_matrix(m)
    assert syn[1, 1] == pytest.approx(20.0)  # 0.6 - max(0.3, 0.4)
    bl, _ = bliss_matrix(m)
    assert bl[1, 1] == pytest.approx(100 * (0.6 - (0.3 + 0.4 - 0.12)))


def test_loewe_sham_combination_is_additive(block_factory):
    """A drug combined with itself is Loewe additive: E(a, b) = f(a + b)."""
    conc = (0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10)
    df = block_factory(lambda a, b: float(hill(a + b, EC_A, H_A, top=0.95)),
                       conc_a=conc, conc_b=conc)
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    fa = fit_hill(m.conc_a, m.mono_a)
    fb = fit_hill(m.conc_b, m.mono_b)
    syn, info = loewe_matrix(m, fa, fb)
    assert info["n_undefined_cells"] == 0
    assert np.nanmax(np.abs(syn[1:, 1:])) < 0.5  # < 0.5 percentage points


def test_loewe_point_analytic():
    # identical drugs: expected y solves (a+b)/C(y) = 1 -> y = f(a+b)
    from combotrans.efficacy.dose_response import DoseResponseFit
    f = DoseResponseFit(bottom=0, top=1, ec50=1.0, hill=1.0, se={}, r2=1, rmse=0, aic=0, n=8,
                        conc_min=0.01, conc_max=10)
    y = loewe_expected_point(0.5, 0.5, f, f)
    assert y == pytest.approx(0.5, abs=1e-8)  # f(1.0) = 0.5
    y = loewe_expected_point(1.0, 2.0, f, f)
    assert y == pytest.approx(0.75, abs=1e-8)  # f(3) = 3/4


def test_loewe_undefined_above_lower_emax():
    from combotrans.efficacy.dose_response import DoseResponseFit
    fa = DoseResponseFit(bottom=0, top=0.4, ec50=1.0, hill=1.0, se={}, r2=1, rmse=0, aic=0,
                         n=8, conc_min=0.01, conc_max=10)
    fb = DoseResponseFit(bottom=0, top=1.0, ec50=1.0, hill=1.0, se={}, r2=1, rmse=0, aic=0,
                         n=8, conc_min=0.01, conc_max=10)
    assert np.isnan(loewe_expected_point(10.0, 100.0, fa, fb))


def test_zip_null_surface_scores_zero(block_factory):
    df = block_factory(bliss_null)
    m = build_dose_matrix(df, "DrugA", "DrugB", "CL1")
    fa = fit_hill(m.conc_a, m.mono_a)
    fb = fit_hill(m.conc_b, m.mono_b)
    for mode in ("free", "fixed"):
        delta, info = zip_matrix(m, fa, fb, top_mode=mode)
        assert info["n_directional_fit_fallbacks"] == 0
        assert np.nanmax(np.abs(delta[1:, 1:])) < 0.5, mode


def test_zip_detects_potency_shift(block_factory):
    # drug B makes A 5x more potent -> positive ZIP
    def surf(a, b):
        yb = hill(b, EC_B, H_B)
        shift = 1 + 4 * yb
        ya = hill(a * shift, EC_A, H_A)
        return float(ya + yb - ya * yb)
    df = block_factory(surf)
    res = run_efficacy(df, "DrugA", "DrugB", "CL1", bootstrap=False)
    # a potency shift is positive interaction under ZIP and Bliss in every scored cell
    assert res.synergy_summary["zip"]["mean"] > 2
    assert res.synergy_summary["bliss"]["mean"] > 2
    assert np.all(res.synergy["bliss"][1:, 1:] > -1e-9)


def test_engine_reports_all_metrics_and_does_not_average(block_factory):
    df = block_factory(bliss_null, n_bio=3, noise=0.02, seed=1)
    res = run_efficacy(df, "DrugA", "DrugB", "CL1", n_resamples=60)
    for k in ("bliss", "hsa", "loewe", "zip"):
        assert k in res.synergy_summary
    assert "combined" not in res.synergy_summary
    b = res.synergy_summary["bliss"]["bootstrap"]
    assert b["estimable"] and b["ci_low"] < 0 < b["ci_high"]
    assert abs(res.synergy_summary["bliss"]["mean"]) < 3
