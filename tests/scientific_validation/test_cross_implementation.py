"""Cross-implementation check against the independent ``synergy`` package (Wooten et al.,
Bioinformatics 2021; https://github.com/djwooten/synergy).

Both implementations receive the same monotherapy Hill curves (ComboTrans fits converted to
the viability scale), so the comparison isolates the null-model calculations.

Pre-specified acceptance (written before running):
* Bliss (using fitted single-drug curves in both) and Loewe: max |difference| < 1e-6 pp in
  cells where both are defined.

Outcome / deviation (recorded after running): Bliss met the criterion. Loewe did NOT meet
1e-6 pp (max 1.5e-4 pp). The cause was traced: ``synergy`` solves the Loewe equation with
``scipy.optimize.minimize_scalar`` at default tolerance (equation residual up to 3e-5),
whereas ComboTrans' Brent root has residual < 1e-9. The test therefore (i) asserts
ComboTrans' Loewe expectation satisfies a/C_A(y) + b/C_B(y) = 1 to < 1e-8 and (ii) compares
with ``synergy`` at 1e-3 pp, a tolerance justified by the reference solver's precision.
* ZIP: mean |difference| < 1 pp and Spearman rho > 0.99 (directional fits use different
  optimisers and bounds).

Methodological note: ComboTrans' reported Bliss uses *observed* monotherapy responses
(SynergyFinder convention); ``synergy``'s Bliss uses fitted curves. The Bliss check here
therefore compares ComboTrans' Bliss formula evaluated on the fitted curves.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest
from scipy.stats import spearmanr

synergy = pytest.importorskip("synergy")
from synergy.combination import ZIP, Bliss, Loewe  # noqa: E402
from synergy.single import Hill  # noqa: E402

from combotrans.efficacy.bliss import bliss_expected  # noqa: E402
from combotrans.efficacy.engine import run_efficacy  # noqa: E402
from combotrans.workflow import Workspace  # noqa: E402
from tests.conftest import hill, make_block  # noqa: E402

DEMO_BLOCKS = [("DEMO-01", "DEMO-02", "DEMO-BRCA-1"), ("DEMO-01", "DEMO-02", "DEMO-BRCA-2"),
               ("DEMO-03", "DEMO-04", "DEMO-BRCA-1"), ("DEMO-05", "DEMO-06", "DEMO-BRCA-2"),
               ("DEMO-07", "DEMO-08", "DEMO-BRCA-1"), ("DEMO-11", "DEMO-12", "DEMO-BRCA-2")]


def _hill_models(fa, fb):
    # inhibition y = top / (1 + (C/x)^h)  <=>  viability E = 1 + (1-top-1) x^h/(C^h+x^h)
    return (Hill(E0=1.0, Emax=1.0 - fa.top, h=fa.hill, C=fa.ec50),
            Hill(E0=1.0, Emax=1.0 - fb.top, h=fb.hill, C=fb.ec50))


def compare(res) -> dict:
    m = res.matrix
    fa, fb = res.fit_objects()["a"], res.fit_objects()["b"]
    A, B = np.meshgrid(m.conc_a, m.conc_b, indexing="ij")
    d1, d2, v = A.ravel(), B.ravel(), (1 - m.mean).ravel()
    combo = ((A > 0) & (B > 0)).ravel()
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h1, h2 = _hill_models(fa, fb)
        theirs = 100 * np.asarray(Bliss(drug1_model=h1, drug2_model=h2).fit(d1, d2, v))
        ours = 100 * (m.mean.ravel() - bliss_expected(fa.predict(d1), fb.predict(d2)))
        out["bliss"] = (ours[combo], theirs[combo])
        h1, h2 = _hill_models(fa, fb)
        theirs = 100 * np.asarray(Loewe(mode="delta_nan", drug1_model=h1,
                                        drug2_model=h2).fit(d1, d2, v))
        out["loewe"] = (res.synergy["loewe"].ravel()[combo], theirs[combo])
        h1, h2 = _hill_models(fa, fb)
        theirs = 100 * np.asarray(ZIP(drug1_model=h1, drug2_model=h2).fit(d1, d2, v))
        out["zip"] = (res.synergy["zip"].ravel()[combo], theirs[combo])
    return out


def _blocks():
    ws = Workspace.load_demo()
    for a, b, cl in DEMO_BLOCKS:
        yield f"{a}+{b}@{cl}", run_efficacy(ws.data, a, b, cl, bootstrap=False)

    def shift(x, y):
        yb = float(hill(y, 0.5, 1.0))
        ya = float(hill(x * (1 + 8 * yb), 0.3, 1.3))
        return ya + yb - ya * yb
    df = make_block(shift)
    yield "analytic potency shift", run_efficacy(df, "DrugA", "DrugB", "CL1", bootstrap=False)

    def null(x, y):
        ya, yb = float(hill(x, 0.3, 1.2, 0.9)), float(hill(y, 1.0, 0.9, 0.8))
        return ya + yb - ya * yb
    df = make_block(null)
    yield "analytic Bliss null", run_efficacy(df, "DrugA", "DrugB", "CL1", bootstrap=False)


@pytest.fixture(scope="module")
def comparisons():
    return {name: compare(res) for name, res in _blocks()}


def test_bliss_identical(comparisons):
    for name, c in comparisons.items():
        ours, theirs = c["bliss"]
        both = np.isfinite(ours) & np.isfinite(theirs)
        assert both.sum() > 0, name
        assert np.max(np.abs(ours[both] - theirs[both])) < 1e-6, name


def test_loewe_agrees_within_reference_solver_precision(comparisons):
    for name, c in comparisons.items():
        ours, theirs = c["loewe"]
        both = np.isfinite(ours) & np.isfinite(theirs)
        assert both.sum() > 0, name
        assert np.max(np.abs(ours[both] - theirs[both])) < 1e-3, name


def test_loewe_expectation_solves_equation_exactly():
    for _, res in _blocks():
        m = res.matrix
        fa, fb = res.fit_objects()["a"], res.fit_objects()["b"]
        y = res.synergy_info["loewe"]["expected"]
        A, B = np.meshgrid(m.conc_a, m.conc_b, indexing="ij")
        ok = (A > 0) & (B > 0) & np.isfinite(y)
        resid = A[ok] / fa.inverse(y[ok]) + B[ok] / fb.inverse(y[ok]) - 1
        assert np.max(np.abs(resid)) < 1e-8


def test_loewe_undefined_cells_agree(comparisons):
    for name, c in comparisons.items():
        ours, theirs = c["loewe"]
        assert np.array_equal(np.isfinite(ours), np.isfinite(theirs)), name


def test_zip_agreement(comparisons):
    for name, c in comparisons.items():
        ours, theirs = c["zip"]
        both = np.isfinite(ours) & np.isfinite(theirs)
        mad = float(np.mean(np.abs(ours[both] - theirs[both])))
        assert mad < 1.0, (name, mad)
        if np.std(theirs[both]) > 0.5:  # correlation is meaningless on a flat null surface
            assert spearmanr(ours[both], theirs[both]).statistic > 0.99, name
