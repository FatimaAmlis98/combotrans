"""Meta-analysis implementation checked against statsmodels (independent implementation)
and against simulated data with known properties."""

import warnings

import numpy as np
import pytest
from statsmodels.stats.meta_analysis import combine_effects

from combotrans.reproducibility.meta_analysis import random_effects

pytestmark = pytest.mark.filterwarnings("ignore::Warning:statsmodels")
_ = warnings


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_matches_statsmodels_dl(seed):
    rng = np.random.default_rng(seed)
    k = 6
    v = rng.uniform(0.5, 2.0, k)
    y = rng.normal(3.0, np.sqrt(v + 1.5))
    ours = random_effects(y, v, ci_method="wald")
    ref = combine_effects(y, v, method_re="dl")
    if ref.tau2 < 0:
        # statsmodels 0.15 does not truncate the DL moment estimate at zero (giving negative
        # weights); the standard DL estimator truncates, so the RE estimate equals the FE one.
        assert ours.tau2 == 0.0
        assert ours.mu_random == pytest.approx(ref.mean_effect_fe, rel=1e-10)
        return
    assert ours.tau2 == pytest.approx(ref.tau2, rel=1e-8, abs=1e-10)
    assert ours.mu_random == pytest.approx(ref.mean_effect_re, rel=1e-8)
    assert ours.se_random == pytest.approx(ref.sd_eff_w_re, rel=1e-8)
    assert ours.q == pytest.approx(ref.q, rel=1e-8)
    assert ours.mu_fixed == pytest.approx(ref.mean_effect_fe, rel=1e-8)
    row = ref.summary_frame().loc["random effect"]
    assert ours.ci_low == pytest.approx(row["ci_low"], rel=1e-8)
    assert ours.ci_high == pytest.approx(row["ci_upp"], rel=1e-8)


def test_hksj_matches_statsmodels():
    rng = np.random.default_rng(5)
    v = rng.uniform(0.5, 2.0, 5)
    y = rng.normal(1.0, np.sqrt(v + 0.5))
    ours = random_effects(y, v, ci_method="HKSJ")
    ref = combine_effects(y, v, method_re="dl", use_t=True)
    # statsmodels "random effect wls" with t distribution == Hartung-Knapp-Sidik-Jonkman
    row = ref.summary_frame().loc["random effect wls"]
    assert ours.ci_low == pytest.approx(row["ci_low"], rel=1e-8)
    assert ours.ci_high == pytest.approx(row["ci_upp"], rel=1e-8)


def test_homogeneous_data_tau_zero_and_coverage():
    """Simulation with known truth: no between-study heterogeneity, mu = 2."""
    rng = np.random.default_rng(42)
    covered, tau0 = 0, 0
    n = 400
    for _ in range(n):
        v = rng.uniform(0.2, 1.0, 8)
        y = rng.normal(2.0, np.sqrt(v))
        r = random_effects(y, v, ci_method="HKSJ")
        covered += r.ci_low <= 2.0 <= r.ci_high
        tau0 += r.tau2 == 0
    assert 0.92 <= covered / n <= 0.98
    assert tau0 / n > 0.4


def test_identical_effects():
    r = random_effects([1.0, 1.0, 1.0], [0.1, 0.2, 0.3])
    assert r.tau2 == 0 and r.i2 == 0 and r.mu_random == pytest.approx(1.0)


def test_requires_two_studies():
    with pytest.raises(ValueError):
        random_effects([1.0], [0.1])
