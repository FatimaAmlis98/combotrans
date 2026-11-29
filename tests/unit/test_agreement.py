"""Agreement statistics: hand-computed references."""

import numpy as np
import pytest

from combotrans.reproducibility.agreement import (cluster_bootstrap, cohen_kappa,
                                                  replication_rate, spearman, wilson)


def test_kappa_matches_hand_calculation():
    # 2x2 table [[20, 5], [10, 15]]: po = 0.7, pe = 0.5*0.6 + 0.5*0.4 = 0.5 -> kappa = 0.4
    a = np.array(["s"] * 25 + ["n"] * 25)
    b = np.array(["s"] * 20 + ["n"] * 5 + ["s"] * 10 + ["n"] * 15)
    assert cohen_kappa(a, b, ("s", "n")) == pytest.approx(0.4)
    assert cohen_kappa(a, a, ("s", "n")) == pytest.approx(1.0)
    assert cohen_kappa(np.array(["s", "s"]), np.array(["s", "s"]), ("s", "n")) is None
    assert cohen_kappa(np.array([]), np.array([])) is None


def test_wilson_reference_values():
    lo, hi = wilson(2, 82)
    assert lo == pytest.approx(0.006714, abs=1e-5) and hi == pytest.approx(0.084634, abs=1e-5)
    assert wilson(0, 0) == (None, None)


def test_replication_rate_and_spearman():
    a = np.array(["synergy", "synergy", "additive", "synergy"])
    b = np.array(["synergy", "additive", "synergy", "synergy"])
    assert replication_rate(a, b) == pytest.approx(2 / 3)
    assert replication_rate(np.array(["additive"]), np.array(["synergy"])) is None
    assert spearman(np.array([1, 2, 3, 4]), np.array([10, 20, 30, 40])) == pytest.approx(1.0)
    assert spearman(np.array([1, 2]), np.array([1, 2])) is None


def test_cluster_bootstrap_resamples_whole_clusters_and_pairs_statistics():
    rng = np.random.default_rng(0)
    clusters = np.repeat(np.arange(40), 5)
    x = np.repeat(rng.normal(size=40), 5) + rng.normal(scale=0.1, size=200)
    seen = []

    def mean_x(i):
        seen.append(i)
        return float(np.mean(x[i]))

    ci = cluster_bootstrap(clusters, mean_x, seed=1, n=200)
    assert ci[0] < np.mean(x) < ci[1]
    # every resample contains whole clusters (multiples of 5 rows per cluster)
    for idx in seen[:20]:
        assert all(np.bincount(clusters[idx]) % 5 == 0)
    both = cluster_bootstrap(clusters, {"a": mean_x, "diff": lambda i: 0.0}, seed=1, n=200)
    assert both["a"] == ci and both["diff"] == [0.0, 0.0]  # same resamples as the single call
