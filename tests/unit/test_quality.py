import numpy as np
import pandas as pd

from combotrans.core.enums import DesignType, Suitability
from combotrans.efficacy.matrix import build_dose_matrix
from combotrans.quality.control_qc import z_prime
from combotrans.quality.data_quality import run_quality
from combotrans.quality.dose_matrix_qc import assess_matrix
from combotrans.quality.replicate_qc import modified_z
from tests.conftest import hill


def surf(a, b):
    ya, yb = hill(a, 0.3, 1), hill(b, 0.3, 1)
    return float(ya + yb - ya * yb)


def test_full_matrix_supported(block_factory):
    m = build_dose_matrix(block_factory(surf, n_bio=3, noise=0.01), "DrugA", "DrugB", "CL1")
    qc = assess_matrix(m)
    assert qc.design == DesignType.FULL_MATRIX
    assert qc.status("zip") == Suitability.SUPPORTED
    assert qc.status("bootstrap_uncertainty") == Suitability.SUPPORTED


def test_anchored_design_limits_loewe_zip(block_factory):
    df = block_factory(surf, conc_a=(0, 0.01, 0.03, 0.1, 0.3, 1, 3), conc_b=(0, 0.1, 1))
    qc = assess_matrix(build_dose_matrix(df, "DrugA", "DrugB", "CL1"))
    assert qc.design == DesignType.ANCHORED
    assert qc.status("bliss") == Suitability.SUPPORTED
    assert qc.status("loewe") == Suitability.NOT_SUPPORTED
    assert qc.status("bootstrap_uncertainty") == Suitability.NOT_SUPPORTED
    codes = {w.code for w in qc.warnings}
    assert "NO_BIOLOGICAL_REPLICATES" in codes


def test_missing_monotherapy_is_critical(block_factory):
    df = block_factory(surf)
    df = df[~((df["conc_b_um"] == 0) & (df["conc_a_um"] > 0))]
    qc = assess_matrix(build_dose_matrix(df, "DrugA", "DrugB", "CL1"))
    assert qc.status("bliss") == Suitability.NOT_SUPPORTED
    w = [w for w in qc.warnings if w.code == "MISSING_MONOTHERAPY"][0]
    assert w.why_it_matters and w.correction and w.affected_analyses


def test_every_warning_is_explained(block_factory):
    df = block_factory(surf, n_bio=3, noise=0.15, seed=4)
    df.loc[5, "inhibition"] = 3.0  # implausible value
    df.loc[:, "schedule"] = "unknown"
    rep = run_quality(df)
    codes = {w.code for w in rep.warnings}
    assert "IMPLAUSIBLE_RESPONSE" in codes and "MISSING_SCHEDULE" in codes
    for w in rep.warnings:
        assert w.detected and w.why_it_matters and w.correction and w.affected_analyses


def test_replicate_noise_detected(block_factory):
    df = block_factory(surf, n_bio=3, noise=0.2, seed=2)
    rep = run_quality(df)
    assert any(w.code == "HIGH_REPLICATE_VARIABILITY" for w in rep.warnings)


def test_batch_effect_detected(block_factory):
    df = block_factory(surf, n_bio=4, noise=0.01, seed=3)
    df.loc[df["batch"] == "B0", "inhibition"] += 0.3
    rep = run_quality(df)
    assert any(w.code == "POSSIBLE_BATCH_EFFECT" for w in rep.warnings)
    clean = run_quality(block_factory(surf, n_bio=4, noise=0.01, seed=3))
    assert not any(w.code == "POSSIBLE_BATCH_EFFECT" for w in clean.warnings)


def test_modified_z_and_z_prime():
    z = modified_z(np.array([0.5, 0.52, 0.49, 0.51, 1.5]))
    assert abs(z[-1]) > 3.5 and np.all(np.abs(z[:-1]) < 3.5)
    assert z_prime(np.array([1.0, 1.0, 1.02, 0.98]), np.array([0, 0.02, -0.02, 0.0])) > 0.9
    assert z_prime(np.array([1.0]), np.array([0.0])) is None


def test_vehicle_controls(block_factory):
    df = block_factory(surf)
    df.loc[df["control_type"] == "vehicle", "inhibition"] = 0.3
    rep = run_quality(df)
    assert any(w.code == "ABNORMAL_VEHICLE" for w in rep.warnings)
    assert rep.overall_status == Suitability.NOT_SUPPORTED
    assert isinstance(pd.DataFrame(rep.missingness), pd.DataFrame)
