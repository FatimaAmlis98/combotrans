"""Control-well validation.

* Vehicle controls should show ~0 inhibition after normalisation; a mean |inhibition| above
  the threshold suggests normalisation errors.
* Positive controls (if present) should show strong inhibition.
* Z'-factor (Zhang, Chung & Oldenburg, J Biomol Screen 1999;4:67-73)::

      Z' = 1 - 3 (σ_pos + σ_neg) / |μ_pos - μ_neg|

  computed per plate when both vehicle and positive controls exist. Z' >= 0.5 indicates an
  excellent assay window. Because ComboTrans stores normalised responses, Z' here reflects
  normalised control spread (raw signal Z' is preferable when raw intensities exist).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from combotrans.config import quality_rules
from combotrans.core.enums import Severity
from combotrans.quality.models import QCWarning


def z_prime(pos: np.ndarray, neg: np.ndarray) -> float | None:
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if len(pos) < 2 or len(neg) < 2:
        return None
    denom = abs(pos.mean() - neg.mean())
    if denom == 0:
        return None
    return float(1 - 3 * (pos.std(ddof=1) + neg.std(ddof=1)) / denom)


def control_checks(df: pd.DataFrame, scope: str) -> tuple[list[QCWarning], dict]:
    rules = quality_rules()["controls"]
    warns: list[QCWarning] = []
    veh = df[df["control_type"] == "vehicle"]
    pos = df[df["control_type"] == "positive"]
    summary: dict = {"n_vehicle": int(len(veh)), "n_positive": int(len(pos)), "plates": []}
    if veh.empty:
        warns.append(QCWarning(
            code="MISSING_VEHICLE_CONTROLS", severity=Severity.WARNING, scope=scope,
            detected="No vehicle-control measurements in the dataset.",
            why_it_matters="Responses cannot be checked for correct normalisation; the vehicle "
                           "cell is assumed to be 0 inhibition (normalised data).",
            affected_analyses=["normalisation_check", "z_prime"],
            correction="Include vehicle (e.g. DMSO-matched) wells on every plate, or confirm the "
                       "data were normalised to on-plate vehicle controls."))
    else:
        mean_veh = float(veh["inhibition"].mean())
        summary["vehicle_mean_inhibition"] = mean_veh
        if abs(mean_veh) > rules["vehicle_max_abs_mean_inhibition"]:
            warns.append(QCWarning(
                code="ABNORMAL_VEHICLE", severity=Severity.CRITICAL, scope=scope,
                detected=f"Mean vehicle inhibition = {mean_veh:.3f} (expected ~0).",
                why_it_matters="Mis-normalised data shift every expected and observed response "
                               "and bias synergy scores.",
                affected_analyses=["bliss", "hsa", "loewe", "zip", "dose_response_fit"],
                correction="Re-normalise each plate to its own vehicle controls."))
    if not pos.empty:
        mean_pos = float(pos["inhibition"].mean())
        summary["positive_mean_inhibition"] = mean_pos
        if mean_pos < rules["positive_min_mean_inhibition"]:
            warns.append(QCWarning(
                code="WEAK_POSITIVE_CONTROL", severity=Severity.WARNING, scope=scope,
                detected=f"Mean positive-control inhibition = {mean_pos:.2f}.",
                why_it_matters="A weak positive control indicates a compressed assay window; "
                               "maximal effects may be underestimated.",
                affected_analyses=["dose_response_fit", "efficacy"],
                correction="Verify the positive-control compound and concentration."))
    plate_col = "plate" if "plate" in df else None
    if plate_col and not veh.empty and not pos.empty:
        for plate, g in df.groupby(plate_col):
            zp = z_prime(g.loc[g["control_type"] == "positive", "inhibition"],
                         g.loc[g["control_type"] == "vehicle", "inhibition"])
            if zp is not None:
                summary["plates"].append({"plate": str(plate), "z_prime": zp})
        bad = [p for p in summary["plates"] if p["z_prime"] < rules["z_prime_min"]]
        if bad:
            warns.append(QCWarning(
                code="LOW_Z_PRIME", severity=Severity.WARNING, scope=scope,
                detected=f"{len(bad)} plate(s) with Z' < {rules['z_prime_min']}.",
                why_it_matters="A small separation between controls relative to their spread "
                               "makes intermediate responses unreliable.",
                affected_analyses=["all_plate_level_analyses"],
                correction="Investigate edge effects, dispensing and readout on these plates.",
                n_affected=len(bad), details={"plates": bad[:20]}))
    elif pos.empty:
        summary["note"] = "No positive controls recorded; Z' not computed."
    return warns, summary
