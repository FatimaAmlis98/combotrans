"""Exposure-duration context: in-vitro continuous exposure vs human concentration-time course.

In-vitro screens usually expose cells continuously (e.g. 72 h) to a constant nominal
concentration. In patients, concentrations fluctuate within each dosing interval. For each
drug we estimate (only when the data allow it):

* time above the experimental concentration per dosing interval (one-compartment model at
  steady state, or an observed concentration-time profile when supplied);
* the in-vitro AUC (C × duration) relative to the human AUC accumulated over the same
  duration (AUC_interval × duration / τ).
"""

from __future__ import annotations

import pandas as pd

from combotrans.core.exceptions import InsufficientDataError
from combotrans.harmonization.units import to_micromolar
from combotrans.pharmacokinetics.exposure import DrugPKSummary
from combotrans.pharmacokinetics.pk_models import time_above_profile, time_above_steady_state


def duration_context(
    pk: DrugPKSummary,
    exp_conc_um: float,
    in_vitro_duration_h: float | None,
    profile: pd.DataFrame | None = None,
    molecular_weight: float | None = None,
) -> dict:
    out: dict = {"drug": pk.drug, "experimental_conc_um": exp_conc_um,
                 "in_vitro_duration_h": in_vitro_duration_h, "method": None,
                 "assumptions": [], "limitations": []}
    use_unbound = pk.cmax_unbound_um is not None
    if profile is not None and not profile.empty:
        try:
            conc = [to_micromolar(v, u, molecular_weight) for v, u in
                    zip(profile["concentration"], profile["unit"], strict=True)]
        except Exception as exc:  # noqa: BLE001
            out["limitations"].append(f"Profile could not be converted: {exc}")
        else:
            span = float(profile["time_h"].max() - profile["time_h"].min())
            t = time_above_profile(profile["time_h"].to_numpy(), conc, exp_conc_um)
            out.update(method="observed concentration-time profile (total)",
                       time_above_h=t, profile_span_h=span, fraction_of_profile=t / span
                       if span > 0 else None)
            out["assumptions"].append("Linear interpolation between sampled time points.")
            out["limitations"].append("Profile concentrations are total (not unbound) unless "
                                      "stated by the source.")
            return out
    if pk.half_life_h is None:
        out["limitations"].append("Half-life not available: time above concentration not "
                                  "estimated.")
        return out
    if pk.dosing_interval_h is None or not pk.steady_state:
        out["limitations"].append("Steady-state Cmax with a dosing interval is required for "
                                  "the per-interval estimate; not computed.")
        return out
    cmax = pk.cmax_unbound_um if use_unbound else pk.cmax_total_um
    if cmax is None:
        return out
    try:
        res = time_above_steady_state(cmax, pk.half_life_h, pk.dosing_interval_h, exp_conc_um)
    except InsufficientDataError as exc:
        out["limitations"].append(str(exc))
        return out
    out.update(method="one-compartment steady-state approximation", basis="unbound" if
               use_unbound else "total", **res)
    out["assumptions"] += ["Linear PK, mono-exponential decline from Cmax,ss.",
                           "Absorption phase ignored (time before Tmax not counted)."]
    if pk.auc_unbound_um_h is not None or pk.auc_total_um_h is not None:
        auc = pk.auc_unbound_um_h if use_unbound and pk.auc_unbound_um_h is not None \
            else pk.auc_total_um_h
        if in_vitro_duration_h:
            human_auc = auc * in_vitro_duration_h / pk.dosing_interval_h
            out["in_vitro_auc_um_h"] = exp_conc_um * in_vitro_duration_h
            out["human_auc_same_duration_um_h"] = human_auc
            out["auc_ratio_in_vitro_to_human"] = (exp_conc_um * in_vitro_duration_h) / human_auc
    return out
