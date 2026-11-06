"""Vectorised concentration and response normalisation for measurement tables."""

from __future__ import annotations

import numpy as np
import pandas as pd

from combotrans.core.enums import ResponseType
from combotrans.core.exceptions import UnitConversionError
from combotrans.harmonization.units import to_micromolar


def convert_concentrations(
    values: pd.Series,
    units: pd.Series | str,
    molecular_weights: pd.Series | None = None,
) -> tuple[pd.Series, pd.Series]:
    """Convert a column to µM. Returns (converted, error_message) — errors are per row, not raised.

    Missing concentrations (NaN) are treated as 0 only by the caller when the row is a
    monotherapy/control by design; here they produce an error string.
    """
    if isinstance(units, str):
        units = pd.Series([units] * len(values), index=values.index)
    v = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    u = units.astype(str).to_numpy()
    mw = (pd.to_numeric(molecular_weights, errors="coerce").to_numpy(dtype=float)
          if molecular_weights is not None else np.full(len(v), np.nan))
    out = np.full(len(v), np.nan)
    errs = np.full(len(v), "", dtype=object)
    errs[~np.isfinite(v)] = "missing concentration"
    neg = np.isfinite(v) & (v < 0)
    errs[neg] = [f"Negative concentration: {x}" for x in v[neg]]
    ok = np.isfinite(v) & (v >= 0)
    # conversion is linear in the value, so convert 1.0 once per (unit, MW) combination
    keys = pd.DataFrame({"u": u, "mw": mw})
    for (unit, m), idx in keys[ok].groupby(["u", "mw"], dropna=False).groups.items():
        rows = np.asarray(idx)
        try:
            factor = to_micromolar(1.0, unit, None if pd.isna(m) else float(m))
        except (UnitConversionError, ValueError, TypeError) as exc:
            errs[rows] = str(exc)
            continue
        out[rows] = v[rows] * factor
    return pd.Series(out, index=values.index), pd.Series(errs, index=values.index)


def response_to_inhibition(values: pd.Series, response_type: ResponseType | str) -> pd.Series:
    """Convert a response column to fractional inhibition (0 = no effect, 1 = full).

    For NCI-60 percent growth (PG), PG = 100 means growth equal to control, 0 means no net
    growth (cytostasis) and negative values indicate cell kill. ComboTrans uses
    inhibition = 1 - PG/100, so values > 1 represent net cell kill. This is a monotone
    transformation, not equivalent to a viability readout; it is recorded in
    ``response_type`` so downstream analyses can account for it.
    """
    rt = ResponseType(response_type)
    v = pd.to_numeric(values, errors="coerce").astype(float)
    if rt == ResponseType.INHIBITION_FRACTION:
        return v
    if rt == ResponseType.INHIBITION_PERCENT:
        return v / 100.0
    if rt == ResponseType.VIABILITY_FRACTION:
        return 1.0 - v
    if rt in (ResponseType.VIABILITY_PERCENT, ResponseType.NCI_PERCENT_GROWTH):
        return 1.0 - v / 100.0
    raise ValueError(f"Unsupported response type {response_type}")
