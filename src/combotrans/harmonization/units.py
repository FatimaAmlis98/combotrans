"""Centralised unit conversion.

All concentrations are normalised to **micromolar (µM)**. Molar units convert by exact
powers of ten. Mass concentrations (e.g. ng/mL) convert to molar **only** when a verified
molecular weight (g/mol) is supplied; otherwise :class:`UnitConversionError` is raised —
there is no default molecular weight.

    c[µM] = c[ng/mL] / MW[g/mol]

Derivation: 1 ng/mL = 1e-6 g/L; dividing by MW (g/mol) gives 1e-6/MW mol/L = 1/MW µM.
Example: 500 ng/mL of a 500 g/mol compound = 1 µM. The tests in
tests/unit/test_units.py verify conversions against hand-computed values.
"""

from __future__ import annotations

import math
import re

from combotrans.core.exceptions import UnitConversionError

# factor to convert to micromolar
_MOLAR_TO_UM: dict[str, float] = {
    "m": 1e6,
    "mm": 1e3,
    "um": 1.0,
    "nm": 1e-3,
    "pm": 1e-6,
}

# factor to convert to grams per litre
_MASS_TO_G_PER_L: dict[str, float] = {
    "g/l": 1.0,
    "mg/ml": 1.0,
    "mg/l": 1e-3,
    "ug/ml": 1e-3,
    "ug/l": 1e-6,
    "ng/ml": 1e-6,
    "ng/l": 1e-9,
    "pg/ml": 1e-9,
}

# time-integrated (AUC) units: concentration × time
_TIME_TO_H: dict[str, float] = {"h": 1.0, "hr": 1.0, "hour": 1.0, "min": 1 / 60, "d": 24.0, "day": 24.0}


def normalize_unit_label(unit: str) -> str:
    """Canonicalise a unit string: lower case, µ/μ/mc -> u, remove spaces and 'olar'."""
    if unit is None:
        raise UnitConversionError("Unit is missing")
    u = str(unit).strip()
    u = u.replace("µ", "u").replace("μ", "u").replace("µ", "u")
    u = u.lower().replace(" ", "")
    u = re.sub(r"^mc(?=[gm])", "u", u)  # mcg/mL -> ug/ml, mcM -> uM
    u = u.replace("molar", "m").replace("mol/l", "m").replace("micro", "u").replace("nano", "n")
    aliases = {"um": "um", "mol": "m"}
    return aliases.get(u, u)


def is_molar_unit(unit: str) -> bool:
    return normalize_unit_label(unit) in _MOLAR_TO_UM


def is_mass_unit(unit: str) -> bool:
    return normalize_unit_label(unit) in _MASS_TO_G_PER_L


def to_micromolar(value: float, unit: str, molecular_weight: float | None = None) -> float:
    """Convert a concentration to µM.

    Parameters
    ----------
    value: concentration value (must be finite and >= 0)
    unit: unit label (M, mM, µM, nM, pM, g/L, mg/L, µg/mL, ng/mL, ...)
    molecular_weight: g/mol; required for mass units and must be > 0.
    """
    if value is None or not math.isfinite(float(value)):
        raise UnitConversionError(f"Concentration value is not finite: {value!r}")
    value = float(value)
    if value < 0:
        raise UnitConversionError(f"Negative concentration: {value}")
    u = normalize_unit_label(unit)
    if u in _MOLAR_TO_UM:
        return value * _MOLAR_TO_UM[u]
    if u in _MASS_TO_G_PER_L:
        if molecular_weight is None:
            raise UnitConversionError(
                f"Cannot convert mass concentration ({unit}) to molar without a verified "
                "molecular weight."
            )
        if not (molecular_weight > 0):
            raise UnitConversionError(f"Invalid molecular weight: {molecular_weight}")
        g_per_l = value * _MASS_TO_G_PER_L[u]
        return g_per_l / molecular_weight * 1e6
    raise UnitConversionError(f"Unsupported concentration unit: {unit!r}")


def from_micromolar(value_um: float, unit: str, molecular_weight: float | None = None) -> float:
    """Inverse of :func:`to_micromolar`."""
    u = normalize_unit_label(unit)
    if u in _MOLAR_TO_UM:
        return value_um / _MOLAR_TO_UM[u]
    if u in _MASS_TO_G_PER_L:
        if molecular_weight is None or molecular_weight <= 0:
            raise UnitConversionError("Molecular weight required for mass units")
        return value_um * 1e-6 * molecular_weight / _MASS_TO_G_PER_L[u]
    raise UnitConversionError(f"Unsupported concentration unit: {unit!r}")


def auc_to_micromolar_hours(value: float, unit: str, molecular_weight: float | None = None) -> float:
    """Convert an AUC such as ``ng·h/mL`` or ``µM·h`` to µM·h.

    Accepted forms: ``<conc>*<time>`` or ``<mass>*<time>/<vol>``, e.g. "ng*h/mL", "ng.h/mL",
    "uM*h", "ug·h/mL", "nmol*h/L" (treated as nM*h).
    """
    u = normalize_unit_label(unit)
    for dot in ("·", "∙", "⋅", "•", "×", "."):
        u = u.replace(dot, "*")
    u = u.replace("nmol*h/l", "nm*h").replace("umol*h/l", "um*h")
    m = re.fullmatch(r"(?P<a>[a-z]+)\*(?P<t>[a-z]+)(?:/(?P<v>[a-z]+))?", u)
    if not m:
        raise UnitConversionError(f"Unsupported AUC unit: {unit!r}")
    a, t, v = m.group("a"), m.group("t"), m.group("v")
    if t not in _TIME_TO_H:
        raise UnitConversionError(f"Unsupported AUC time unit in {unit!r}")
    conc_unit = f"{a}/{v}" if v else a
    return to_micromolar(value, conc_unit, molecular_weight) * _TIME_TO_H[t]


def time_to_hours(value: float, unit: str) -> float:
    u = str(unit).strip().lower().rstrip("s")
    if u not in _TIME_TO_H:
        raise UnitConversionError(f"Unsupported time unit: {unit!r}")
    return float(value) * _TIME_TO_H[u]
