import pytest

from combotrans.core.exceptions import UnitConversionError
from combotrans.harmonization.units import (
    auc_to_micromolar_hours,
    from_micromolar,
    normalize_unit_label,
    time_to_hours,
    to_micromolar,
)


@pytest.mark.parametrize("value,unit,expected", [
    (1, "M", 1e6), (1, "mM", 1e3), (1, "µM", 1.0), (1, "uM", 1.0), (1, "μM", 1.0),
    (1, "nM", 1e-3), (1, "pM", 1e-6), (250, "nM", 0.25), (1e-7, "M", 0.1), (3, "micromolar", 3),
])
def test_molar_conversions(value, unit, expected):
    assert to_micromolar(value, unit) == pytest.approx(expected)


def test_mass_conversion_requires_molecular_weight():
    with pytest.raises(UnitConversionError):
        to_micromolar(500, "ng/mL")


@pytest.mark.parametrize("value,unit,mw,expected", [
    (500, "ng/mL", 500, 1.0),            # 500 ng/mL / 500 g/mol = 1 uM
    (1, "ug/mL", 250, 4.0),              # 1 mg/L / 250 = 4 uM
    (1, "mcg/mL", 250, 4.0),
    (1, "mg/L", 1000, 1.0),
    (0.5, "g/L", 500, 1000.0),
])
def test_mass_conversions(value, unit, mw, expected):
    assert to_micromolar(value, unit, mw) == pytest.approx(expected)


def test_roundtrip():
    for unit, mw in (("nM", None), ("ng/mL", 412.3), ("mM", None)):
        assert from_micromolar(to_micromolar(7.3, unit, mw), unit, mw) == pytest.approx(7.3)


@pytest.mark.parametrize("bad", [-1.0, float("nan"), float("inf")])
def test_invalid_values(bad):
    with pytest.raises(UnitConversionError):
        to_micromolar(bad, "uM")


def test_unknown_unit_and_bad_mw():
    with pytest.raises(UnitConversionError):
        to_micromolar(1, "furlongs")
    with pytest.raises(UnitConversionError):
        to_micromolar(1, "ng/mL", 0)


def test_auc_and_time():
    assert auc_to_micromolar_hours(1000, "ng*h/mL", 500) == pytest.approx(2.0)
    assert auc_to_micromolar_hours(3, "uM*h") == pytest.approx(3.0)
    assert auc_to_micromolar_hours(60, "uM*min") == pytest.approx(1.0)
    assert time_to_hours(2, "days") == 48
    assert normalize_unit_label(" µM ") == "um"


def test_auc_unicode_dot_units():
    assert auc_to_micromolar_hours(6.0, "µM∙hr") == pytest.approx(6.0)
    assert auc_to_micromolar_hours(18000, "ng∙h/mL", 529.5) == pytest.approx(18000 / 529.5)
    assert auc_to_micromolar_hours(23.4, "mcg·hr/mL", 194.15) == pytest.approx(23400 / 194.15)
