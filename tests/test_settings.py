
import pytest

from modules.settings import (
    FUNCTIONALS,
    BASIS_SETS,
    CALCULATION_OBJECTIVES,
    configure_calculation,
    validate_settings
)


def test_functionals_exist():
    assert "CAM-B3LYP" in FUNCTIONALS


def test_basis_sets_exist():
    assert "6-31+G(d,p)" in BASIS_SETS


def test_calculation_objectives_exist():
    assert "gamma_dynamic" in CALCULATION_OBJECTIVES


def test_valid_settings():
    result = validate_settings(
        "CAM-B3LYP",
        "6-31+G(d,p)",
        "gamma_dynamic"
    )
    assert result is True


def test_invalid_functional():
    with pytest.raises(ValueError):
        validate_settings(
            "INVALID",
            "6-31+G(d,p)",
            "beta"
        )


def test_dynamic_frequency_required():
    with pytest.raises(ValueError):
        configure_calculation("gamma_dynamic")


def test_dynamic_frequency_accepted():
    result = configure_calculation(
        "gamma_dynamic",
        frequency=0.02389
    )
    assert result["frequency"] == 0.02389
