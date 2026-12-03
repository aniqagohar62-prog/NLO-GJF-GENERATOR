
import pytest

from modules.gaussian_generator import generate_gaussian_input


SAMPLE_COORDINATES = """
C     0.00000000     0.00000000     0.00000000
H     0.00000000     0.00000000     1.00000000
"""


def test_generate_optimization_file():

    path, content = generate_gaussian_input(
        coordinates=SAMPLE_COORDINATES,
        filename="test_optimization",
        functional="CAM-B3LYP",
        basis_set="6-31+G(d,p)",
        objective="optimization"
    )

    assert path.exists()
    assert "#p CAM-B3LYP/6-31+G(d,p) Opt" in content


def test_generate_dynamic_gamma_file():

    path, content = generate_gaussian_input(
        coordinates=SAMPLE_COORDINATES,
        filename="test_dynamic_gamma",
        functional="B3LYP",
        basis_set="6-311G(d,p)",
        objective="gamma_dynamic",
        frequency=0.02389
    )

    assert path.exists()
    assert "--Link1--" in content
    assert "Polar=(DCSHG,Cubic)" in content
    assert "0.02389000" in content


def test_invalid_filename():

    with pytest.raises(ValueError):
        generate_gaussian_input(
            coordinates=SAMPLE_COORDINATES,
            filename=" ",
            functional="B3LYP",
            basis_set="6-31G(d)",
            objective="optimization"
        )


def test_missing_frequency():

    with pytest.raises(ValueError):
        generate_gaussian_input(
            coordinates=SAMPLE_COORDINATES,
            filename="test_missing_frequency",
            functional="B3LYP",
            basis_set="6-31G(d)",
            objective="gamma_dynamic"
        )


def test_invalid_processors():

    with pytest.raises(ValueError):
        generate_gaussian_input(
            coordinates=SAMPLE_COORDINATES,
            filename="test_processors",
            functional="B3LYP",
            basis_set="6-31G(d)",
            objective="optimization",
            processors=0
        )
