
import pytest

from modules.molecular_generator import (
    smiles_to_molecule,
    generate_3d_geometry,
    get_cartesian_coordinates,
    generate_molecule_from_smiles
)


def test_valid_smiles():
    mol = smiles_to_molecule("c1ccccc1")
    assert mol is not None
    assert mol.GetNumHeavyAtoms() == 6


def test_invalid_smiles():
    with pytest.raises(ValueError):
        smiles_to_molecule("INVALID_SMILES")


def test_empty_smiles():
    with pytest.raises(ValueError):
        smiles_to_molecule("")


def test_3d_geometry_generation():
    mol = smiles_to_molecule("c1ccccc1")
    mol, method, status = generate_3d_geometry(mol)

    assert mol.GetNumConformers() > 0
    assert method in ["MMFF94", "UFF"]


def test_cartesian_coordinates():
    result = generate_molecule_from_smiles("c1ccccc1")

    assert result["coordinates"]
    assert result["total_atoms"] == 12
    assert result["heavy_atoms"] == 6


def test_coordinate_count():
    result = generate_molecule_from_smiles("c1ccccc1")

    lines = result["coordinates"].splitlines()

    assert len(lines) == result["total_atoms"]
