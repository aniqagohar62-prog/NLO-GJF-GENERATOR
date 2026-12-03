
# ==========================================
# NLO-GJF GENERATOR
# Molecular Structure Generator
# ==========================================

from rdkit import Chem
from rdkit.Chem import AllChem


def smiles_to_molecule(smiles):
    """
    Convert SMILES into an RDKit molecule
    and add explicit hydrogen atoms.
    """

    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("Please enter a valid SMILES string.")

    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError("Invalid SMILES. Check the molecular structure.")

    mol = Chem.AddHs(mol)

    return mol


def generate_3d_geometry(mol, random_seed=42):
    """
    Generate and optimize 3D molecular geometry
    using RDKit ETKDG and MMFF94 or UFF.
    """

    if mol is None:
        raise ValueError("Molecular structure is missing.")

    mol = Chem.Mol(mol)

    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed

    status = AllChem.EmbedMolecule(mol, params)

    if status != 0:
        raise RuntimeError("RDKit could not generate 3D geometry.")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        result = AllChem.MMFFOptimizeMolecule(
            mol,
            mmffVariant="MMFF94",
            maxIters=1000
        )
        method = "MMFF94"

    elif AllChem.UFFHasAllMoleculeParams(mol):
        result = AllChem.UFFOptimizeMolecule(
            mol,
            maxIters=1000
        )
        method = "UFF"

    else:
        raise ValueError(
            "Neither MMFF94 nor UFF parameters are available."
        )

    if mol.GetNumConformers() == 0:
        raise RuntimeError("3D coordinates were not generated.")

    return mol, method, result


def get_cartesian_coordinates(mol):
    """
    Extract Cartesian coordinates for Gaussian input.
    """

    if mol is None or mol.GetNumConformers() == 0:
        raise ValueError("A 3D molecular structure is required.")

    conformer = mol.GetConformer()

    coordinates = []

    for atom in mol.GetAtoms():

        position = conformer.GetAtomPosition(atom.GetIdx())

        symbol = atom.GetSymbol()

        x = position.x
        y = position.y
        z = position.z

        coordinates.append(
            f"{symbol:<3} {x:>15.8f} {y:>15.8f} {z:>15.8f}"
        )

    return "\n".join(coordinates)


def generate_molecule_from_smiles(smiles):
    """
    Complete molecular generation pipeline.
    SMILES -> RDKit molecule -> 3D geometry -> coordinates.
    """

    mol = smiles_to_molecule(smiles)

    mol, method, status = generate_3d_geometry(mol)

    coordinates = get_cartesian_coordinates(mol)

    return {
        "molecule": mol,
        "coordinates": coordinates,
        "optimization_method": method,
        "optimization_status": status,
        "total_atoms": mol.GetNumAtoms(),
        "heavy_atoms": mol.GetNumHeavyAtoms()
    }
