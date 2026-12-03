
# ==========================================
# NLO-GJF GENERATOR
# Computational Settings
# ==========================================

FUNCTIONALS = [
    "B3LYP",
    "PBE0",
    "M06-2X",
    "CAM-B3LYP",
    "wB97XD"
]

BASIS_SETS = [
    "6-31G(d)",
    "6-31+G(d,p)",
    "6-311G(d,p)",
    "6-311++G(d,p)",
    "def2-SVP",
    "def2-TZVP"
]

CALCULATION_OBJECTIVES = {
    "optimization": {
        "name": "Geometry Optimization",
        "keyword": "Opt",
        "optimize_first": False,
        "frequency_required": False,
        "no_symmetry": False
    },
    "single_point": {
        "name": "Single Point Energy",
        "keyword": "SP",
        "optimize_first": False,
        "frequency_required": False,
        "no_symmetry": False
    },
    "alpha": {
        "name": "Static Polarizability",
        "keyword": "Polar=Dipole",
        "optimize_first": True,
        "frequency_required": False,
        "no_symmetry": True
    },
    "beta": {
        "name": "Static First Hyperpolarizability",
        "keyword": "Polar",
        "optimize_first": True,
        "frequency_required": False,
        "no_symmetry": True
    },
    "beta_dynamic": {
        "name": "Dynamic First Hyperpolarizability",
        "keyword": "Polar=DCSHG",
        "optimize_first": True,
        "frequency_required": True,
        "no_symmetry": True
    },
    "gamma": {
        "name": "Static Second Hyperpolarizability",
        "keyword": "Polar=Gamma",
        "optimize_first": True,
        "frequency_required": False,
        "no_symmetry": True
    },
    "gamma_dynamic": {
        "name": "Dynamic Second Hyperpolarizability",
        "keyword": "Polar=(DCSHG,Cubic)",
        "optimize_first": True,
        "frequency_required": True,
        "no_symmetry": True
    }
}


def configure_calculation(objective, frequency=None):

    if objective not in CALCULATION_OBJECTIVES:
        raise ValueError("Unsupported calculation objective.")

    config = CALCULATION_OBJECTIVES[objective].copy()

    if config["frequency_required"]:
        if frequency is None or frequency <= 0:
            raise ValueError(
                "A positive frequency is required for this calculation."
            )

    config["frequency"] = frequency

    return config


def validate_settings(functional, basis_set, objective):

    if functional not in FUNCTIONALS:
        raise ValueError("Unsupported functional.")

    if basis_set not in BASIS_SETS:
        raise ValueError("Unsupported basis set.")

    if objective not in CALCULATION_OBJECTIVES:
        raise ValueError("Unsupported calculation objective.")

    return True
