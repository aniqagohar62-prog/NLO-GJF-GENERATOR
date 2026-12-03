
# ==========================================
# NLO-GJF GENERATOR
# Gaussian Input File Generator
# ==========================================

from pathlib import Path
import re

from modules.settings import configure_calculation


# ------------------------------------------
# OUTPUT DIRECTORY
# ------------------------------------------

PROJECT_DIR = Path(__file__).resolve().parent.parent

OUTPUT_DIR = PROJECT_DIR / "generated-files"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------
# RESOURCE SETTINGS
# ------------------------------------------

def validate_resources(memory, processors):

    if not re.fullmatch(r"\d+(?:MB|GB)", memory.upper()):
        raise ValueError("Memory must look like 1200MB or 8GB.")

    if not isinstance(processors, int) or processors < 1:
        raise ValueError("Processors must be a positive integer.")


# ------------------------------------------
# GENERATE GAUSSIAN INPUT
# ------------------------------------------

def generate_gaussian_input(
    coordinates,
    filename,
    functional,
    basis_set,
    objective,
    memory="8GB",
    processors=8,
    charge=0,
    multiplicity=1,
    frequency=None,
    title="NLO Molecular Calculation"
):

    # Validate computational resources
    validate_resources(memory, processors)

    # Validate output filename
    filename = filename.strip()

    if not filename:
        raise ValueError("Please provide an output filename.")

    filename = re.sub(r"[^A-Za-z0-9_-]", "_", filename)

    # Validate charge and multiplicity
    if not isinstance(charge, int):
        raise ValueError("Charge must be an integer.")

    if not isinstance(multiplicity, int) or multiplicity < 1:
        raise ValueError("Multiplicity must be a positive integer.")

    # Validate coordinates
    if not coordinates or not coordinates.strip():
        raise ValueError("Molecular coordinates are missing.")

    # Get calculation configuration
    config = configure_calculation(
        objective=objective,
        frequency=frequency
    )

    # Shared Gaussian resources
    checkpoint = f"{filename}.chk"

    resources = (
        f"%nprocshared={processors}\n"
        f"%mem={memory}\n"
        f"%chk={checkpoint}\n"
    )

    symmetry = " NoSymm" if config["no_symmetry"] else ""

    # --------------------------------------
    # CASE 1: OPTIMIZATION OR SINGLE POINT
    # --------------------------------------

    if not config["optimize_first"]:

        route = (
            f"#p {functional}/{basis_set} "
            f"{config['keyword']}{symmetry}"
        )

        content = (
            f"{resources}"
            f"{route}\n\n"
            f"{title}\n\n"
            f"{charge} {multiplicity}\n"
            f"{coordinates}\n"
        )

    # --------------------------------------
    # CASE 2: NLO CALCULATION WITH LINK1
    # --------------------------------------

    else:

        # First job: Geometry optimization
        job1 = (
            f"{resources}"
            f"#p {functional}/{basis_set} Opt{symmetry}\n\n"
            f"{title} - Geometry Optimization\n\n"
            f"{charge} {multiplicity}\n"
            f"{coordinates}\n"
        )

        # Second job: NLO response calculation
        job2 = (
            "--Link1--\n"
            f"{resources}"
            f"#p {functional}/{basis_set} "
            f"Geom=Check Guess=Read "
            f"{config['keyword']}{symmetry}\n\n"
            f"{title} - {config['name']}\n\n"
            f"{charge} {multiplicity}\n"
        )

        # Add frequency for dynamic calculations
        if config["frequency_required"]:
            job2 += f"\n{frequency:.8f}\n"

        content = job1 + "\n" + job2

    # --------------------------------------
    # SAVE GJF FILE
    # --------------------------------------

    output_file = OUTPUT_DIR / f"{filename}.gjf"

    output_file.write_text(
        content,
        encoding="utf-8"
    )

    return output_file, content
