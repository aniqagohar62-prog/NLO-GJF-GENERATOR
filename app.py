import streamlit as st
import pandas as pd
import re
import io
import zipfile
import py3Dmol
from stmol import showmol
from rdkit import Chem
from rdkit.Chem import Draw

from modules.settings import (
    FUNCTIONALS,
    BASIS_SETS,
    CALCULATION_OBJECTIVES,
    validate_settings
)

from modules.molecular_generator import (
    generate_molecule_from_smiles
)

from modules.gaussian_generator import (
    generate_gaussian_input
)


# ==================================================
# PAGE CONFIGURATION
# ==================================================

st.set_page_config(
    page_title="NLO-GJF Generator | Chemical Intelligence",
    page_icon="⚛️",
    layout="wide"
)


# ==================================================
# CUSTOM DESIGN AND COLORS
# ==================================================

st.markdown("""
<style>

.stApp {
    background-color: #F3F7FC;
    color: #142D4E;
}

[data-testid="stSidebar"] {
    background: linear-gradient(180deg, #123B59, #102B43);
}

[data-testid="stSidebar"] * {
    color: white !important;
}

.main-title {
    color: #123B59;
    font-size: 38px;
    font-weight: 800;
}

.section-title {
    color: #123B59;
    font-size: 25px;
    font-weight: 750;
}

.info-card {
    background-color: white;
    padding: 22px;
    border-radius: 13px;
    border-left: 5px solid #20B6AA;
    margin-bottom: 15px;
    box-shadow: 0 2px 10px rgba(20,45,78,0.06);
}

.small-note {
    color: #64748B;
    font-size: 13px;
}

.stButton > button {
    background-color: #159E9A;
    color: white;
    border-radius: 9px;
    border: none;
    font-weight: 600;
}

.stButton > button:hover {
    background-color: #117F7B;
    color: white;
}

.footer {
    text-align: center;
    color: #718096;
    padding: 20px;
    font-size: 13px;
}

</style>
""", unsafe_allow_html=True)


# ==================================================
# CONSTANTS
# ==================================================

OBJECTIVE_NAMES = {
    key: value["name"]
    for key, value in CALCULATION_OBJECTIVES.items()
}


EXAMPLE_MOLECULES = {
    "Benzene": "c1ccccc1",
    "Naphthalene": "c1ccc2ccccc2c1",
    "Pyridine": "c1ccncc1",
    "Aniline": "Nc1ccccc1",
    "Nitrobenzene": "O=[N+]([O-])c1ccccc1",
    "Biphenyl": "c1ccccc1-c2ccccc2",
    "Azobenzene": "c1ccc(N=Nc2ccccc2)cc1",
    "Diphenylamine": "c1ccc(Nc2ccccc2)cc1"
}


# ==================================================
# COMMON GAUSSIAN SETTINGS
# ==================================================

def gaussian_settings():

    col1, col2 = st.columns(2)

    with col1:
        functional = st.selectbox(
            "Exchange-Correlation Functional",
            FUNCTIONALS,
            index=FUNCTIONALS.index("CAM-B3LYP"),
            key="functional"
        )

    with col2:
        basis_set = st.selectbox(
            "Basis Set",
            BASIS_SETS,
            index=BASIS_SETS.index("6-31+G(d,p)"),
            key="basis"
        )

    objective = st.selectbox(
        "Calculation Objective",
        list(OBJECTIVE_NAMES.keys()),
        format_func=lambda x: OBJECTIVE_NAMES[x],
        key="objective"
    )

    frequency = None

    if CALCULATION_OBJECTIVES[objective]["frequency_required"]:

        frequency = st.number_input(
            "Frequency (Hartree)",
            min_value=0.00001,
            value=0.02389,
            step=0.001,
            format="%.5f",
            key="frequency"
        )

    col3, col4 = st.columns(2)

    with col3:
        memory = st.selectbox(
            "Gaussian Memory",
            ["2GB", "4GB", "8GB", "16GB", "32GB"],
            index=2,
            key="memory"
        )

    with col4:
        processors = st.selectbox(
            "Processors",
            [2, 4, 8, 12, 16],
            index=2,
            key="processors"
        )

    col5, col6 = st.columns(2)

    with col5:
        charge = st.number_input(
            "Molecular Charge",
            value=0,
            step=1,
            key="charge"
        )

    with col6:
        multiplicity = st.number_input(
            "Spin Multiplicity",
            min_value=1,
            value=1,
            step=1,
            key="multiplicity"
        )

    return {
        "functional": functional,
        "basis_set": basis_set,
        "objective": objective,
        "frequency": frequency,
        "memory": memory,
        "processors": processors,
        "charge": int(charge),
        "multiplicity": int(multiplicity)
    }


# ==================================================
# GAUSSIAN GENERATION HELPER
# ==================================================

def create_gjf(smiles, filename, settings, title):

    validate_settings(
        settings["functional"],
        settings["basis_set"],
        settings["objective"]
    )

    molecular_data = generate_molecule_from_smiles(smiles)

    output_file, content = generate_gaussian_input(
        coordinates=molecular_data["coordinates"],
        filename=filename,
        functional=settings["functional"],
        basis_set=settings["basis_set"],
        objective=settings["objective"],
        memory=settings["memory"],
        processors=settings["processors"],
        charge=settings["charge"],
        multiplicity=settings["multiplicity"],
        frequency=settings["frequency"],
        title=title
    )

    return molecular_data, output_file, content


# ==================================================
# SIDEBAR NAVIGATION
# ==================================================

with st.sidebar:

    st.markdown(
        "<h2 style='text-align:center;'>⚛ Chemical Intelligence</h2>",
        unsafe_allow_html=True
    )

    st.markdown(
        "<p style='text-align:center;'>NLO-GJF Generator</p>",
        unsafe_allow_html=True
    )

    st.divider()

    page = st.radio(
        "Navigation",
        [
            "🏠 Home",
            "🧬 Molecular Analysis",
            "📂 Batch GJF Generation",
            "🧪 Example Molecules",
            "📖 How to Use",
            "ℹ️ About",
            "✉️ Contact"
        ],
        label_visibility="collapsed"
    )

    st.divider()

    st.caption("Computational Chemistry")
    st.caption("Made by Aniqa")


# ==================================================
# INTERACTIVE 3D MOLECULAR VIEWER
# ==================================================

def display_3d_molecule(molecule, key="molecule_viewer"):

    st.markdown("### Interactive 3D Molecular Viewer")

    col1, col2 = st.columns(2)

    with col1:
        display_style = st.selectbox(
            "Molecular display style",
            ["Ball and Stick", "Stick", "Sphere"],
            key=f"{key}_style"
        )

    with col2:
        background = st.selectbox(
            "Viewer background",
            ["White", "Dark", "Light Blue"],
            key=f"{key}_background"
        )

    style_map = {
        "Ball and Stick": {
            "stick": {"radius": 0.15},
            "sphere": {"scale": 0.25}
        },
        "Stick": {
            "stick": {"radius": 0.22}
        },
        "Sphere": {
            "sphere": {"scale": 0.8}
        }
    }

    background_map = {
        "White": "white",
        "Dark": "#101827",
        "Light Blue": "#EAF3FA"
    }

    mol_block = Chem.MolToMolBlock(molecule)

    viewer = py3Dmol.view(
        width=850,
        height=520
    )

    viewer.addModel(mol_block, "sdf")

    viewer.setStyle(style_map[display_style])

    viewer.setBackgroundColor(
        background_map[background]
    )

    viewer.zoomTo()

    showmol(
        viewer,
        height=520,
        width=850
    )

    st.caption(
        "Use your mouse to rotate the molecule, scroll to zoom "
        "and drag to reposition the structure."
    )


# ==================================================
# HOME PAGE
# ==================================================


# ==================================================
# PROFESSIONAL HOME DASHBOARD
# ==================================================

if page == "🏠 Home":

    st.markdown("""
    <div style="
        background: linear-gradient(120deg,#123B59,#176B75);
        padding: 35px;
        border-radius: 18px;
        color: white;
        margin-bottom: 25px;
    ">
        <h1 style="color:white;font-size:38px;">
            ⚛ Chemical Intelligence
        </h1>
        <h3 style="color:#D8F3F0;font-weight:400;">
            NLO-GJF Generator
        </h3>
        <p style="font-size:16px;color:#E1EDF5;">
            A computational chemistry workspace for molecular
            structure generation and Gaussian input preparation.
        </p>
        <p style="color:#BDEAE5;font-size:13px;">
            Computational Chemistry | Cheminformatics | DFT | NLO
        </p>
    </div>
    """, unsafe_allow_html=True)

    st.markdown("## Research Workspace")

    st.write(
        "Generate molecular structures, configure computational "
        "methods and prepare Gaussian input files."
    )

    # Dashboard metrics
    col1, col2, col3 = st.columns(3)

    with col1:
        st.metric(
            "Available Functionals",
            len(FUNCTIONALS)
        )

    with col2:
        st.metric(
            "Available Basis Sets",
            len(BASIS_SETS)
        )

    with col3:
        st.metric(
            "Calculation Objectives",
            len(CALCULATION_OBJECTIVES)
        )

    st.divider()

    st.markdown("## Explore the Platform")

    col1, col2 = st.columns(2)

    with col1:

        st.markdown("""
        <div style="
            background:white;
            padding:23px;
            border-radius:13px;
            border-left:5px solid #18A6A0;
            min-height:155px;
        ">
            <h3 style="color:#123B59;">🧬 Molecular Analysis</h3>
            <p style="color:#52657A;">
                Enter SMILES, generate 3D molecular geometry
                and inspect structures interactively.
            </p>
        </div>
        """, unsafe_allow_html=True)

        st.markdown("""
        <div style="
            background:white;
            padding:23px;
            border-radius:13px;
            border-left:5px solid #3978B9;
            min-height:155px;
        ">
            <h3 style="color:#123B59;">📂 Batch Generation</h3>
            <p style="color:#52657A;">
                Upload CSV or Excel files and generate
                multiple Gaussian input files.
            </p>
        </div>
        """, unsafe_allow_html=True)

    with col2:

        st.markdown("""
        <div style="
            background:white;
            padding:23px;
            border-radius:13px;
            border-left:5px solid #9164C7;
            min-height:155px;
        ">
            <h3 style="color:#123B59;">⚗ DFT Configuration</h3>
            <p style="color:#52657A;">
                Select functionals, basis sets, calculation
                objectives and computational resources.
            </p>
        </div>
        """, unsafe_allow_html=True)

        st.markdown("""
        <div style="
            background:white;
            padding:23px;
            border-radius:13px;
            border-left:5px solid #D49A3D;
            min-height:155px;
        ">
            <h3 style="color:#123B59;">📄 Gaussian Outputs</h3>
            <p style="color:#52657A;">
                Preview, organize and download Gaussian
                input files individually or in ZIP archives.
            </p>
        </div>
        """, unsafe_allow_html=True)

    st.divider()

    st.markdown("## Supported Research Areas")

    st.write(
        "Computational Chemistry  •  Cheminformatics  •  "
        "Density Functional Theory  •  Nonlinear Optics  •  "
        "Molecular Design  •  Molecular Machine Learning"
    )

    st.divider()

    st.markdown("""
    <div style="text-align:center;padding:15px;">
        <h4 style="color:#123B59;">Developed by Aniqa Gohar</h4>
        <p style="color:#718096;">
            Computational Chemistry Research Platform
        </p>
    </div>
    """, unsafe_allow_html=True)

# ==================================================
# MOLECULAR ANALYSIS
# ==================================================

elif page == "🧬 Molecular Analysis":

    st.markdown(
        '<div class="main-title">🧬 Molecular Analysis</div>',
        unsafe_allow_html=True
    )

    st.write(
        "Enter a molecular SMILES to generate its 3D structure "
        "and prepare a Gaussian input file."
    )

    st.divider()

    st.markdown("### 1. Molecular Input")

    smiles = st.text_input(
        "Enter molecular SMILES",
        placeholder="Example: c1ccccc1",
        key="individual_smiles"
    )

    col1, col2 = st.columns(2)

    with col1:
        filename = st.text_input(
            "Output filename",
            value="molecule_001",
            key="individual_filename"
        )

    with col2:
        title = st.text_input(
            "Gaussian job title",
            value="NLO Molecular Calculation",
            key="individual_title"
        )

    st.divider()

    st.markdown("### 2. Computational Settings")

    settings = gaussian_settings()

    st.divider()

    if st.button(
        "Generate Gaussian Input File",
        type="primary",
        use_container_width=True
    ):

        if not smiles.strip():
            st.warning("Please enter a molecular SMILES.")

        elif not filename.strip():
            st.warning("Please enter an output filename.")

        else:
            try:
                with st.spinner("Generating molecular structure and Gaussian input..."):

                    molecular_data, output_file, content = create_gjf(
                        smiles=smiles.strip(),
                        filename=filename.strip(),
                        settings=settings,
                        title=title
                    )

                st.session_state["individual_molecular_data"] = molecular_data
                st.session_state["individual_gjf_content"] = content
                st.session_state["individual_gjf_filename"] = output_file

                st.success("Molecular structure and Gaussian input generated successfully!")

            except Exception as error:
                st.error(f"Generation failed: {error}")

    if "individual_molecular_data" in st.session_state:

        molecular_data = st.session_state["individual_molecular_data"]
        content = st.session_state["individual_gjf_content"]
        output_file = st.session_state["individual_gjf_filename"]

        st.divider()

        st.markdown("### 3. Molecular Information")

        col1, col2, col3 = st.columns(3)

        with col1:
            st.metric("Total Atoms", molecular_data["total_atoms"])

        with col2:
            st.metric("Heavy Atoms", molecular_data["heavy_atoms"])

        with col3:
            st.metric(
                "Optimization Method",
                molecular_data["optimization_method"]
            )

        st.divider()

        st.markdown("### 4. Interactive 3D Molecular Structure")

        display_3d_molecule(
            molecular_data["molecule"],
            key="individual_molecule"
        )

        st.divider()

        st.markdown("### 5. Gaussian Input Preview")

        st.code(content, language="text")

        st.download_button(
            "⬇ Download Gaussian Input File",
            data=content,
            file_name=str(output_file.name),
            mime="text/plain",
            type="primary",
            use_container_width=True
        )

# ==================================================
# BATCH GJF GENERATION
# ==================================================

elif page == "📂 Batch GJF Generation":

    st.markdown(
        '<div class="main-title">📂 Batch GJF Generation</div>',
        unsafe_allow_html=True
    )

    st.write(
        "Upload a CSV or Excel file containing a list of molecular SMILES. "
        "The application will generate a separate Gaussian input file "
        "for every valid molecule."
    )

    st.info(
        "Your spreadsheet should contain a column with molecular SMILES. "
        "Other columns, such as molecule names or IDs, can also be included."
    )

    uploaded_file = st.file_uploader(
        "Upload CSV or Excel file",
        type=["csv", "xlsx", "xls"]
    )

    if uploaded_file is not None:

        try:

            if uploaded_file.name.lower().endswith(".csv"):
                dataframe = pd.read_csv(uploaded_file)

            else:
                dataframe = pd.read_excel(uploaded_file)

            if dataframe.empty:
                raise ValueError("The uploaded spreadsheet is empty.")

            st.success("File uploaded successfully!")

            st.markdown("### Spreadsheet Preview")

            st.dataframe(
                dataframe.head(10),
                use_container_width=True
            )

            columns = list(dataframe.columns)

            default_index = next(
                (
                    i for i, column in enumerate(columns)
                    if str(column).strip().lower() in
                    ["smiles", "smi", "canonical_smiles"]
                ),
                0
            )

            smiles_column = st.selectbox(
                "Select the column containing SMILES",
                columns,
                index=default_index
            )

            name_column_options = ["Automatic numbering"] + columns

            name_column = st.selectbox(
                "Select molecule name/ID column (optional)",
                name_column_options
            )

            st.divider()

            st.markdown("### Batch Computational Settings")

            batch_settings = gaussian_settings()

            batch_title = st.text_input(
                "Gaussian job title",
                value="Batch NLO Molecular Calculation",
                key="batch_title"
            )

            if st.button(
                "Generate All Gaussian Input Files",
                type="primary"
            ):

                valid_files = []
                failed_rows = []

                total_rows = len(dataframe)

                progress = st.progress(0)

                status_text = st.empty()

                for index, row in dataframe.iterrows():

                    smiles_value = row[smiles_column]

                    if pd.isna(smiles_value) or not str(smiles_value).strip():

                        failed_rows.append({
                            "Row": index + 1,
                            "SMILES": "",
                            "Error": "Empty SMILES"
                        })

                        progress.progress(
                            min((index + 1) / total_rows, 1.0)
                        )

                        continue

                    if name_column == "Automatic numbering":

                        molecule_name = f"molecule_{index + 1}"

                    else:

                        raw_name = row[name_column]

                        if pd.isna(raw_name) or not str(raw_name).strip():
                            molecule_name = f"molecule_{index + 1}"
                        else:
                            molecule_name = str(raw_name)

                    safe_name = re.sub(
                        r"[^A-Za-z0-9_-]",
                        "_",
                        molecule_name
                    )

                    filename = f"{index + 1:04d}_{safe_name}"

                    status_text.write(
                        f"Processing molecule {index + 1} of {total_rows}..."
                    )

                    try:

                        _, output_file, content = create_gjf(
                            str(smiles_value).strip(),
                            filename,
                            batch_settings,
                            f"{batch_title} - {molecule_name}"
                        )

                        valid_files.append({
                            "filename": f"{filename}.gjf",
                            "content": content,
                            "smiles": str(smiles_value)
                        })

                    except Exception as error:

                        failed_rows.append({
                            "Row": index + 1,
                            "SMILES": str(smiles_value),
                            "Error": str(error)
                        })

                    progress.progress(
                        min((index + 1) / total_rows, 1.0)
                    )

                status_text.success("Batch processing completed!")

                st.session_state["batch_valid_files"] = valid_files
                st.session_state["batch_failed_rows"] = failed_rows

            # Display results after processing

            if "batch_valid_files" in st.session_state:

                valid_files = st.session_state["batch_valid_files"]
                failed_rows = st.session_state["batch_failed_rows"]

                st.divider()

                st.markdown("### Batch Generation Results")

                col1, col2 = st.columns(2)

                col1.metric("Successfully generated", len(valid_files))
                col2.metric("Failed molecules", len(failed_rows))

                if valid_files:

                    zip_buffer = io.BytesIO()

                    with zipfile.ZipFile(
                        zip_buffer,
                        "w",
                        zipfile.ZIP_DEFLATED
                    ) as zip_file:

                        for item in valid_files:

                            zip_file.writestr(
                                item["filename"],
                                item["content"]
                            )

                    st.download_button(
                        "⬇ Download All GJF Files (ZIP)",
                        data=zip_buffer.getvalue(),
                        file_name="NLO_GJF_Batch_Files.zip",
                        mime="application/zip",
                        type="primary"
                    )

                    st.write("Generated files:")

                    st.dataframe(
                        pd.DataFrame([
                            {
                                "Filename": item["filename"],
                                "SMILES": item["smiles"]
                            }
                            for item in valid_files
                        ]),
                        use_container_width=True
                    )

                if failed_rows:

                    st.warning(
                        "Some molecules could not be processed."
                    )

                    st.dataframe(
                        pd.DataFrame(failed_rows),
                        use_container_width=True
                    )

        except Exception as error:

            st.error(f"Could not read the uploaded file: {error}")


# ==================================================
# EXAMPLE MOLECULES
# ==================================================

elif page == "🧪 Example Molecules":

    st.markdown(
        '<div class="main-title">🧪 Example Molecules</div>',
        unsafe_allow_html=True
    )

    st.write(
        "Explore example molecular structures and use their SMILES "
        "in the Molecular Analysis section."
    )

    st.divider()

    for name, smiles in EXAMPLE_MOLECULES.items():

        with st.expander(f"🧬 {name}"):

            st.markdown("**Molecular SMILES**")

            st.code(smiles, language="text")

            try:

                mol = Chem.MolFromSmiles(smiles)

                if mol is not None:

                    mol_3d = generate_molecule_from_smiles(smiles)

                    st.markdown("**3D Molecular Structure**")

                    display_3d_molecule(
                        mol_3d["molecule"],
                        key=f"example_{name}"
                    )

                    st.success(
                        f"{name} structure generated successfully."
                    )

                else:

                    st.warning("Invalid SMILES structure.")

            except Exception as error:

                st.warning(
                    f"Structure visualization unavailable: {error}"
                )

    st.divider()

    st.caption(
        "Molecular structures are generated using RDKit."
    )

# ==================================================
# HOW TO USE
# ==================================================

elif page == "📖 How to Use":

    st.markdown(
        '<div class="main-title">📖 How to Use</div>',
        unsafe_allow_html=True
    )

    st.markdown("### Individual Molecular Analysis")

    st.write("""
    1. Open Molecular Analysis.
    2. Enter a valid molecular SMILES.
    3. Select the functional and basis set.
    4. Select the calculation objective.
    5. Set Gaussian memory and processors.
    6. Enter charge and multiplicity.
    7. Click Generate Gaussian Input File.
    8. Preview and download the generated GJF file.
    """)

    st.divider()

    st.markdown("### Batch GJF Generation")

    st.write("""
    1. Prepare a CSV or Excel file containing a SMILES column.
    2. Open Batch GJF Generation.
    3. Upload your spreadsheet.
    4. Select the SMILES column.
    5. Optionally select a molecule name or ID column.
    6. Select your computational settings.
    7. Click Generate All Gaussian Input Files.
    8. Download the generated GJF files together in a ZIP archive.
    """)

    st.divider()

    st.markdown("### Spreadsheet Format Example")

    example_df = pd.DataFrame({
        "Molecule_ID": ["MOL_001", "MOL_002", "MOL_003"],
        "SMILES": [
            "c1ccccc1",
            "c1ccc(N)cc1",
            "c1ccc2ccccc2c1"
        ]
    })

    st.dataframe(example_df, use_container_width=True)

    st.caption(
        "The SMILES column is required. Molecule IDs are optional."
    )


# ==================================================
# ABOUT PAGE
# ==================================================

elif page == "ℹ️ About":

    st.markdown(
        '<div class="main-title">ℹ️ About Chemical Intelligence</div>',
        unsafe_allow_html=True
    )

    st.write(
        "**Chemical Intelligence** is a cheminformatics platform "
        "designed for molecular structure processing and Gaussian "
        "input generation."
    )

    st.write(
        "The platform uses RDKit to process molecular structures "
        "represented as SMILES and generate initial 3D geometries."
    )

    st.write(
        "It is designed as a practical demonstration of the "
        "intersection between:"
    )

    st.markdown("""
    - Computational Chemistry
    - Cheminformatics
    - Molecular Machine Learning
    - Nonlinear Optical Materials
    - Density Functional Theory
    - Molecular Design
    """)

    st.divider()

    st.markdown("### Main Capabilities")

    st.write("""
    - SMILES-based molecular input
    - 3D molecular geometry generation
    - Customizable Gaussian computational settings
    - Individual Gaussian input generation
    - Batch CSV and Excel processing
    - ZIP download of multiple GJF files
    """)


# ==================================================
# CONTACT PAGE
# ==================================================

elif page == "✉️ Contact":

    st.markdown(
        '<div class="main-title">✉️ Let’s Connect</div>',
        unsafe_allow_html=True
    )

    st.write(
        "Interested in computational chemistry, cheminformatics, "
        "molecular machine learning, or research collaboration?"
    )

    col1, col2 = st.columns(2)

    with col1:

        st.markdown("### 📧 Email")

        st.markdown(
            "[researchwithaniqa@gmail.com](mailto:researchwithaniqa@gmail.com)"
        )

        st.link_button(
            "✉️ Send me an email",
            "mailto:researchwithaniqa@gmail.com",
            use_container_width=True
        )

        st.markdown("### 🐙 GitHub")

        st.write(
            "Explore my computational chemistry and programming projects."
        )

        st.link_button(
            "Visit GitHub",
            "https://github.com/aniqagohar62-prog",
            use_container_width=True
        )

    with col2:

        st.markdown("### 🧪 Research")

        st.write(
            "Computational Chemistry • Cheminformatics • "
            "Molecular Machine Learning"
        )

        st.markdown("### 📸 Instagram")

        st.write(
            "Follow @researchwith_aniqa for research and scientific content."
        )

        st.link_button(
            "Visit Instagram",
            "https://www.instagram.com/researchwith_aniqa/",
            use_container_width=True
        )


# ==================================================
# FOOTER AND WATERMARK
# ==================================================

st.markdown(
    """
    <div class="footer">
        <hr>
        <b>Made by Aniqa</b><br>
        Computational Chemistry | Cheminformatics | Molecular Design<br>
        NLO-GJF Generator
    </div>
    """,
    unsafe_allow_html=True
)
