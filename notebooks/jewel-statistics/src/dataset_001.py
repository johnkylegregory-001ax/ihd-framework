"""Dataset 001 registry for the Wei et al. Zenodo archive."""

from __future__ import annotations


ZENODO_RECORD_ID = "20482260"
ZENODO_DOI = "10.5281/zenodo.20482260"
ZENODO_RECORD_URL = "https://zenodo.org/records/20482260"
ZENODO_ARCHIVE_FILENAME = "origin_data.zip"
DATASET_TITLE = "Observation of anyonic thermodynamics and generalized Pauli principle"


STARTING_FILES = [
    {
        "filename": "Fig1a1_f(epsilon)-epsilon.xlsx",
        "observable": "f(E)",
        "jewel_role": "First occupation-law contact with experiment.",
        "notebook": "JWL_04",
    },
    {
        "filename": "Fig2b_epsilon-Ntotal.xlsx",
        "observable": "E/N",
        "jewel_role": "First equation-of-state contact with experiment.",
        "notebook": "JWL_06",
    },
]


EXPECTED_FILES = [
    {
        "filename": "Fig1a1_f(epsilon)-epsilon.xlsx",
        "jewel_role": "Direct occupation f(epsilon); the most fundamental test of the distribution itself.",
        "notebook": "JWL_04",
        "priority": "primary",
    },
    {
        "filename": "Fig2b_epsilon-Ntotal.xlsx",
        "jewel_role": "Experimental equation of state.",
        "notebook": "JWL_06",
        "priority": "primary",
    },
    {
        "filename": "Fig2d_slope_experiment.txt",
        "jewel_role": "Experimental statistic-sensitive slope.",
        "notebook": "JWL_04",
        "priority": "primary",
    },
    {
        "filename": "Fig2d_slope_theory.txt",
        "jewel_role": "Their comparison model.",
        "notebook": "JWL_04",
        "priority": "comparison",
    },
    {
        "filename": "Fig2e_tilde{epsilon}-N1D.xlsx",
        "jewel_role": "Detailed energy/particle curves through the crossover.",
        "notebook": "JWL_06",
        "priority": "primary",
    },
    {
        "filename": "Fig3a_XiT-Xigamma.xlsx",
        "jewel_role": "Statistical phase space: temperature x interaction.",
        "notebook": "JWL_08",
        "priority": "primary",
    },
    {
        "filename": "Fig3b1_alpha-T.txt",
        "jewel_role": "Extracted exclusion parameter versus temperature.",
        "notebook": "JWL_05",
        "priority": "validation",
    },
    {
        "filename": "Fig3b2_alpha-T.txt",
        "jewel_role": "Independent second experimental trajectory.",
        "notebook": "JWL_05",
        "priority": "validation",
    },
    {
        "filename": "Fig4a_P-T.xlsx",
        "jewel_role": "Pressure; independent thermodynamic validation.",
        "notebook": "JWL_07",
        "priority": "primary",
    },
    {
        "filename": "Fig4b_C-T.txt",
        "jewel_role": "Tan contact; another independent validation.",
        "notebook": "JWL_07",
        "priority": "primary",
    },
    {
        "filename": "FigS2b_nk.txt",
        "jewel_role": "Dataset 001 momentum distribution n(k).",
        "notebook": "JWL_04",
        "priority": "supporting",
    },
]


def expected_files_frame():
    """Return the Dataset 001 target manifest as a Pandas DataFrame."""

    import pandas as pd

    return pd.DataFrame(EXPECTED_FILES)
