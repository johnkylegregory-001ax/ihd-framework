"""Dataset 002 registry for the Zeng et al. fractional-Fermi-sea record."""

from __future__ import annotations


ZENODO_RECORD_ID = "18697242"
ZENODO_DOI = "10.5281/zenodo.18697242"
ZENODO_RECORD_URL = "https://zenodo.org/records/18697242"
DATASET_TITLE = "Realization of fractional Fermi seas"


EXPECTED_FILES = [
    {
        "filename": "figure3A_data.csv",
        "jewel_role": "Fractional-Fermi-sea momentum-distribution comparison data.",
        "notebook": "JWL_12",
        "priority": "cross_validation",
    },
    {
        "filename": "figure3B_data.csv",
        "jewel_role": "Independent fractional-Fermi-sea distribution panel.",
        "notebook": "JWL_12",
        "priority": "cross_validation",
    },
    {
        "filename": "figure3C_data.csv",
        "jewel_role": "Independent fractional-Fermi-sea distribution panel.",
        "notebook": "JWL_12",
        "priority": "cross_validation",
    },
    {
        "filename": "figure4A_data.csv",
        "jewel_role": "Auxiliary atom-number trajectory data.",
        "notebook": "JWL_12",
        "priority": "supporting",
    },
    {
        "filename": "figure4B_data.csv",
        "jewel_role": "Auxiliary scaled-energy comparison data.",
        "notebook": "JWL_12",
        "priority": "supporting",
    },
    {
        "filename": "lifetime_point_C_data.csv",
        "jewel_role": "Lifetime validation points.",
        "notebook": "JWL_12",
        "priority": "supporting",
    },
]


def expected_files_frame():
    """Return the Dataset 002 target manifest as a Pandas DataFrame."""

    import pandas as pd

    return pd.DataFrame(EXPECTED_FILES)

