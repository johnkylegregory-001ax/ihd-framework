from __future__ import annotations

import json
from pathlib import Path

from dataset_001 import EXPECTED_FILES, STARTING_FILES, ZENODO_RECORD_ID


PROJECT_ROOT = Path(__file__).resolve().parents[1]
PRIMARY_FILES_PATH = PROJECT_ROOT / "data" / "metadata" / "DATASET_001_PRIMARY_FILES.json"


EXPECTED_FILENAMES = [
    "Fig1a1_f(epsilon)-epsilon.xlsx",
    "Fig2b_epsilon-Ntotal.xlsx",
    "Fig2d_slope_experiment.txt",
    "Fig2d_slope_theory.txt",
    "Fig2e_tilde{epsilon}-N1D.xlsx",
    "Fig3a_XiT-Xigamma.xlsx",
    "Fig3b1_alpha-T.txt",
    "Fig3b2_alpha-T.txt",
    "Fig4a_P-T.xlsx",
    "Fig4b_C-T.txt",
    "FigS2b_nk.txt",
]


def test_dataset_001_is_zenodo_20482260():
    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)

    assert ZENODO_RECORD_ID == "20482260"
    assert manifest["dataset_id"] == "dataset_001"
    assert manifest["zenodo_record_id"] == "20482260"
    assert manifest["archive_filename"] == "origin_data.zip"


def test_dataset_001_primary_file_names_are_locked():
    registry_names = [entry["filename"] for entry in EXPECTED_FILES]

    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)
    manifest_names = [entry["filename"] for entry in manifest["files"]]

    assert registry_names == EXPECTED_FILENAMES
    assert manifest_names == EXPECTED_FILENAMES


def test_dataset_001_starting_files_are_occupation_and_eos():
    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)

    expected_starting_names = [
        "Fig1a1_f(epsilon)-epsilon.xlsx",
        "Fig2b_epsilon-Ntotal.xlsx",
    ]
    expected_observables = ["f(E)", "E/N"]

    assert [entry["filename"] for entry in STARTING_FILES] == expected_starting_names
    assert [entry["observable"] for entry in STARTING_FILES] == expected_observables
    assert [entry["filename"] for entry in manifest["starting_files"]] == expected_starting_names
    assert [entry["observable"] for entry in manifest["starting_files"]] == expected_observables
    assert "occupation law and equation of state" in manifest["starting_rule"]


def test_dataset_001_file_roles_match_manifest():
    registry = {entry["filename"]: entry for entry in EXPECTED_FILES}

    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)

    for entry in manifest["files"]:
        filename = entry["filename"]
        assert filename in registry
        assert registry[filename]["priority"] == entry["priority"]
        assert registry[filename]["notebook"] == entry["notebook"]

    assert registry["Fig1a1_f(epsilon)-epsilon.xlsx"]["notebook"] == "JWL_04"
    assert registry["Fig2b_epsilon-Ntotal.xlsx"]["notebook"] == "JWL_06"
    assert registry["FigS2b_nk.txt"]["notebook"] == "JWL_04"
    assert registry["FigS2b_nk.txt"]["priority"] == "supporting"
