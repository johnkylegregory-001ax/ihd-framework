from __future__ import annotations

import json
from pathlib import Path

from dataset_002 import EXPECTED_FILES, ZENODO_RECORD_ID


PROJECT_ROOT = Path(__file__).resolve().parents[1]
PRIMARY_FILES_PATH = PROJECT_ROOT / "data" / "metadata" / "DATASET_002_PRIMARY_FILES.json"


EXPECTED_FILENAMES = [
    "figure3A_data.csv",
    "figure3B_data.csv",
    "figure3C_data.csv",
    "figure4A_data.csv",
    "figure4B_data.csv",
    "lifetime_point_C_data.csv",
]


EXPECTED_MD5 = {
    "figure3A_data.csv": "068240a2069550d96d0d302c40cab666",
    "figure3B_data.csv": "2319b4d9cf9114466addc103525cd92d",
    "figure3C_data.csv": "b98af0284338f88a4fb39e8ea82972b4",
    "figure4A_data.csv": "7b94f56a3a670d5fad18d60e83d5266c",
    "figure4B_data.csv": "89a4102951de4454e4842853dca2eba3",
    "lifetime_point_C_data.csv": "ad21dc0bf4a68771ec5fed01f3082d2d",
}


def test_dataset_002_is_zenodo_18697242():
    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)

    assert ZENODO_RECORD_ID == "18697242"
    assert manifest["dataset_id"] == "dataset_002"
    assert manifest["zenodo_record_id"] == "18697242"
    assert manifest["doi"] == "10.5281/zenodo.18697242"


def test_dataset_002_primary_file_names_are_locked():
    registry_names = [entry["filename"] for entry in EXPECTED_FILES]

    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)
    manifest_names = [entry["filename"] for entry in manifest["files"]]

    assert registry_names == EXPECTED_FILENAMES
    assert manifest_names == EXPECTED_FILENAMES


def test_dataset_002_file_roles_match_manifest():
    registry = {entry["filename"]: entry for entry in EXPECTED_FILES}

    with PRIMARY_FILES_PATH.open() as handle:
        manifest = json.load(handle)

    assert "Do not recalibrate Jewel on Dataset 002" in manifest["cross_validation_rule"]
    for entry in manifest["files"]:
        filename = entry["filename"]
        assert filename in registry
        assert registry[filename]["priority"] == entry["priority"]
        assert registry[filename]["notebook"] == entry["notebook"] == "JWL_12"
        assert entry["md5"] == EXPECTED_MD5[filename]
