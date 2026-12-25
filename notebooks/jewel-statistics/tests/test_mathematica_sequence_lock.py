from __future__ import annotations

import json
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
LOCK_PATH = PROJECT_ROOT / "data" / "metadata" / "JWL_MATHEMATICA_SEQUENCE_LOCK.json"


EXPECTED_NOTEBOOKS = [
    "JWL_M01_Definitions_and_Endpoint_Proofs.nb",
    "JWL_M02_Haldane_Wu_Corridor_Proofs.nb",
    "JWL_M03_Boundary_Limits_and_Series.nb",
    "JWL_M04_Blind_Occupation_Likelihood.nb",
    "JWL_M05_GEff_vs_T_Postfit_Comparison.nb",
    "JWL_M06_EOS_Symbolic_Consistency.nb",
    "JWL_M07_Pressure_and_Tan_Contact_Checks.nb",
    "JWL_M08_Jewel_Phase_Map_Checks.nb",
    "JWL_M09_Residual_Diagnostics.nb",
    "JWL_M10_Minimal_Dynamic_Accessibility_Test.nb",
    "JWL_M11_Hessian_and_Parameter_Degeneracy.nb",
    "JWL_M12_Jewel_Phase_Surface.nb",
    "JWL_M13_Residual_Analytic_Search.nb",
    "JWL_M14_Dynamic_Jewel_Accessibility.nb",
    "JWL_M15_Global_Closure_and_Falsifiers.nb",
]


def load_lock() -> dict:
    with LOCK_PATH.open() as handle:
        return json.load(handle)


def test_mathematica_sequence_files_exist_in_order():
    lock = load_lock()
    notebook_dir = PROJECT_ROOT / lock["notebook_directory"]

    assert lock["kernel_directory"] == "mathematica/Kernel"
    assert lock["execution_status"] == "M01-M04_ready_for_symbolic_run; M05-M15_stage_gated"
    assert [entry["filename"] for entry in lock["notebooks"]] == EXPECTED_NOTEBOOKS

    for filename in EXPECTED_NOTEBOOKS:
        notebook_path = notebook_dir / filename
        assert notebook_path.is_file()
        assert notebook_path.read_text().startswith("(* Content-type: application/vnd.wolfram.mathematica *)")


def test_mathematica_kernel_files_exist():
    kernel_dir = PROJECT_ROOT / "mathematica" / "Kernel"

    assert (kernel_dir / "JewelStatistics.wl").is_file()
    assert (kernel_dir / "JewelThermodynamics.wl").is_file()
    assert (kernel_dir / "JewelFitting.wl").is_file()
    assert (kernel_dir / "JewelUtilities.wl").is_file()


def test_tonight_parallel_tracks_are_locked():
    tracks = load_lock()["tonight_parallel_tracks"]

    assert tracks["pycharm"]["role"] == "numerically construct the corridor"
    assert tracks["pycharm"]["notebooks"] == [
        "JWL_01_Data_Ingest_and_Audit.ipynb",
        "JWL_02_BE_FD_Endpoint_Reproduction.ipynb",
        "JWL_03_Haldane_Wu_Recovery.ipynb",
    ]

    assert tracks["mathematica"]["role"] == "prove what happens at the boundaries"
    assert tracks["mathematica"]["notebooks"] == [
        "JWL_M01_Definitions_and_Endpoint_Proofs.nb",
        "JWL_M02_Haldane_Wu_Corridor_Proofs.nb",
        "JWL_M03_Boundary_Limits_and_Series.nb",
    ]


def test_mathematica_sequence_gates_are_locked():
    notebooks = {entry["id"]: entry for entry in load_lock()["notebooks"]}

    assert "Boundary recovery only" in notebooks["JWL_M01"]["gate"]
    assert "Interior corridor proof" in notebooks["JWL_M02"]["gate"]
    assert "does not authorize a dynamic law" in notebooks["JWL_M03"]["gate"]
    assert "identifiability" in notebooks["JWL_M11"]["gate"]
    assert "not by itself a dynamic Jewel law" in notebooks["JWL_M12"]["gate"]
    assert "No gratuitous extra parameters" in notebooks["JWL_M13"]["gate"]
    assert "defer final claims to JWL_M15" in notebooks["JWL_M14"]["gate"]
    assert "finish with falsifiers" in notebooks["JWL_M15"]["gate"]


def test_mathematica_notebooks_include_required_analytic_hooks():
    notebook_dir = PROJECT_ROOT / "mathematica" / "notebooks"

    m01 = (notebook_dir / "JWL_M01_Definitions_and_Endpoint_Proofs.nb").read_text()
    assert "EndpointProofs[]" in m01
    assert "BEProof" in m01
    assert "FDProof" in m01

    m02 = (notebook_dir / "JWL_M02_Haldane_Wu_Corridor_Proofs.nb").read_text()
    assert "monotoneCheck" in m02
    assert "boundCheck" in m02

    m03 = (notebook_dir / "JWL_M03_Boundary_Limits_and_Series.nb").read_text()
    assert "ImplicitDWdg" in m03
    assert "dndgImplicit" in m03

    m11 = (notebook_dir / "JWL_M11_Hessian_and_Parameter_Degeneracy.nb").read_text()
    assert "hessian = D[negLogLikelihood[T, mu, g], {theta, 2}]" in m11
    assert "ContourPlot" in m11

    m13 = (notebook_dir / "JWL_M13_Residual_Analytic_Search.nb").read_text()
    assert "gEffConstant" in m13
    assert "gEffLinearE" in m13
    assert "No gratuitous extra parameters" in m13

    m15 = (notebook_dir / "JWL_M15_Global_Closure_and_Falsifiers.nb").read_text()
    assert "gOccupation" in m15
    assert "gEOS" in m15
    assert "gP" in m15
    assert "gC" in m15
    assert "falsifiers" in m15
