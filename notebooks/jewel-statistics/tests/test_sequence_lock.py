from __future__ import annotations

import json
import re

import pytest
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
LOCK_PATH = PROJECT_ROOT / "data" / "metadata" / "JWL_SEQUENCE_LOCK.json"


def load_lock() -> dict:
    with LOCK_PATH.open() as handle:
        return json.load(handle)


def test_locked_project_layout_exists():
    lock = load_lock()

    for relative_dir in lock["layout"]["required_directories"]:
        path = PROJECT_ROOT / relative_dir
        assert path.is_dir(), f"Missing required directory: {relative_dir}"

    for relative_file in lock["layout"]["required_files"]:
        path = PROJECT_ROOT / relative_file
        assert path.is_file(), f"Missing required file: {relative_file}"


def test_notebook_sequence_is_complete_and_ordered():
    lock = load_lock()
    notebooks = lock["notebooks"]

    assert len(notebooks) == 13
    assert [entry["id"] for entry in notebooks] == [f"JWL_{index:02d}" for index in range(1, 14)]

    notebook_dir = PROJECT_ROOT / "notebooks"
    expected_filenames = [entry["filename"] for entry in notebooks]

    # The 13-entry backbone is locked. Branch notebooks -- JWL_04A, JWL_04B,
    # JWL_04C -- hang off a backbone stage and are validated separately below,
    # so the backbone assertion compares only unsuffixed files.
    observed = sorted(path.name for path in notebook_dir.glob("JWL_*.ipynb"))
    backbone = [n for n in observed if re.match(r"^JWL_\d{2}_", n)]
    branches = [n for n in observed if re.match(r"^JWL_\d{2}[A-Z]_", n)]

    assert backbone == expected_filenames
    assert sorted(backbone + branches) == observed, (
        f"notebooks/ holds a file matching neither the backbone nor the branch "
        f"pattern: {sorted(set(observed) - set(backbone) - set(branches))}")
    for entry in notebooks:
        assert re.match(r"^JWL_\d{2}_", entry["filename"])
        assert (notebook_dir / entry["filename"]).is_file()


def test_branch_notebooks_attach_to_a_locked_backbone_stage():
    """A branch notebook may only suffix a stage the lock actually defines."""
    lock = load_lock()
    locked_ids = {entry["id"] for entry in lock["notebooks"]}
    notebook_dir = PROJECT_ROOT / "notebooks"

    for path in sorted(notebook_dir.glob("JWL_*.ipynb")):
        match = re.match(r"^(JWL_\d{2})([A-Z])_", path.name)
        if match is None:
            continue
        assert match.group(1) in locked_ids, (
            f"{path.name} branches off {match.group(1)}, which is not a locked stage")


def test_core_sequence_boundaries_are_locked():
    notebooks = {entry["id"]: entry for entry in load_lock()["notebooks"]}

    assert "physics fitting" in notebooks["JWL_01"]["forbidden_operations"]
    assert "experimental fitting" in notebooks["JWL_02"]["forbidden_operations"]
    assert "new-physics claims" in notebooks["JWL_03"]["forbidden_operations"]
    assert "preloading authors' published g values" in notebooks["JWL_04"]["forbidden_operations"]
    assert "using published alpha(T) before JWL_04 blind outputs exist" in notebooks["JWL_05"]["forbidden_operations"]
    assert "dynamic model work before JWL_09 residual evidence" in notebooks["JWL_10"]["forbidden_operations"]
    assert "recalibrating Jewel on Dataset 002 before transfer scoring" in notebooks["JWL_12"]["forbidden_operations"]
    assert "claiming discovery without falsifiers" in notebooks["JWL_13"]["forbidden_operations"]


def test_transfer_and_discovery_rules_are_global():
    rules = "\n".join(load_lock()["global_rules"])

    assert "Dataset 002 is held out for cross-validation" in rules
    assert "Dataset 001 experimental contact begins with Fig2b_epsilon-Ntotal.xlsx" in rules
    assert "Fig1a1_f(epsilon)-epsilon.xlsx contains theory curves only" in rules
    assert "A Gate 4 fit target must carry experimental points with a stated uncertainty" in rules
    assert "Dynamic Jewel accessibility models begin only after residual structure" in rules
    assert "Jewel discovery claims require evidence beyond constant-g Haldane-Wu recovery" in rules


def test_two_stage_program_is_locked():
    stages = load_lock()["two_stage_program"]

    assert [stage["dataset_id"] for stage in stages] == ["dataset_001", "dataset_002"]
    assert stages[0]["name"] == "Wei et al."
    assert stages[0]["role"] == "Thermodynamic Jewel test"
    assert stages[0]["observables"] == ["f(E)", "E/N", "P", "C", "alpha(T)"]
    contacts = {entry["filename"]: entry for entry in stages[0]["first_contact_files"]}
    assert set(contacts) == {
        "Fig2b_epsilon-Ntotal.xlsx",
        "Fig2d_slope_experiment.txt",
        "Fig1a1_f(epsilon)-epsilon.xlsx",
        "Fig1b1_epsilontotal-N1D.txt",
    }

    # Fig1b1 holds BE and FD theory curves only -- no anyonic row, no alpha --
    # so it is blind-safe, and it is what validated the JWL_M06 equation of state.
    assert contacts["Fig1b1_epsilontotal-N1D.txt"]["status"] == "theory_fixture"
    assert contacts["Fig1b1_epsilontotal-N1D.txt"]["notebook"] == "JWL_M06"

    # Amended 2026-09-04. A Gate 4 target must be experimental. Fig1a1 holds four
    # generated theory curves and is a solver fixture; fitting Haldane-Wu to it
    # returns the alpha printed in the row label, so it can never be evidence.
    assert contacts["Fig2b_epsilon-Ntotal.xlsx"]["status"] == "experimental"
    assert contacts["Fig2b_epsilon-Ntotal.xlsx"]["notebook"] == "JWL_04"
    assert contacts["Fig2d_slope_experiment.txt"]["status"] == "experimental"
    assert contacts["Fig1a1_f(epsilon)-epsilon.xlsx"]["status"] == "theory_fixture"
    assert contacts["Fig1a1_f(epsilon)-epsilon.xlsx"]["notebook"] == "JWL_03"

    for entry in stages[0]["first_contact_files"]:
        if entry["notebook"] == "JWL_04":
            assert entry["status"] == "experimental", entry["filename"]
    assert stages[1]["name"] == "Zeng et al."
    assert stages[1]["role"] == "Microscopic/distribution Jewel test"
    assert stages[1]["observables"] == ["n(k)", "G1(x)", "fractional occupancy", "Friedel oscillations"]


@pytest.mark.parametrize(
    "stem",
    [
        "GATE4_PREREGISTRATION",
        "GATE4_PREREGISTRATION_rev1",
        "GATE4_PREREGISTRATION_rev2",
        "GATE4_PREREGISTRATION_rev3",
        "GATE4_PREREGISTRATION_rev4",
    ],
)
def test_gate4_preregistration_is_frozen_and_unmodified(stem):
    """Every Gate 4 specification must be hashed before JWL_04 runs and must not
    move afterwards. Superseded revisions are retained, not edited: a mismatch on
    either means a specification moved and the Gate 4 result is not blind."""
    import hashlib

    doc = PROJECT_ROOT / f"{stem}.md"
    digest_file = PROJECT_ROOT / f"{stem}.sha256"
    assert doc.is_file(), f"{stem}.md is missing"
    assert digest_file.is_file(), f"{stem}.md is not hashed"

    expected = digest_file.read_text().split()[0]
    observed = hashlib.sha256(doc.read_bytes()).hexdigest()
    assert observed == expected, f"{stem}.md changed after freezing"


REV1_HASH = "72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca"
REV2_HASH = "cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0"
REV3_HASH = "cba56e7c1598755d43fb58c26211a560406d693b1bf790d4e415b0ca70a143a3"
REV4_HASH = "fb2124ee45c1aaa9871067ce5441baa550425283103deb16517938755d315ada"


def test_superseded_preregistrations_are_retained_and_distinct():
    """Each revision supersedes its predecessor as a NEW document, never as an
    edit. Three documents, three hashes, one history."""
    import hashlib

    digests = {
        stem: hashlib.sha256((PROJECT_ROOT / f"{stem}.md").read_bytes()).hexdigest()
        for stem in (
            "GATE4_PREREGISTRATION",
            "GATE4_PREREGISTRATION_rev1",
            "GATE4_PREREGISTRATION_rev2",
            "GATE4_PREREGISTRATION_rev3",
            "GATE4_PREREGISTRATION_rev4",
        )
    }
    assert len(set(digests.values())) == 5, f"revisions are not distinct: {digests}"
    assert digests["GATE4_PREREGISTRATION_rev1"] == REV1_HASH
    assert digests["GATE4_PREREGISTRATION_rev2"] == REV2_HASH
    assert digests["GATE4_PREREGISTRATION_rev3"] == REV3_HASH
    assert digests["GATE4_PREREGISTRATION_rev4"] == REV4_HASH

    # a superseded revision must be the original, not a rewrite that knows its own hash
    assert REV1_HASH not in (PROJECT_ROOT / "GATE4_PREREGISTRATION_rev1.md").read_text()

    # the current revision must cite both hashes it supersedes
    current = (PROJECT_ROOT / "GATE4_PREREGISTRATION.md").read_text()
    assert all(h in current for h in (REV1_HASH, REV2_HASH, REV3_HASH, REV4_HASH)), (
        "the current revision must cite the hashes of every revision it supersedes"
    )


def test_current_preregistration_separates_the_two_energy_conventions():
    """The failure that produced revs 3 and 4 was comparing an internal-energy
    measurement to a total-energy model. The current revision must name both
    conventions and state that no constant converts between them."""
    import re

    # the document is hard-wrapped, so collapse whitespace before matching
    current = re.sub(r"\s+", " ", (PROJECT_ROOT / "GATE4_PREREGISTRATION.md").read_text())
    for phrase in ("internal", "total", "No conversion factor exists"):
        assert phrase in current, phrase


def test_current_preregistration_does_not_fit_the_trap_to_the_tested_quantity():
    """rev 4's omega_z was fitted to the very observable it was calibrating.
    The current revision must retract that and make omega_z an output."""
    import re

    current = re.sub(r"\s+", " ", (PROJECT_ROOT / "GATE4_PREREGISTRATION.md").read_text())
    assert "210.8" in current, "the retracted calibration must be named"
    assert "output" in current and "never an input" in current


def test_current_preregistration_carries_a_calibration_free_gate():
    """K = 2 a E_r/(kB T) uses only the fitted intercept, E_r and T -- no trap
    frequency, no alpha, no N_1D mapping. It must be present and bounded."""
    import re

    current = re.sub(r"\s+", " ", (PROJECT_ROOT / "GATE4_PREREGISTRATION.md").read_text())
    for phrase in ("K(y)", "Maxwell", "Fig2c"):
        assert phrase in current, phrase


def test_gate4_amendment_is_recorded():
    lock = load_lock()
    amendments = {entry["amendment"] for entry in lock.get("amendments", [])}
    assert "gate_4_target_repoint" in amendments
