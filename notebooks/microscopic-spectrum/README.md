# IHD MS01 Microscopic Fluctuation Operator

Exploratory, falsifiable notebook work for the IHD microscopic spectrum / fluctuation-operator construction.

This repository preserves the current MS01 derivation layer, validation reports, generated tables, and figures. It is not a canonical promotion of IHD theory. The notebook keeps the symbolic/structural conclusions separate from open gates and illustrative coefficient sweeps.

## Current Validation State

- Passing gates: 12
- Failed gates: 1
- Open gates: 2

The failed gate is `G8 H1_dimension_check`: the explicit quadratic fluctuation operator gives eigenvalues with dimension `E^2`, so the first-order spectral interpretation is not supported by this construction.

The open gates are:

- `G14 energy_variance_closure`: ensemble weights are not derived yet.
- `G15 spectral_density_available`: no concrete `K_t`, `K_x`, or `M^2` coefficient functions have been derived, so no physical dispersion or DOS is claimed.

## MS02 Continuation State

MS02 addresses the two MS01 open gates at the protocol level:

- G14 is reduced to a state-source problem: if a density matrix or equivalent ensemble rule is derived, weights follow from `w_i = Tr(rho P_i)`.
- G15 is reduced to a generalized dispersion problem: if justified `K_t`, `K_x`, `M^2`, and a `k` domain are derived, branch energies follow from `det(A(k)-omega^2 K_t)=0`.

MS02 validation reports 7 protocol PASS gates and 3 remaining OPEN scientific-source gates. It does not claim physical closure of G14 or G15.

## MS03 Derivation State

MS03 derives the strongest closure reductions available from the current two-level Pauli operator structure:

- G14 is reduced from a free ensemble-weight problem to a necessary-and-sufficient state/projector alignment condition: `a^2 = 1 - 4 E_star^2 / Delta_E^2`, where `a = p dot n`.
- G15 is reduced from a symbolic generalized dispersion protocol to a formal density-of-states pushforward formula using the derived branch roots and implicit derivative `dx_s/dk`.

MS03 validation reports 7 formal-derivation PASS gates and 3 remaining OPEN physical-source gates. It derives the algebraic conditions but still does not invent a physical `rho`, coefficient functions, or a `k` domain.

## MS04 Accessibility Scenario State

MS04 tests whether the accessibility construct can generate the pending state and kinetic objects:

- Best current scenario: a holographic accessibility projection/channel with maximum entropy as the least-assumptive selector inside the accessible shell.
- State map: `rho_A = A A^dagger / Tr(A A^dagger)`.
- Kinetic maps: normalized accessibility Gram operators for `K_t` and `K_x`.
- Domain checks: both horizon-bounded modes and information-cutoff modes are numerically admissible in the best scenario.

MS04 validation reports 6 scenario PASS gates and 2 remaining OPEN physical-source gates. It identifies the best scenario family but still requires a source-backed derivation of `A`, `A_t`, `A_x`, and `M^2`.

## Main Artifacts

- `outputs/ihd_microscopic_spectrum/IHD_MS01_Microscopic_Fluctuation_Operator.ipynb`
- `outputs/ihd_microscopic_spectrum/IHD_MS02_Open_Gate_Protocols.ipynb`
- `outputs/ihd_microscopic_spectrum/IHD_MS03_Derived_Open_Gate_Reductions.ipynb`
- `outputs/ihd_microscopic_spectrum/IHD_MS04_Accessibility_Mapping_and_K_Scenarios.ipynb`
- `outputs/ihd_microscopic_spectrum/IHD_MS03_Latest_Derivations_Report.pdf`
- `outputs/ihd_microscopic_spectrum/IHD_MS01_symbolic_invariants.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS01_validation.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS01_pass_conclusions.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS02_symbolic_protocols.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS02_validation.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS03_symbolic_derivations.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS03_validation.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS04_scenario_summary.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS04_validation.json`
- `outputs/ihd_microscopic_spectrum/IHD_MS01_plot_manifest.csv`
- `outputs/ihd_microscopic_spectrum/figures/`
- `docs/MS01_open_gates_resolution_plan.md`

## Regenerate

Use the existing `physics-core` environment on this Mac:

```bash
python work/generate_ihd_ms01.py
python work/generate_ms01_supplemental_plots.py
python work/generate_ihd_ms02.py
python work/generate_ihd_ms03.py
python work/build_ihd_ms03_pdf.py
python work/generate_ihd_ms04.py
```

Execute the notebook:

```bash
python - <<'PY'
from pathlib import Path
import nbformat
from nbclient import NotebookClient

root = Path.cwd()
path = root / "outputs/ihd_microscopic_spectrum/IHD_MS01_Microscopic_Fluctuation_Operator.ipynb"
nb = nbformat.read(path, as_version=4)
client = NotebookClient(nb, timeout=180, kernel_name="python3", resources={"metadata": {"path": str(root)}})
client.execute()
nbformat.write(nb, path)
PY
```

## Boundary

Treat this as an exploratory MS01 project. Passing symbolic gates are structural conclusions for this operator family. They do not close the open energy-variance or spectral-density gates, and they do not promote this notebook into canonical IHD theory without later review.
