# Jewel Statistics

Python 3 project for reproducible Jewel occupation-statistics notebooks.

The working boundary is locked in `data/metadata/JWL_SEQUENCE_LOCK.json`. That
file is the restart point if a notebook or terminal run dies midway: it records
the project layout, the notebook order, and the gates that keep validation,
blind fitting, discovery, and cross-validation separate.

## Layout

```text
Jewel_Statistics/
|-- data/
|   |-- raw/
|   |   |-- wei_2026/
|   |   `-- zeng_2026/
|   |-- processed/
|   `-- metadata/
|-- notebooks/
|   |-- JWL_01_Data_Ingest_and_Audit.ipynb
|   |-- JWL_02_BE_FD_Endpoint_Reproduction.ipynb
|   |-- ...
|   `-- JWL_13_Model_Comparison_and_Falsifiers.ipynb
|-- mathematica/
|   |-- notebooks/
|   |   |-- JWL_M01_Definitions_and_Endpoint_Proofs.nb
|   |   |-- ...
|   |   `-- JWL_M15_Global_Closure_and_Falsifiers.nb
|   `-- Kernel/
|       |-- JewelStatistics.wl
|       |-- JewelThermodynamics.wl
|       |-- JewelFitting.wl
|       `-- JewelUtilities.wl
|-- src/
|   |-- distributions.py
|   |-- haldane_wu.py
|   |-- jewel.py
|   |-- fitting.py
|   |-- thermodynamics.py
|   |-- statistics.py
|   `-- plotting.py
|-- outputs/
|   |-- figures/
|   |-- tables/
|   |-- fits/
|   |-- logs/
|   `-- mathematica/
|-- tests/
|   |-- test_be_limit.py
|   |-- test_dataset_001_registry.py
|   |-- test_dataset_002_registry.py
|   |-- test_fd_limit.py
|   |-- test_hw_solver.py
|   |-- test_mathematica_sequence_lock.py
|   |-- test_normalization.py
|   |-- test_wolfram_kernel_smoke.py
|   `-- test_sequence_lock.py
|-- requirements.txt
|-- README.md
`-- DATA_PROVENANCE.md
```

- `data/raw/`: immutable source archives and extracted source files.
- `data/processed/`: cleaned CSV/Parquet tables produced by ingestion notebooks.
- `data/metadata/`: provenance, file inventories, column audits, and the sequence lock.
- `notebooks/`: the locked JWL notebook sequence.
- `mathematica/notebooks/`: the locked Mathematica companion sequence.
- `mathematica/Kernel/`: shared Wolfram Language definitions and helpers.
- `src/`: reusable physics, numerical, thermodynamic, fitting, scoring, and plotting routines.
- `tests/`: pytest validation, including the sequence-lock contract.
- `outputs/`: generated figures, tables, fits, and logs.
- `outputs/mathematica/`: generated Mathematica companion outputs.

## Current Scope

This project implements Bose-Einstein, Fermi-Dirac, and Haldane-Wu occupation
distributions. The full notebook sequence is locked, and experimental-data
fitting is intentionally staged behind ingestion, endpoint reproduction, and
Haldane-Wu recovery.

## Datasets

- Dataset 001: Zenodo record `20482260`, DOI `10.5281/zenodo.20482260`,
  "Observation of anyonic thermodynamics and generalized Pauli principle".
  This is the first dataset and the source for the blind occupation, EOS,
  pressure, Tan-contact, residual, and global-fit notebooks.
  Experimental contact begins with `Fig2b_epsilon-Ntotal.xlsx` for the
  equation of state `E/N`, checked independently against
  `Fig2d_slope_experiment.txt`.

  **Amended 2026-09-04.** `Fig1a1_f(epsilon)-epsilon.xlsx` was previously named
  as the `f(E)` first contact. It contains no experimental data -- only four
  generated theory curves, `BE (alpha=0)`, `Anyon (alpha=0.2)`,
  `Anyon (alpha=0.5)`, `FD (alpha=1)`, with no error bars. Fitting Haldane-Wu
  to the anyon rows returns the alpha in their own labels at machine precision.
  It is now a `JWL_03` solver fixture (`tests/test_fig1a1_reference_fixture.py`),
  not a Gate 4 target.
- Dataset 002: Zenodo record `18697242`, DOI `10.5281/zenodo.18697242`,
  "Realization of fractional Fermi seas". This is held for `JWL_12`
  cross-validation and should not be used to recalibrate the Dataset 001 model.
  Its file contract is locked in `data/metadata/DATASET_002_PRIMARY_FILES.json`.

## Two-Stage Program

Stage 1 uses Wei et al. as the thermodynamic Jewel test:

- `f(E)`
- `E/N`
- `P`
- `C`
- `alpha(T)`

Stage 2 uses Zeng et al. as the microscopic/distribution Jewel test:

- momentum distribution `n(k)`
- first-order correlation `G1(x)`
- fractional occupancy
- Friedel oscillations

In short:

```text
Wei et al. -> thermodynamic Jewel test:
f(E), E/N, P, C, alpha(T)

Start Wei contact with:
Fig2b_epsilon-Ntotal.xlsx -> E/N            (experimental, both-axis errors)
Fig2d_slope_experiment.txt -> slope check   (experimental)
Fig1a1_f(epsilon)-epsilon.xlsx -> SOLVER FIXTURE ONLY, theory curves

Zeng et al. -> microscopic/distribution Jewel test:
n(k), G1(x), fractional occupancy, Friedel oscillations
```

## Gates

1. Gate 1: `JWL_01` imports, inventories, audits, and standardizes the Zenodo data. No fitting.
2. Gate 2: `JWL_02` reproduces the BE and FD endpoints.
3. Gate 3: `JWL_03` solves Haldane-Wu and recovers BE at `g = 0` and FD at `g = 1`.
4. Gate 4: `JWL_04` runs blind fits against experimental data (`Fig2b`, checked on `Fig2d_slope_experiment`) before any comparison to the authors' published exclusion parameter. A fit target must carry experimental points with a stated uncertainty; generated theory curves do not qualify.
5. Gate 5: `JWL_09` must show residual structure before `JWL_10` introduces a dynamic Jewel law.
6. Gate 6: `JWL_12` transfers the Dataset 001 model to Dataset 002 without recalibration first.
7. Gate 7: `JWL_13` states explicit falsifiers.

The first three gates are validation and recovery. Discovery territory begins
only when Jewel predicts or explains structure that constant-`g` Haldane-Wu does
not.

## Locked Notebook Sequence

1. `JWL_01_Data_Ingest_and_Audit.ipynb`
2. `JWL_02_BE_FD_Endpoint_Reproduction.ipynb`
3. `JWL_03_Haldane_Wu_Recovery.ipynb`
4. `JWL_04_Blind_Occupation_Fit.ipynb`
5. `JWL_05_Extract_g_vs_T.ipynb`
6. `JWL_06_Equation_of_State.ipynb`
7. `JWL_07_Pressure_and_Tan_Contact.ipynb`
8. `JWL_08_Jewel_Phase_Map.ipynb`
9. `JWL_09_Residual_Structure_Search.ipynb`
10. `JWL_10_Dynamic_Accessibility_Model.ipynb`
11. `JWL_11_Global_Joint_Fit.ipynb`
12. `JWL_12_Cross_Validation_Fractional_Fermi_Seas.ipynb`
13. `JWL_13_Model_Comparison_and_Falsifiers.ipynb`

## Quick Start

```bash
cd Jewel_Statistics
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev,notebooks]"
pytest
```

To check only the locked sequence and project boundary:

```bash
pytest tests/test_sequence_lock.py
```

To check the Mathematica companion sequence:

```bash
pytest tests/test_mathematica_sequence_lock.py
```
