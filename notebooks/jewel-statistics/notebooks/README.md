# Jewel Statistics Notebook Sequence

The notebook order is locked. Treat `data/metadata/JWL_SEQUENCE_LOCK.json` as
the machine-readable contract and this README as the human-readable runbook. The
first three notebooks validate ingestion and occupation-statistics machinery
before any contact with experimental fitting. Wei et al. is the thermodynamic
Jewel test; Zeng et al. is the held-out microscopic/distribution Jewel test.

Two-stage program:

```text
Wei et al. -> thermodynamic Jewel test:
f(E), E/N, P, C, alpha(T)

Start Wei contact with:
Fig1a1_f(epsilon)-epsilon.xlsx -> f(E)
Fig2b_epsilon-Ntotal.xlsx -> E/N

Zeng et al. -> microscopic/distribution Jewel test:
n(k), G1(x), fractional occupancy, Friedel oscillations
```

Validation and discovery gates:

1. `JWL_01`: import the Zenodo archive, identify every file, inspect columns,
   units, and missing values, and write clean Pandas outputs. No physics fitting.
2. `JWL_02`: prove the numerical machinery reproduces BE and FD endpoints.
3. `JWL_03`: solve Haldane-Wu and recover BE at `g = 0` and FD at `g = 1`.
4. `JWL_04`: fit measured occupations blind to the authors' published exclusion
   parameter.
5. `JWL_05`: construct `g_eff(T)` from the blind fits, then compare to the
   authors' reported generalized-exclusion results.
6. `JWL_09`: diagnose residual structure before any dynamic Jewel extension.
7. `JWL_10`: introduce the smallest possible dynamic accessibility dependence,
   one dependence at a time.
8. `JWL_12`: transfer the Dataset 001 model to Dataset 002 without recalibrating
   Jewel first.
9. `JWL_13`: report the scoreboard and explicit falsifiers.

The first three gates are validation and recovery. Jewel discovery territory
begins only where constant-`g` Haldane-Wu leaves structured residuals or fails
cross-observable/cross-dataset tests.

| Notebook | Role | Status |
| --- | --- | --- |
| `JWL_01_Data_Ingest_and_Audit.ipynb` | Import Zenodo archive, inventory files, audit columns/units/missingness, produce cleaned tables and provenance. | Ingestion layer scaffolded; no fitting permitted |
| `JWL_02_BE_FD_Endpoint_Reproduction.ipynb` | Reproduce Bose-Einstein and Fermi-Dirac endpoints independently. | Executed; endpoint validation passed |
| `JWL_03_Haldane_Wu_Recovery.ipynb` | Solve Haldane-Wu occupations and sweep `g = 0, 0.01, ..., 0.99, 1`. | Executed; recovery validation passed |
| `JWL_04_Blind_Occupation_Fit.ipynb` | Fit measured occupations without injecting published exclusion parameters. | Stage-gated blind fit |
| `JWL_05_Extract_g_vs_T.ipynb` | Build recovered `g_eff(T)` after blind fitting, then compare to authors' values. | Stage-gated post-fit validation |
| `JWL_06_Equation_of_State.ipynb` | Test whether occupation-derived `g_eff` describes EOS data. | Stage-gated independent observable |
| `JWL_07_Pressure_and_Tan_Contact.ipynb` | Compare `g` inferred from occupation, EOS, pressure, and Tan contact. | Stage-gated multi-observable check |
| `JWL_08_Jewel_Phase_Map.ipynb` | Build a reduced-variable `g_eff(T, gamma)` landscape. | Stage-gated phase landscape |
| `JWL_09_Residual_Structure_Search.ipynb` | Search residual structure across energy, thermodynamic variables, and fitted `g`. | Stage-gated residual diagnostics |
| `JWL_10_Dynamic_Accessibility_Model.ipynb` | Introduce the smallest Jewel extension beyond constant `g`, only after Notebook 09. | Stage-gated dynamic model |
| `JWL_11_Global_Joint_Fit.ipynb` | Jointly fit occupation, EOS, pressure, and contact. | Stage-gated global likelihood |
| `JWL_12_Cross_Validation_Fractional_Fermi_Seas.ipynb` | Carry the learned model to Dataset 002, Zenodo `18697242`, without recalibration. | Stage-gated held-out transfer |
| `JWL_13_Model_Comparison_and_Falsifiers.ipynb` | Final BE/FD/MB/Haldane-Wu/Jewel scoreboard and failure criteria. | Stage-gated final falsifier report |

Run the sequence-lock check after edits:

```bash
pytest tests/test_sequence_lock.py
```

The Mathematica analytic companion lane lives in `mathematica/notebooks/` and is
locked by `data/metadata/JWL_MATHEMATICA_SEQUENCE_LOCK.json`. It begins at
`JWL_M01`: M01-M03 prove the endpoint and corridor boundaries while the PyCharm
notebooks JWL_01-JWL_03 numerically construct the corridor.
