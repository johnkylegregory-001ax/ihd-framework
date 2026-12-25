# HD-LNS-003 - Strong-lensing time-delay distances (Mathematica supplement)

Paper: LNS-001 (Birrer et al., TDCOSMO-2026, arXiv:2610.14781). Identifier LNS-003 is used because paper LNS-002 exists with its Python notebook still unassigned; IHD-LNS-002 is left free for it.
Paired Python notebook: IHD-LNS-001. Lens and source redshifts: Table III of the paper (11 time-delay lenses), verified against the archived PDF text.
Per-lens D_dt posteriors are not tabulated in the paper or archived, so this supplement computes predictions and sensitivities; it does not build an IHD lensing likelihood and does not import the paper's LCDM H0 posterior as one.

## Pairing

```text
Paper ID: LNS-001
Python notebook: IHD-LNS-001 (paired)
Mathematica notebook: IHD-LNS-003
IHD revision: 15.4 bridge-corrected law; Om = 0.30138452; H0 = 67.777941 (historical, illustrative scale only)
Dataset version: TDCOSMO-2026 Table III lens and source redshifts (arXiv:2610.14781v1)
Covariance product: none (per-lens D_dt posteriors not released in the archive)
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 9, UNRESOLVED 1; Python cross-checks PASS 2).

## Scientific purpose and findings

**A. Mathematical findings.** In a flat background D_dt = (c/H0) chi_l chi_s/(chi_s - chi_l), verified symbolically, so dln D_dt/dln H0 = -1 exactly; external convergence and the mass-sheet transform rescale the inferred H0 by (1 - kappa_ext) and lambda_int. Two evaluation routes agree to 1e-20.

**B. Observational comparison.** For the 11 TDCOSMO-2026 lenses the IHD D_dt differs from matched LCDM (same Om, H0) by -4.59e-4 to -0.705e-4. Transferring the paper's lensing-only H0 = 70.6 to the IHD background moves it by about -0.0205 km/s/Mpc, negligible against its +3.9/-3.1 error.

**C. IHD implications.** Time-delay lensing constrains H0 in IHD essentially as in LCDM; Om and L_log enter at the 1e-1 and 1e-6 level in ln D_dt per unit change. The lensing H0 is an external calibration, unconnected to the IHD ruler problem except through the paper's combined r_d = 140.7 +- 4.3 Mpc (LCDM-conditioned, not imported).

**D. Open questions.** An IHD lensing likelihood needs the per-lens D_dt (and D_d) posteriors or the hierarchical TDCOSMO likelihood with its kappa_ext and lambda_int priors.

**E. Validation status.** PASS: symbolic, numerical and cross-validation checks pass; the IHD lensing H0 likelihood is UNRESOLVED.

## Checks not passing

| check | status | detail |
|---|---|---|
| IHD time-delay H0 likelihood | UNRESOLVED | per-lens D_dt posteriors (or the hierarchical likelihood) are not archived |

## Files

- `IHD-LNS-003.wl` - headless script, the executed source of truth
- `IHD-LNS-003.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/ddt_ihd_lcdm.png`

Run: `../run_all.sh IHD-LNS-003` (or `wolframscript -file IHD-LNS-003.wl`).
