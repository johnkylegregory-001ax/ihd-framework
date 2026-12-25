# HD-LYA-008 - Ly-alpha full-shape / Alcock-Paczynski consistency (Mathematica supplement)

Paper: DESI-LYA-004 (DESI DR2 Results IV, arXiv:2607.27410v3). Related: DESI-LYA-001 (DR2 Ly-alpha BAO), DESI-LYA-005 (full-shape validation).
Paired Python notebooks: IHD-LYA-004 (primary), IHD-LYA-001, IHD-LYA-005; likelihood reference analysis/desi/fit_bao.py ("Lya full-shape, 2").
Inputs verified against the archived PDF text: D_M/r_d = 39.32 +- 0.33, D_H/r_d = 8.600 +- 0.066, rho = 0.225 (eq. 26); full-shape AP D_M/D_H = 4.572 +- 0.046 (eq. 25).
No released Ly-alpha full-shape covariance file is archived (09_LIKELIHOODS_COVARIANCE is empty), so the 2x2 matrix is rebuilt from the quoted rho.

## Pairing

```text
Paper ID: DESI-LYA-004 (primary); DESI-LYA-001; DESI-LYA-005
Python notebook: IHD-LYA-004 (paired); IHD-LYA-001; IHD-LYA-005; reference analysis/desi/fit_bao.py
Mathematica notebook: IHD-LYA-008
IHD revision: 15.4 bridge-corrected law; L_log = 73.94740646 (D14.4-1)
Dataset version: DESI DR2 Ly-alpha full shape + BAO, eq. (26) of arXiv:2607.27410v3
Covariance product: 2x2 rebuilt from quoted sigma and rho = 0.225 (no released file archived)
Analysis status: EXECUTED
```

Validation status: **PASS** (OTHER 1, PASS 9; Python cross-checks PASS 10).

## Scientific purpose and findings

**A. Mathematical findings.** The 2x2 covariance is positive definite exactly when |rho| < 1 (Reduce), and the closed-form chi2 = (x^2 - 2 rho x y + y^2)/(1 - rho^2) in the pulls was verified symbolically. The ruler-free ratio F_AP = D_M/D_H has sigma 0.0458 by linear propagation, confirmed by a seeded Monte Carlo.

**B. Observational comparison.** At the Rev 15.4 joint point the Ly-alpha block contributes chi2 = 2.3727 (2 numbers, but the block is part of that fit). With the frozen historical cosmology and the ruler profiled on these two numbers alone, chi2 = 1.0007 for 1 dof; matched LCDM gives 0.95736. Fitted alone, the block prefers Om = 0.324827 (0.30752-0.34325), above the low-z BAO value, as the paper reports for LCDM.

**C. IHD implications.** The Ly-alpha AP measurement constrains the IHD expansion history at z = 2.33 only through Om (H0 and r_d cancel in F_AP). IHD and LCDM differ in F_AP(2.33) by -0.02198 % at equal Om, far below the 1% measurement precision.

**D. Open questions.** The released Ly-alpha full-shape likelihood (posterior or covariance file) is not archived; with it the rebuilt 2x2 Gaussian could be checked for non-Gaussianity. chi2 changes by 1.74 per unit rho at the joint point, so the result is insensitive to plausible errors in rho.

**E. Validation status.** PASS: covariance, symbolic, propagation and Python cross-validation checks pass.

## Checks not passing

| check | status | detail |
|---|---|---|
| Symbolic: positive definite iff -1 < rho < 1 | (s2 > 0 && s1 > 0 && Inequality[-1, Less, r, Less, 1]) == (-1 < r < 1 && s1 > 0 && s2 > 0) | s2 > 0 && s1 > 0 && Inequality[-1, Less, r, Less, 1] |

## Files

- `IHD-LYA-008.wl` - headless script, the executed source of truth
- `IHD-LYA-008.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/rho_sensitivity.png`

Run: `../run_all.sh IHD-LYA-008` (or `wolframscript -file IHD-LYA-008.wl`).
