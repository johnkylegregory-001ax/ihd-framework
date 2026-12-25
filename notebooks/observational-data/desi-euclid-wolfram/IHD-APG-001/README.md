# HD-APG-001 - Alcock-Paczynski geometry, Jacobians and degeneracy directions (Mathematica supplement)

Papers: DESI-BAO-001 (DR2 BAO, D_M/r_d and D_H/r_d pairs), DESI-LYA-004 (Ly-alpha full-shape AP, eq. 25), DESI-FSH-001 (DR1 LRG2 alpha_AP, Song et al.), DESI-BAO-002 (DR1 angular BAO alpha_perp, Paopiamsap et al.).
Paired Python notebooks: IHD-BAO-001, IHD-LYA-004, IHD-FSH-001, IHD-BAO-002; likelihood reference analysis/desi/fit_bao.py.
F_AP(z) = D_M(z) H(z)/c is independent of H0 and r_d, so it isolates the shape of the IHD expansion history.
IHD parameters treated as independent here: Om (observational branch) and L_log (D14.4-1 historical vs D16.1-1 active). zeta_I = 1 and Or = 9e-5 are corpus assumptions, held fixed.

## Pairing

```text
Paper ID: DESI-BAO-001; DESI-LYA-004; DESI-FSH-001; DESI-BAO-002
Python notebook: IHD-BAO-001; IHD-LYA-004; IHD-FSH-001; IHD-BAO-002 (paired); reference analysis/desi/fit_bao.py
Mathematica notebook: IHD-APG-001
IHD revision: 15.4 bridge-corrected law; L_log 73.94740646 (D14.4-1) and 73.028468 (D16.1-1)
Dataset version: DESI DR2 Gaussian BAO (sha256 9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585); Ly-alpha FS eq. (25); DR1 LRG2 (Song et al. Table, multi-template); DR1 angular BAO Table 3 (POST)
Covariance product: DR2 2x2 (DM, DH) blocks from desi_gaussian_bao_ALL_GCcomb_cov.txt; published 1D errors for the others (no correlations released)
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 15; Python cross-checks PASS 11).

## Scientific purpose and findings

**A. Mathematical findings.** F_AP = chi(z) E(z) depends only on the shape of the IHD expansion history. Its Jacobians with respect to Om and L_log were derived by the implicit-function theorem applied to the normalisation and the bridge-corrected law (Rev 15.4 eqs 20-23), with the symbolic denominator reducing to the Rev 15.4 form, and agree with 34-digit central differences. dF_AP/dOm at z = 2.33 is 2.75854 while dF_AP/dL_log is 0.00001358.

**B. Observational comparison.** Fitting Om to AP information alone (five DR2 galaxy/QSO pairs plus the Ly-alpha full-shape AP), with H0 and r_d cancelling exactly, gives Om = 0.3130008 (0.29989-0.3266), chi2 = 6.914 for 5 dof; matched flat LCDM prefers 0.3129261. With the DR2 Ly-alpha BAO pair instead of the full-shape AP: Om = 0.298026. The DR1 LRG2 alpha_AP (1.030 +0.064/-0.058) is matched by IHD's 1.00527 (pull 0.426). The DR1 angular BAO redshift shape gives chi2 = 5.393 for 4 dof with the QSO bin, 0.05396 without it.

**C. IHD implications.** AP geometry constrains Om within the IHD branch independently of the ruler and of H0; it leaves L_log effectively free (sigma(L_log) ~ 2.29*^3 at fixed Om), so the D14.4-1 to D16.1-1 change in L_log is invisible to AP data. AP data cannot separate IHD from LCDM: the two F_AP curves differ by less than 0.05% at equal Om.

**D. Open questions.** No covariance between the LRG2 alpha_AP and alpha_iso (or fsigma8) is released, and the angular BAO bins are compared as independent; full posterior products would allow a joint AP + growth treatment. The template h for the LRG2 fit is not printed (h = 0.6736 assumed; h = 0.70 changes alpha_AP by -0.0102).

**E. Validation status.** PASS: symbolic, Jacobian, Fisher, Monte Carlo and cross-validation checks pass; paper-convention comparisons are conditional on the stated fiducial assumptions.

## Files

- `IHD-APG-001.wl` - headless script, the executed source of truth
- `IHD-APG-001.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/fap_ratio_ihd_lcdm.png`
- `figures/fap_data_over_ihd.png`

Run: `../run_all.sh IHD-APG-001` (or `wolframscript -file IHD-APG-001.wl`).
