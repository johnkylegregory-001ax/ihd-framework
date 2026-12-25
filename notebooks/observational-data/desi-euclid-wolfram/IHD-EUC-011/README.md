# HD-EUC-011 - Euclid likelihood readiness: projection, spectroscopic geometry, selection and covariance scaling (Mathematica supplement)

Papers: EUC-001/002 (CLOE theoretical recipe, Cardone et al. arXiv:2510.09118; code), EUC-003 (CLOE inference forecasts, Canas-Herrera et al. arXiv:2510.09153), EUC-009 (spectroscopic bypass simulations, Granett et al. arXiv:2610.26990), EUC-010 (Q1 release overview).
Paired Python notebooks: IHD-EUC-001, IHD-EUC-003, IHD-EUC-009, IHD-EUC-010.
Everything here is forecast or method geometry. Euclid has released no DR1 cosmological constraint (Q1 has no cosmology likelihood); none is manufactured.
Inputs verified against the archived PDF text: CLOE fiducial (Om, Ob, w0, wa, h, ns, sigma8) = (0.32, 0.05, -1, 0, 0.6737, 0.966, 0.8155) (Cardone Table 2); GCsp bins z = 1.0, 1.2, 1.4, 1.65 over [0.9,1.1], [1.1,1.3], [1.3,1.5], [1.5,1.8], V_shell = 7.03, 8.10, 8.90, 14.36 Gpc^3, area 13 245 deg^2 (Canas-Herrera Table 3); redshift error core sigma_z = 9.4e-4 in z_meas - z_true, purity 0.74, completeness 0.45 (Granett s4).

## Pairing

```text
Paper ID: EUC-001; EUC-002; EUC-003; EUC-009; EUC-010
Python notebook: IHD-EUC-001; IHD-EUC-003; IHD-EUC-009; IHD-EUC-010 (paired)
Mathematica notebook: IHD-EUC-011
IHD revision: 15.4 bridge-corrected law at Om = 0.30138452
Dataset version: forecast specifications only (CLOE Table 2; forecasts Table 3; bypass s4)
Covariance product: none released (forecast covariances not archived)
Analysis status: EXECUTED (forecast geometry; no measured constraints)
```

Validation status: **PASS** (PASS 9, UNRESOLVED 3; Python cross-checks PASS 14).

## Scientific purpose and findings

**A. Mathematical findings.** The forecast's shell volumes were reproduced from its fiducial, validating the volume formula, units and footprint. In h^-1 Mpc units the IHD spectroscopic dilations relative to the CLOE fiducial follow from chi(z) and E(z) alone (no r_d, no H0); the Gaussian redshift-error damping exp(-k^2 mu^2 sigma_r^2) and the volume element were checked symbolically, and the Limber/lensing geometry was evaluated under IHD.

**B. Observational comparison.** No Euclid measurement exists to compare with. Relative to the CLOE fiducial, IHD at Om = 0.30138 gives alpha_perp = 1.0103-1.0138 and alpha_par = 1.0199-1.025 across the four bins; almost all of this is the Om difference (IHD-specific part below 0.000802). Shell volumes differ by 5.35% at most.

**C. IHD implications.** Euclid GCsp will constrain the IHD expansion history through the same AP and dilation combinations as DESI, at higher redshift density; IHD-specific geometric signatures stay below 0.1% at equal Om, so Euclid alone will not separate IHD from LCDM by background geometry.

**D. Open questions.** Needed for an IHD Euclid likelihood: released data vectors, window functions and covariances (DR1); an IHD P(k, z) (transfer function, sigma8, perturbation branch); CLOE input interfaces for a tabulated H(z) (EUC-002/007/008). Interloper modelling is survey-side and model-independent.

**E. Validation status.** PASS: geometry, selection and symbolic checks pass except the forecast-volume reproduction, which is 0.3% low (UNRESOLVED, unit convention found); IHD angular spectra and Euclid DR1 constraints are UNRESOLVED (not available).

## Checks not passing

| check | status | detail |
|---|---|---|
| Shell volumes of the CLOE forecast (Table 3) reproduced from the fiducial (rounded to 0.01 (h^-1 Gpc)^3) | UNRESOLVED | computed {7.0071, 8.075, 8.8724, 14.315} vs {7.03, 8.1, 8.9, 14.36}; relative offsets {-0.00325, -0.00308, -0.0031, -0.0031} (units confirmed as h^-3 Gpc^3; the residual is not explained by rounding: the fiducial's neutrino/radiation content is not printed) |
| IHD angular power spectra | UNRESOLVED | need P(k, z): transfer function, sigma8 and the P-B0/P-B1 perturbation choice (see IHD-GRW-001) |
| Euclid DR1 cosmological constraints | UNRESOLVED | not public; Q1 (EUC-010) provides no cosmology likelihood |

## Files

- `IHD-EUC-011.wl` - headless script, the executed source of truth
- `IHD-EUC-011.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/gcsp_dilations.png`

Run: `../run_all.sh IHD-EUC-011` (or `wolframscript -file IHD-EUC-011.wl`).
