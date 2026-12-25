# HD-GRW-001 - Linear growth on the IHD background (P-B0 branch) (Mathematica supplement)

Papers: DESI-FSH-001 (LRG2 f sigma8 = 0.444 +0.050/-0.047 at z = 0.7, multi-template), DESI-LSS-003 (HETDEX [OII] growth, z <= 0.48; no tabulated f sigma8 used).
Paired Python notebooks: IHD-FSH-001, IHD-LSS-003; growth reference analysis/cosmology/pb0_observables.py (via python_reference.py).
Authoritative perturbation statement: Rev 15 s5.1-5.2 (P-B0: smooth IHD sector, mu = Sigma = gamma_slip = 1, standard matter conservation) and Rev 16 s12, D16-13 (conserved expansion-only P-B1 closure also gives mu = Sigma = slip = 1).
Integration: explicit RK8 at 30 digits with PrecisionGoal 16 (a first run with PrecisionGoal 22 hit NDSolve error-test failures and extrapolated; it is not used).
Growth equation (Rev 15 s5.2): D_NN + (2 - eps_H) D_N - (3/2) Om(a) D = 0, D(a_i) = D_N(a_i) = a_i, a_i = 0.01. Nothing beyond this is assumed; f sigma8 needs a sigma8 normalisation that the corpus does not provide.

## Pairing

```text
Paper ID: DESI-FSH-001; DESI-LSS-003
Python notebook: IHD-FSH-001; IHD-LSS-003 (paired); reference analysis/cosmology/pb0_observables.py
Mathematica notebook: IHD-GRW-001
IHD revision: 15 s5 (P-B0 growth), 15.4 background, 16 D16-13 (mu = Sigma = 1 for the conserved closure)
Dataset version: LRG2 f sigma8 (arXiv:2610.21235v1 s4.3); no other tabulated growth data used
Covariance product: none
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 9, UNRESOLVED 2; Python cross-checks PASS 15).

## Scientific purpose and findings

**A. Mathematical findings.** The P-B0 growth equation of Rev 15 s5.2 was solved at 30 digits with eps_H taken from the implicit IHD law (checked against a numerical derivative to 1e-12) and the background re-integrated as an ODE. The matter-era growing and decaying modes were verified symbolically. The Rev 15 ratio columns are reproduced to 1.3*^-7 on the historical branch; its absolute f column is 0.0000334 higher at z = 0, a systematic offset not explained by the hypotheses tested (UNRESOLVED).

**B. Observational comparison.** At Om = 0.30138452 IHD growth is below matched LCDM by 0.0844% in D(0) and by 0.155% in f D at z = 0.7, two orders of magnitude below the 11% LRG2 f sigma8 error. The LRG2 measurement fixes sigma8,0 = 0.7838 under the P-B0 shape; this is a normalisation, not a test.

**C. IHD implications.** Under P-B0 (and the Rev 16 conserved closure) growth adds no constraint on IHD parameters beyond the background; gamma_eff stays at the GR value to within 0.02. A detection of mu != 1 would falsify the expansion-only closure.

**D. Open questions.** IHD has no sigma8 (primordial amplitude, transfer function) and no derived P-B1 response beyond the conserved closure; scale-dependent growth would need the retarded response kernel of Rev 15 s5.1. The HETDEX paper reports consistency with Planck LCDM but its tabulated growth constraints were not extracted here.

**E. Validation status.** PASS: symbolic, precision and Python cross-validation checks pass; f sigma8 prediction UNRESOLVED (no sigma8).

## Checks not passing

| check | status | detail |
|---|---|---|
| Rev 15 s5.2 absolute f column | UNRESOLVED | f_this - f_Rev15 = {-0.00003339, -0.00003137, -0.00002749, -0.00001738, -6.73*^-6} at z = 0, 0.3, 0.5, 1, 2: systematic, shrinking with z; not explained by L_log, Om rounding, radiation or a_i (tested). The ratio columns agree, so the Rev 15 f column likely comes from a different growth normalisation or solver; needs the corpus code |
| IHD f sigma8 prediction | UNRESOLVED | sigma8 is not supplied by the corpus; the LRG2 value 0.444 would require sigma8,0 = 0.78375 under the P-B0 shape (derived normalisation, not a test) |

## Files

- `IHD-GRW-001.wl` - headless script, the executed source of truth
- `IHD-GRW-001.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/growth_ratio.png`

Run: `../run_all.sh IHD-GRW-001` (or `wolframscript -file IHD-GRW-001.wl`).
