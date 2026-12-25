# HD-FSH-007 - Full-shape clustering: geometric mapping, dilations and growth degeneracies (Mathematica supplement)

Paper: DESI-FSH-001 (Song et al., DESI DR1 LRG2 with varying power-spectrum shape, arXiv:2610.21235). Related: DESI-FSH-005/006 (joint FS + DR2 BAO, not used: they reuse DR2 BAO).
Paired Python notebook: IHD-FSH-001. No IHD perturbation-level power-spectrum model exists in the corpus beyond P-B0 (mu = Sigma = 1), so no full-shape IHD likelihood is claimed.
Values verified against the archived PDF text: single template (s4.2) alpha_perp = 0.940 +- 0.021, alpha_par = 0.967 +0.049/-0.042, alpha_iso = 0.950 +0.017/-0.016, alpha_AP = 1.028 +0.066/-0.057, f sigma8 = 0.445 +0.048/-0.046; multi template (s4.3) alpha_iso = 0.950 +0.017/-0.016, alpha_AP = 1.030 +0.064/-0.058, f sigma8 = 0.444 +0.050/-0.047; z_eff = 0.7.

## Pairing

```text
Paper ID: DESI-FSH-001
Python notebook: IHD-FSH-001 (paired)
Mathematica notebook: IHD-FSH-007
IHD revision: 15.4 bridge-corrected law; P-B0 branch for growth statements (Rev 15 s5)
Dataset version: DESI DR1 LRG2, published summary values (arXiv:2610.21235v1 s4.2-4.3)
Covariance product: none released (1D asymmetric errors only)
Analysis status: EXECUTED
```

Validation status: **PASS** (OTHER 2, PASS 11; Python cross-checks PASS 4).

## Scientific purpose and findings

**A. Mathematical findings.** The observed-to-true coordinate map (k', mu') and the 1/(alpha_par alpha_perp^2) volume factor were verified symbolically, as was the inverse map from (alpha_iso, alpha_AP) to (alpha_par, alpha_perp). In linear Kaiser theory the multipoles have a rank-2 Jacobian in (b, f, sigma8), so only b sigma8 and f sigma8 are measurable. An AP distortion leaks into P2/P0 with dR/deps = 1.0275 against dR/dbeta = 1.0725.

**B. Observational comparison.** The ruler-free LRG2 alpha_AP = 1.030 (+0.064/-0.058) is consistent with the IHD value 1.00527. The isotropic dilation alpha_iso = 0.950 cannot be predicted: it needs (H0 r_d)_fid/(H0 r_d)_IHD = 0.94334, and IHD does not derive r_d.

**C. IHD implications.** Full-shape geometry tests IHD only through F_AP at present, with the same conclusion as IHD-APG-001. The IHD-LCDM AP difference at equal Om (0.0003079) would shift beta by about 0.000295, far below current errors.

**D. Open questions.** An IHD full-shape likelihood needs: the P-B1 perturbation sector (or acceptance of P-B0), a sigma8 normalisation, an IHD r_d, and the released LRG2 data vector, window and covariance.

**E. Validation status.** PASS: mapping, consistency and degeneracy checks pass; alpha_iso and f sigma8 predictions are UNRESOLVED.

## Checks not passing

| check | status | detail |
|---|---|---|
| alpha_iso: no IHD prediction without an r_d derivation | "UNRESOLVED" | alpha_iso = R x 1.007065; the measured 0.950 requires R = (H0 r_d)_fid/(H0 r_d)_IHD = 0.943335 |
| IHD f sigma8 prediction | "UNRESOLVED" | requires sigma8 normalisation (not in corpus) and accepts P-B0 only conditionally; the shape-only P-B0 growth is in IHD-GRW-001 |

## Files

- `IHD-FSH-007.wl` - headless script, the executed source of truth
- `IHD-FSH-007.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/ap_rsd_leakage.png`

Run: `../run_all.sh IHD-FSH-007` (or `wolframscript -file IHD-FSH-007.wl`).
