# HD-MFC-001 - Matter-Fraction Closure Test (Mathematica supplement)

Purpose: keep the theory branch Om^theory = F(eps_I, microphysical inputs) mathematically separate from the observational branch Om^obs|IHD = argmin chi2_IHD, and evaluate C_Omega = Om^theory - Om^obs|IHD only if both exist independently.
Sources: Rev 15.4 eqs (17), (19), (20)-(23) (alpha_I from eps_I, blind Om, bridge-corrected law); Rev 16.1 s10-12 and D16.1-8..10 (floor normalisation, candidate CL-eps, its status).
Paired Python notebooks: none paper-specific (theory notebook). Python references: analysis/desi/fit_bao.py (observational branch), python_reference.json.
The historical internal Om = 0.307511457 is never used as an input to the theory branch (checked below).

## Pairing

```text
Paper ID: none (theory closure; observational branch uses DESI-BAO-001 and DESI-LYA-004 data)
Python notebook: none paper-specific; reference analysis/desi/fit_bao.py
Mathematica notebook: IHD-MFC-001
IHD revision: 15.4 eqs (17), (19)-(23); 16.1 s10-12, D16.1-8..10
Dataset version: DESI DR2 low-z BAO + Ly-alpha full shape (13 rows)
Covariance product: desi_gaussian_bao_ALL_GCcomb_cov.txt + 2x2 Ly-alpha (rho = 0.225)
Analysis status: EXECUTED; closure not evaluable
```

Validation status: **UNRESOLVED** (PASS 10, UNRESOLVED 1; Python cross-checks PASS 6).

## Scientific purpose and findings

**A. Mathematical findings.** The theory map Om^theory(eps_I, H0, L_log) = 1 - Or - alpha F_I(sqrt(alpha/(1+alpha))), alpha = 8 pi G eps_I/(3 H0^2 c^2), was built from Rev 15.4 eqs (17) and (19); it contains no matter-fraction input, inverts eq (23) exactly, and satisfies dOm/dln eps_I = -(1/2) dOm/dln H0. At the observational point dOm/dln eps_I = -0.69361, so a closure at the precision of the data needs eps_I to 1.11% and H0 to 0.556%.

**B. Observational comparison.** The observational branch reproduces the benchmark Om^obs|IHD = 0.3013845223 (+0.0078229/-0.0075908) with the full law at every trial point; the active L_log moves it by 3.12*^-7.

**C. IHD implications.** Under the registered candidate CL-eps (Rev 16.1 eq 9, eps_I = 5.49348*^-10 J/m^3) Om^theory becomes a function of H0 alone; it equals Om^obs|IHD at H0 = 67.5906 and reproduces the Rev 16.1 DESI + Planck row (H0 = 67.90 -> Om = 0.30769). This is a consistency statement about a post hoc reading, not a closure.

**D. Open questions.** Missing: a derivation of eps_I (the constant K of CL-eps, D16.1-10; PSD gate open), and an IHD prediction of H0 (or of r_d, which would let BAO supply H0 without sharing the Om fit). Until both exist, C_Omega cannot be formed; when they do, the branches' shared DESI inputs must enter a joint covariance.

**E. Validation status.** CLOSURE NOT EVALUABLE. Supporting checks: all pass; no numerical significance is assigned.

## Checks not passing

| check | status | detail |
|---|---|---|
| Matter-fraction closure | UNRESOLVED | CLOSURE NOT EVALUABLE: microscopic eps_I normalisation not derived (D16.1-10); H0 not predicted. No significance assigned. |

## Files

- `IHD-MFC-001.wl` - headless script, the executed source of truth
- `IHD-MFC-001.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/closure_conditional.png`

Run: `../run_all.sh IHD-MFC-001` (or `wolframscript -file IHD-MFC-001.wl`).
