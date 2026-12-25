# HD-BAO-004 - BAO geometry and sound-horizon consistency (Mathematica supplement)

Papers: DESI-BAO-001 (DESI DR2 Results II, arXiv:2503.14738) and DESI-BAO-003 (DR2 BAO validation, arXiv:2503.14742).
Paired Python notebooks: IHD-BAO-001, IHD-BAO-003 (10_NOTEBOOK_ATTACHMENTS); Python likelihood reference analysis/desi/fit_bao.py.
Question: does the bridge-corrected IHD expansion law (Rev 15.4) reproduce the published DR2 BAO distances, and what does the fit say about the ruler?

## Pairing

```text
Paper ID: DESI-BAO-001; DESI-BAO-003
Python notebook: IHD-BAO-001; IHD-BAO-003 (paired); likelihood reference analysis/desi/fit_bao.py
Mathematica notebook: IHD-BAO-004
IHD revision: 15.4 (bridge-corrected law, D15.4-4); L_log = 73.94740646 (D14.4-1) for reproduction
Dataset version: DESI DR2 Gaussian BAO, desi_gaussian_bao_ALL_GCcomb (sha256 mean 9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585)
Covariance product: desi_gaussian_bao_ALL_GCcomb_cov.txt (sha256 252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509)
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 18, UNRESOLVED 1; Python cross-checks PASS 46).

## Scientific purpose and findings

**A. Mathematical findings.** The bridge-corrected IHD law was implemented from Rev 15.4 eqs (20)-(23) with every trial point re-solving alpha_I. Symbolic checks confirm the bridge form of Delta equals the Rev 9 form with x0 = zeta_I/alpha_I and give the exact implicit-function denominator 1 - Delta^3(2-Delta^2)/(2L(1-Delta^2)). The flat branch has E(0) = 1 exactly; the comoving-distance integral agrees across adaptive quadrature, Gauss-Kronrod and an RK8 ODE formulation to better than 1e-13 (relative).

**B. Observational comparison.** Against all 13 DESI DR2 BAO rows with A = c/(H0 r_d) profiled, IHD gives Om = 0.29707007 (0.2885835-0.3058380), chi2 = 10.20201 for 11 dof. Matched flat LCDM through the same likelihood gives chi2 = 10.28373; the difference -0.08172 carries no discriminating weight. The largest diagonal pull is 1.96 sigma.

**C. IHD implications.** The DR2 BAO data constrain the IHD observational matter fraction and the combination h r_d = 101.4953 Mpc. They do not test r_d, which IHD does not predict, and they do not distinguish IHD from LCDM at current precision.

**D. Open questions.** An intrinsic IHD sound-horizon derivation (Rev 9 open item) and an early-universe treatment are needed before BAO can test the ruler. The DR2 BAO vector includes the Ly-alpha BAO rows; the Rev 15.4 joint fit replaces them by the Ly-alpha full-shape block (IHD-LYA-008) to avoid double counting.

**E. Validation status.** PASS: all data, covariance, symbolic and convergence checks pass and every Python comparison is inside its predeclared tolerance; the sound-horizon prediction is UNRESOLVED (no IHD derivation).

## Checks not passing

| check | status | detail |
|---|---|---|
| Sound horizon: no IHD prediction exists | UNRESOLVED | h r_d (all 13) = 101.49533 Mpc; with the frozen H0 = 67.777941 and Om = 0.307511457, r_d = 148.5537 Mpc (derived, not predicted) |

## Files

- `IHD-BAO-004.wl` - headless script, the executed source of truth
- `IHD-BAO-004.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/bao_pulls.png`

Run: `../run_all.sh IHD-BAO-004` (or `wolframscript -file IHD-BAO-004.wl`).
