# IHD Mathematica supplements (DESI-Euclid 2026 archive)

Wolfram Language supplements that independently re-derive and re-evaluate the IHD observational analyses of the Python notebooks in `../10_NOTEBOOK_ATTACHMENTS` (papers July 29 - October 24, 2026). Each supplement is a headless `.wl` script run by `wolframscript`, with an editable `.nb` generated from it.

## Layout

- `IHDCore.wl` - shared IHD background definitions, each traced to the revision corpus (header lists the equation sources); flat by construction (Rev 15.4 eq. 23 has no curvature term).
- `Common.wl` - data loaders, predeclared Python-Mathematica tolerances, report writer.
- `python_reference/` - the Python side of every comparison, produced from the repository's own analysis code.
- `IHD-XXX-NNN/` - one folder per supplement (script, notebook, README, results.json, verification_report.md, figures).
- `run_all.sh` - runs everything headless; `tools/` - notebook builder/checker and this report builder.
- `CROSS_VALIDATION.md`, `MANIFEST.json` - aggregated comparison table and file manifest with SHA-256.

Parameter categories are kept separate throughout: (1) frozen historical internal cosmology (H0 = 67.777941, Om = 0.307511457, OI = 0.692398543, Or = 0.00009); (2) IHD theory-predicted matter fraction; (3) IHD-conditioned observational matter fraction; (4) matched flat LCDM (comparison only); (5) external fiducial cosmologies of the published reductions.

## Supplements

Status: PASS 9, UNRESOLVED 1.

| id | area | papers | python | status | checks | py cross-checks |
|---|---|---|---|---|---|---|
| [IHD-APG-001](IHD-APG-001/README.md) | Alcock-Paczynski geometry, Jacobians and degeneracy directions | DESI-BAO-001; DESI-LYA-004; DESI-FSH-001; DESI-BAO-002 | IHD-BAO-001; IHD-LYA-004; IHD-FSH-001; IHD-BAO-002 (paired); reference analysis/desi/fit_bao.py | PASS | PASS 15 | PASS 11 |
| [IHD-BAO-004](IHD-BAO-004/README.md) | BAO geometry and sound-horizon consistency | DESI-BAO-001; DESI-BAO-003 | IHD-BAO-001; IHD-BAO-003 (paired); likelihood reference analysis/desi/fit_bao.py | PASS | PASS 18, UNRESOLVED 1 | PASS 46 |
| [IHD-DSI-001](IHD-DSI-001/README.md) | Late-time de Sitter branch and accessibility evolution | none (theory supplement) | none (reference: python_reference.json background) | PASS | PASS 18, UNRESOLVED 1 | PASS 2 |
| [IHD-EUC-011](IHD-EUC-011/README.md) | Euclid likelihood readiness: projection, spectroscopic geometry, selection and covariance scaling | EUC-001; EUC-002; EUC-003; EUC-009; EUC-010 | IHD-EUC-001; IHD-EUC-003; IHD-EUC-009; IHD-EUC-010 (paired) | PASS | PASS 9, UNRESOLVED 3 | PASS 14 |
| [IHD-FSH-007](IHD-FSH-007/README.md) | Full-shape clustering: geometric mapping, dilations and growth degeneracies | DESI-FSH-001 | IHD-FSH-001 (paired) | PASS | OTHER 2, PASS 11 | PASS 4 |
| [IHD-GRW-001](IHD-GRW-001/README.md) | Linear growth on the IHD background (P-B0 branch) | DESI-FSH-001; DESI-LSS-003 | IHD-FSH-001; IHD-LSS-003 (paired); reference analysis/cosmology/pb0_observables.py | PASS | PASS 9, UNRESOLVED 2 | PASS 15 |
| [IHD-LNS-003](IHD-LNS-003/README.md) | Strong-lensing time-delay distances | LNS-001 | IHD-LNS-001 (paired) | PASS | PASS 9, UNRESOLVED 1 | PASS 2 |
| [IHD-LYA-008](IHD-LYA-008/README.md) | Ly-alpha full-shape / Alcock-Paczynski consistency | DESI-LYA-004 (primary); DESI-LYA-001; DESI-LYA-005 | IHD-LYA-004 (paired); IHD-LYA-001; IHD-LYA-005; reference analysis/desi/fit_bao.py | PASS | OTHER 1, PASS 9 | PASS 10 |
| [IHD-MFC-001](IHD-MFC-001/README.md) | Matter-Fraction Closure Test | none (theory closure; observational branch uses DESI-BAO-001 and DESI-LYA-004 data) | none paper-specific; reference analysis/desi/fit_bao.py | UNRESOLVED | PASS 10, UNRESOLVED 1 | PASS 6 |
| [IHD-SNI-003](IHD-SNI-003/README.md) | Supernova distances and the inverse distance ladder | SNI-001; SNI-002 | IHD-SNI-001; IHD-SNI-002 (paired); reference analysis/desi/de_fit.py via python_reference.py | PASS | PASS 12, UNRESOLVED 1 | PASS 12 |

Python-Mathematica comparisons: 122 rows (PASS 122); see [CROSS_VALIDATION.md](CROSS_VALIDATION.md).

## Unresolved dependencies

Shared definitions marked UNRESOLVED in IHDCore: none.

| supplement | check | detail |
|---|---|---|
| IHD-BAO-004 | Sound horizon: no IHD prediction exists | h r_d (all 13) = 101.49533 Mpc; with the frozen H0 = 67.777941 and Om = 0.307511457, r_d = 148.5537 Mpc (derived, not predicted) |
| IHD-DSI-001 | DFCE late-time inputs gamma_I(N), eps_L, B_L | not specified in the de Sitter limit; Rev 7.1 eq (216) gamma_I = 0.1825 is for the wide-band benchmark 1 - eps_H = 29/50, not a = infinity |
| IHD-EUC-011 | Shell volumes of the CLOE forecast (Table 3) reproduced from the fiducial (rounded to 0.01 (h^-1 Gpc)^3) | computed {7.0071, 8.075, 8.8724, 14.315} vs {7.03, 8.1, 8.9, 14.36}; relative offsets {-0.00325, -0.00308, -0.0031, -0.0031} (units confirmed as h^-3 Gpc^3; the residual is not explained by rounding: the fiducial's neutrino/radiation content is not printed) |
| IHD-EUC-011 | IHD angular power spectra | need P(k, z): transfer function, sigma8 and the P-B0/P-B1 perturbation choice (see IHD-GRW-001) |
| IHD-EUC-011 | Euclid DR1 cosmological constraints | not public; Q1 (EUC-010) provides no cosmology likelihood |
| IHD-GRW-001 | Rev 15 s5.2 absolute f column | f_this - f_Rev15 = {-0.00003339, -0.00003137, -0.00002749, -0.00001738, -6.73*^-6} at z = 0, 0.3, 0.5, 1, 2: systematic, shrinking with z; not explained by L_log, Om rounding, radiation or a_i (tested). The ratio columns agree, so the Rev 15 f column likely comes from a different growth normalisation or solver; needs the corpus code |
| IHD-GRW-001 | IHD f sigma8 prediction | sigma8 is not supplied by the corpus; the LRG2 value 0.444 would require sigma8,0 = 0.78375 under the P-B0 shape (derived normalisation, not a test) |
| IHD-LNS-003 | IHD time-delay H0 likelihood | per-lens D_dt posteriors (or the hierarchical likelihood) are not archived |
| IHD-MFC-001 | Matter-fraction closure | CLOSURE NOT EVALUABLE: microscopic eps_I normalisation not derived (D16.1-10); H0 not predicted. No significance assigned. |
| IHD-SNI-003 | IHD inverse-ladder H0 | requires an IHD r_d; paper values (DES only 76.25 +- 2.87, DES + legacy 67.98 +- 0.69) are LCDM-conditioned and are not imported |

## Running

```bash
./run_all.sh                 # Python reference, all supplements, notebooks, reports
./run_all.sh IHD-LYA-008     # one supplement
SKIP_PYTHON=1 ./run_all.sh   # reuse python_reference.json
```

Requires Wolfram Engine (`wolframscript`) and the repository's `uv` environment for the Python reference. No notebook front end or GPU is needed.
