# HD-DSI-001 - Late-time de Sitter branch and accessibility evolution (Mathematica supplement)

Sources: Rev 15.4 eqs (20)-(23) (bridge-corrected law); Rev 7.1 s8 eqs (43)-(48) (Decoherence Fraction Channel Equation, DFCE) and s9 eqs (49)-(56) (dressed density, de Sitter closure, fixed-point and saddle-node conditions); Rev 7.1 eq (34) E_L = 2 eps_L - dln B_L/dN.
No paper or Python notebook is paired (theory supplement); cross-validation is limited to quantities the Python reference also computes.
Limit studied: z -> -1, a -> infinity. Matter and radiation terms vanish, so E^2 -> alpha F_I(Delta) with Delta^2 = alpha/(alpha + E^2).

## Pairing

```text
Paper ID: none (theory supplement)
Python notebook: none (reference: python_reference.json background)
Mathematica notebook: IHD-DSI-001
IHD revision: 15.4 eqs (20)-(23); 7.1 eqs (34), (43)-(56)
Dataset version: none
Covariance product: none
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 18, UNRESOLVED 1; Python cross-checks PASS 2).

## Scientific purpose and findings

**A. Mathematical findings.** The a -> infinity limit of the bridge-corrected law reduces exactly to Rev 7.1 eq (54); the saddle-node conditions (55)-(56) follow symbolically from g = 0, g' = 0, and g' is proportional to the Rev 15.4 implicit denominator D, so the saddle-node is where the implicit law loses its derivative. For zeta_I = 1 there are two fixed points: Delta_1 = 0.71096323986 and Delta_2 within 8.704*^-64 of 1.

**B. Observational comparison.** No data enter. The present solution (Delta_0 = 0.644924931) moves monotonically to Delta_1 with D > 0 throughout; Delta_1 is attracting for the self-consistency map (|1 - D| = 0.007343) and Delta_2 repelling. E^2 approaches E_inf^2 = 0.69670918403 as Om a^-3/D(Delta_1), verified at a = 1e4 to 1e-6, and w_I -> -1.

**C. IHD implications.** Delta_1 depends only on L_log and zeta_I, not on Om, H0 or eps_I; H_inf = sqrt(8 pi G eps_I/3c^2) (1 - Delta_1^2)^(1/2)/Delta_1 depends only on eps_I, and E_eff* -> E0*/Delta_1. The L_log update D14.4-1 -> D16.1-1 shifts Delta_1 by 0.0000493.

**D. Open questions.** The DFCE late-time inputs (gamma_I(N), eps_L, B_L) are not specified at a = infinity; only the conditional statement 'C_g -> 0 and E_L -> 0 freeze f1' is available. Dynamical (perturbative) stability of the de Sitter state beyond the background self-consistency map requires the P-B1 sector.

**E. Validation status.** PASS: symbolic derivations, root isolation, asymptotic and stability checks pass; DFCE late-time inputs UNRESOLVED.

## Checks not passing

| check | status | detail |
|---|---|---|
| DFCE late-time inputs gamma_I(N), eps_L, B_L | UNRESOLVED | not specified in the de Sitter limit; Rev 7.1 eq (216) gamma_I = 0.1825 is for the wide-band benchmark 1 - eps_H = 29/50, not a = infinity |

## Files

- `IHD-DSI-001.wl` - headless script, the executed source of truth
- `IHD-DSI-001.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/approach.png`
- `figures/fixed_point_function.png`

Run: `../run_all.sh IHD-DSI-001` (or `wolframscript -file IHD-DSI-001.wl`).
