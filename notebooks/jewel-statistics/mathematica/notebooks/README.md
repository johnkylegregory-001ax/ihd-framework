# Jewel Mathematica Notebook Sequence

These Wolfram/Mathematica notebooks are analytic companions to the Python
`JWL_*.ipynb` lane. Each row states whether it is only scaffolded or has an
auditable emitter record.

The lock file is `data/metadata/JWL_MATHEMATICA_SEQUENCE_LOCK.json`.

| Notebook | Role | Gate |
| --- | --- | --- |
| `JWL_M01_Definitions_and_Endpoint_Proofs.nb` | Definitions and BE/FD endpoint proofs. | Boundary recovery only; no experimental fit. |
| `JWL_M02_Haldane_Wu_Corridor_Proofs.nb` | Interior corridor monotonicity and occupation bounds. | Executed by Wolfram smoke path; proof artifacts passed. |
| `JWL_M03_Boundary_Limits_and_Series.nb` | Implicit boundary sensitivity and endpoint reprise. | Executed by Wolfram smoke path; boundary sensitivity passed. |
| `JWL_M04_Blind_Occupation_Likelihood.nb` | Blind occupation likelihood bridge. | Executed by Wolfram smoke path after the Python blind fit; no published alpha(T) comparison. |
| `JWL_M05_GEff_vs_T_Postfit_Comparison.nb` | Post-fit g_eff(T) comparison. | Compare only after blind fitting. |
| `JWL_M06_EOS_Symbolic_Consistency.nb` | EOS consistency checks. | Test EOS/occupation tension. |
| `JWL_M07_Pressure_and_Tan_Contact_Checks.nb` | Pressure and Tan-contact checks. | Preserve observable disagreements. |
| `JWL_M08_Jewel_Phase_Map_Checks.nb` | Phase-map checks. | Landscape, not proof of dynamic law. |
| `JWL_M09_Residual_Diagnostics.nb` | Residual diagnostics. | Residuals before extensions. |
| `JWL_M10_Minimal_Dynamic_Accessibility_Test.nb` | Minimal dynamic-accessibility tests. | No parameter explosion. |
| `JWL_M11_Hessian_and_Parameter_Degeneracy.nb` | Hessian, identifiability, and confidence contours for `T`, `mu`, and `g`. | Do not trust a fitted `g` until degeneracy is checked. |
| `JWL_M12_Jewel_Phase_Surface.nb` | Experimental/statistical surface `g_eff(T,gamma)`. | Phase landscape only; not a dynamic-law claim. |
| `JWL_M13_Residual_Analytic_Search.nb` | Constant-`g` residual structure search and minimal expansion tests. | No extra parameters until residual structure appears. |
| `JWL_M14_Dynamic_Jewel_Accessibility.nb` | Symbolic consequences of `g_J(T,rho,gamma,E,...)`. | Starts only after `JWL_M13` earns it. |
| `JWL_M15_Global_Closure_and_Falsifiers.nb` | Closure across occupation, EOS, pressure, and contact, ending with falsifiers. | Final claims require closure and falsifier status. |

Run the structural check from the project root:

```bash
pytest tests/test_mathematica_sequence_lock.py
```
