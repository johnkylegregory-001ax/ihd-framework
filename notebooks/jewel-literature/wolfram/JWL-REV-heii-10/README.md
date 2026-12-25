# WL-REV-heii-10 - Jewel Rev10 (He II) application layer: depth split, Jacobian, SCI identities and the internal consistency of the printed numbers

Source: Jewel Accessibility Statistics, Revision 10 - He II Quantum Accessibility Update (14 August 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Rev10_HeII_Update.pdf, sections 1-11 (pp. 3-14). Jewel Rev10 (He II), not cosmology Rev 10.
Question: which Rev10 statements are exact identities, which printed numbers follow from other printed numbers, and which depend on data the revision does not print?

```text
Supplement: JWL-REV-heii-10
Owner: Claude (Mathematica)
Jewel revision: Jewel Rev10 (He II), 14 Aug 2026, corpus/jewel-statistics/Jewel_Accessibility_Statistics_Rev10_HeII_Update.pdf
Corpus PDF sha256: 2f24fc3427a1c915e6c60c3637a5f41bed106087c51163c7ca9011e018188a2e
Core revision: Foundations Rev9 (see JWL-REV-foundations-9)
Analysis status: EXECUTED
```

Validation status: **PASS** (checks PASS 22, UNRESOLVED 8; cross-validation PASS 7).

## Findings

**A. Mathematical findings.** No discrepancy was found in Rev10. The exact layer holds: D_total = D_Q + D_T, D_T(0, P) = 0, the lower-triangular Jacobian (its eigenvalues ignore d_p D_T and its singular values do not, which is the stated reason to use the SVD), n_x and n_xx, the mixed-derivative expansion of eqs. 14-15, the Bose entropy integrand, and the chiral-ratio algebra (R -> 1/R, chi -> -chi, |chi| < 1, isotropic null N+ = N-, chiral SCI null). One structural result is new: if only q_R(P) moves, d^2 n_B/du dp is exactly odd about q_R, and the q^2 weight of eq. 17 then makes R_chi,SC > 1. The printed R = 0.845 < 1 therefore comes from the even admixture of Delta_R(P), T_lambda(P) and mu_R(P), as the Fig. 8 caption says.

**B. Comparison with the corpus, literature or data.** Reproduced from other printed numbers: Delta D_Q = 0.938, d_p D_Q = 0.794 +- 0.194 (24 x 0.0331 +- 24 x 0.0081), the 91.6% cancellation (eqs. 20-21), and chi_SC = -0.084 from R = 0.845 (eq. 29). Eqs. 20-21 and eq. 29 are mutually consistent under the bipolar sign structure of Fig. 6: chi_SC = int sigma/int |sigma| = -0.08400 and R = 0.8450. The endpoint secant 0.938 agrees with the fitted slope (0.74 sigma), but the eq. 7 intercept sits 3.9 sigma above D_Q(SVP), so unprinted points drive the fit. Not recomputable: u_x, d_p D_T, the S_R/S table, eqs. 20-22, the odd fraction, the dipole factor 3.3 and the one-at-a-time weights. These need the condensate series, the measured dispersion and the pressure derivatives of Delta_R, q_R, mu_R and T_lambda, none of which is printed. A Landau phonon + parabolic-roton model with external SVP parameters reproduces the shape and the crossing of 1/2 between 0.9 and 1.0 K. The printed table lies above the band at every T by 0.017-0.028 (see the check and the figure), as expected if the measured dispersion has a softer roton or more phase space than the parabola. This is plausibility, not reproduction.

**C. Jewel implications.** Rev10 changes no Rev9 law. Its depths use Rev9's D = -ln f with f = n0, and additivity is Rev9's 'depth composes additively'. Keep the evidence grades attached. 'Roton-dominant SCI' stays open until K_D is constrained. Eq. 29 is a spectral precursor, not a chirality measurement. The odd-fraction bound (<= 0.923) is a consequence of eqs. 20-21, not independent evidence.

**D. Open questions.** Open (Sec. 11 list): K_D from OBDM data; intermediate-pressure n0 to test u_x(P); the temperature-dependent dispersion above ~1.3 K. Note that the SCI window u = 0.65-0.90 lies at T of about 1.41-1.96 K at SVP (and near 1.3 K and above at 12 bar), so the kernel-free SCI numbers are themselves extrapolations of the fixed dispersion. Also open: the vortex-sector test for R_chi^(R), covariance-aware fits, and 3D-XY matching. Printing D_T(u, p), the pressure derivatives and the crossover criterion would make eqs. 20-29 and u_x reproducible.

**E. Validation status.** PASS: 7 cross-validation rows and 30 checks (0 DISCREPANCY, 8 UNRESOLVED, no FAIL). Tolerances are derived from the printed digits and declared at the top of the script (slope, cancel, chiFromR, bipolarChi, bipolarR).

## Checks not passing

| check | status | detail |
|---|---|---|
| Eq. 7: weighted pressure fit (sparse series, weights not printed) | UNRESOLVED | the fit is not reproducible from the printed endpoints: at P = 0 it gives 2.669, 3.88 sigma above D_Q(SVP) = 2.638 +- 0.008; at 24 bar it gives 3.463, -1.59 sigma from 3.576 +- 0.071. Unprinted intermediate points, or weights other than 1/sigma^2, must drive it (Fig. 1 calls it a 'baseline trend') |
| Sec. 1 / Fig. 3: crossover u_x ~ 0.697 (SVP), ~0.790 (24 bar) and the sign d_p D_T < 0 | UNRESOLVED | model-assisted (Sec. 10); the endpoint-interpolated D_T(u, p) is not printed and the crossover criterion is not stated. If it is theta = 45 degrees, the condition is (d_u D_T)^2 = (d_p D_Q)^2 + (d_p D_T)^2 |
| Sec. 5 table S_R/S: reproduction from the 'measured low-temperature dispersion' | UNRESOLVED | the dispersion is not printed. Plausibility with a Landau phonon + parabolic-roton model (external SVP parameters, eq. 16 integrated): band 0.80 K: 0.212-0.251 (printed 0.268); 0.90 K: 0.378-0.427 (printed 0.453); 1.0 K: 0.529-0.577 (printed 0.605); 1.1 K: 0.643-0.684 (printed 0.711); 1.2 K: 0.723-0.757 (printed 0.780); 1.3 K: 0.778-0.806 (printed 0.825); max /printed - band edge/ outside the band 0.028 |
| Eq. 19: 12-bar roton parameters (Delta_R = 0.679 meV, q_R = 2.007 1/A, mu_R = 0.0975) and their pressure evolution | UNRESOLVED | the pressure derivatives of Delta_R, q_R, mu_R and T_lambda(P) that eq. 17 needs are 'measured' but not printed, so eqs. 20-22, 29 and Figs. 6-9 cannot be recomputed; Delta_R = 7.879 K |
| Sec. 6: cancellation 90-94% over u = 0.65-0.90; Sec. 7: dipole grows by ~3.3 from u = 0.65 to 0.90; Sec. 7: one-at-a-time weights | UNRESOLVED | need the unprinted pressure evolution; read off Fig. 7, M1 ~ 1.50e-4 at u = 0.65 and ~4.97e-4 at u = 0.90 (ratio ~3.3, figure reading only) |
| Eqs. 20-21 vs 29 under the bipolar reading: Fig. 9 shows sigma_even(0) ~ 4.5e-4 > 0, so sigma(q_R) > 0 and a thin positive sliver lies below q_R | UNRESOLVED | the sliver ends where sigma_odd = sigma_even (dq ~ 0.006 1/A by figure reading). By that reading it would shift chi_SC by about -0.002 and R by about -0.003, more than the rounding of eqs. 20-21 (0.0004 in chi). The printed R = 0.845 equals the exactly-bipolar value 0.8450, so either the sliver is smaller than the figure reading suggests or eq. 29 used the same split; the printed material cannot decide this |
| Sec. 8: odd absolute fraction ~0.88-0.90 over u = 0.65-0.90 | UNRESOLVED | the fraction is not defined in print. If it is O/(O + E) with O = int /sigma_odd/, E = int /sigma_even/ (over dq > 0), the bipolar algebra gives E/O >= /int sigma//int /sigma/ = 0.0840 at u = 0.80, so the fraction is <= 0.9225, which the printed 0.88-0.90 respects |
| Sec. 1, 9, 10: R_chi^(R) != 1 in vortical He II (open experimental target) | UNRESOLVED | not measured; Rev10 records the equilibrium null (R = 1) and no outcome |

## Files

- `JWL-REV-heii-10.wl` - headless script, the executed source of truth
- `JWL-REV-heii-10.nb` - editable notebook generated from the script
- `results.json`, `verification_report.md`
- `figures/roton_entropy_fraction.png`

Run: `../run_all.sh JWL-REV-heii-10`.
