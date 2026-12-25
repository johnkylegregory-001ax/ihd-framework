# WL-REV-heii-note - He II accessibility-response working note (14 Aug 2026): critical endpoint, GPS response, Taylor inversion, running exponent and the internal consistency of the printed numbers

Source: Superfluid He II and Condensate Accessibility-Response Diagnostics, working note of 14 August 2026 (29 pp.), corpus/jewel-statistics/Jewel_HeII_Accessibility_Response_Working_Note_Aug2026.pdf, sections 1-13. The note has no numbered equations, so equations are cited by section. It is the provenance note for Jewel Rev10 (He II), not a canonical revision.
Question: which of the note's relations are exact, which printed numbers follow from other printed numbers, and which need the paired QMC or 24-bar data that the note does not print?

```text
Supplement: JWL-REV-heii-note
Owner: Claude (Mathematica)
Jewel revision: He II accessibility-response working note, 14 Aug 2026 (provenance for Jewel Rev10)
Corpus PDF: corpus/jewel-statistics/Jewel_HeII_Accessibility_Response_Working_Note_Aug2026.pdf
Corpus PDF sha256: 8fcc209e679c61e5d5a4f9f12e5cf960261729753853931a81fc06ee84a36d53
Related supplements: JWL-REV-heii-10 (Rev10 depths), JWL-REV-foundations-9 (core)
Analysis status: EXECUTED
```

Validation status: **PASS** (checks OTHER 1, PASS 41, UNRESOLVED 6; cross-validation PASS 30).

## Findings

**A. Mathematical findings.** One discrepancy, minor, for the author: the Sec. 11 table a_MLE(tau) is not the line a = 2.51 - 1.30 tau printed with it. The six entries need a slope in [-1.292, -1.275], and -1.30 +- 0.005 is excluded by the 0.25 K and 2.00 K rows together. a1 is far inside its own 68% interval, so no physics conclusion changes. The exact layer holds. 3D-XY power laws give p_eff = 2 beta/nu for any amplitudes. The GPS fixed-T ratio and the full trajectory formula for p_eff^GPS are exact. The deformation A_c = 1 - t^a (1 - A_s) is GPS at a = 1 and gives A_c = A_s at a = 0. The inversion a_eff returns a exactly. The truncations S_N and their a-derivatives S_a match the Taylor series. The first-order minimiser a_1* is the stationary point, and nu_R = f0 p_R^2/(3 m k_B T_lambda) follows from GPS and is T-independent. The Sec. 8 theorem was confirmed in both directions. For constant a = 1, 2.27 and 7, p_eff - 1 = a (1 - nu)/nu tau^(1 - nu) -> 0. The leading form of a_eff tends to -infinity, and the exact form is below -1e15 at tau = 1e-60. Two consistency results are new. (i) The Sec. 3 table follows dilute Landau asymptotics: its three low-T pairs each imply a roton gap of 8.73, 8.71 and 8.72 K. (ii) The pivot, the correlation and a_p's error imply sigma_a1 = 1.91, which matches the printed 68% profile half-width 1.925.

**B. Comparison with the corpus, literature or data.** Reproduced from other printed numbers: p_crit = 1.03796, 2 beta - nu = 0.0255, 1/(2 beta - nu) = 39.2, nu - 1 and 2 beta - 1, nu_R = 0.47 and 0.51, the 0.56 K crossover, both AICc values (they fix k = 1 and k = 2), the weighted mean 1.12 (inverse-variance from the 68% half-widths), the 0.07% Taylor convergence, each a_MLE(tau) row separately (within the rounding of a0 and a1) and a_p = 2.24, and the Fig. 14 and Fig. 17 values. One T_lambda (2.176795-2.176803 K, i.e. the SVP 2.1768 K) reproduces all nine tau. tau_p ~ 0.209 and T_p ~ 1.723 agree only if tau_p is in [0.2085, 0.20870]. Against Rev10: n0(0) = e^-D_Q gives 0.0715 +- 0.0006 at SVP and 2.80 +- 0.20% at 24 bar, as the note prints. Jointly, though, the six table rows fit one line only with slope -1.292 to -1.275, not -1.30 (the discrepancy above). The table line and a_p = 2.24 at tau_p ~ 0.209 are consistent. Plausibility only: the independent-Gaussian reading of the two 68% intervals gives P(p_data < p_GPS) = 0.957-0.966, against 0.966. The Sec. 1 and Sec. 9 medians together imply rho_s/rho ~ 0.79 and 0.45 at 1.65 and 2.00 K. Not recomputable (data not printed): the Sec. 3 fractions themselves, the Sec. 6 fits, the 24-bar raw MLE and the narrowing numbers, the Sec. 10 minimisers, the Sec. 11 Monte Carlo, and the headline p_eff values. A Gaussian with the implied sigma_a1 gives P(a1 < 0) = 0.75-0.78, not 0.845, so the MC distribution is not Gaussian. The six-point a_MLE is printed as 2.26 and as 2.27; both are possible only at 2.265.

**C. Jewel implications.** The note adds no Jewel law, and its grades stand: the 0.966 ordering is a hint, a ~ 2.3 is a compression, a1 < 0 is not required, and a ~ 7 at 24 bar is a heterogeneous construction. The checks here make the hard constraint concrete. No constant deformation exponent can survive to T_lambda: p_eff -> 1 at rate tau^0.328, while 3D-XY needs 1.038. The sign change of a_eff is set by tau_* = (B_c/B_s)^-39.2, so it cannot be located from non-asymptotic ratios. A single 68% interval of B_c/B_s moves tau_* by 1.7 decades. p_eff = J_c/J_s is exact only under a shared occupation coordinate, which is an assumption (Sec. 12.3). The Jewel reading therefore rests on that assumption and on the GPS gap, not on a fitted exponent.

**D. Open questions.** Open (Sec. 13 order): dense paired n0, rho_s from 1.7 to 2.15 K (sign and curvature of a1); correction-to-scaling fits for A_c and A_s; intermediate pressures; the n0-alpha2 covariance at 24 bar; and raw-sample OBDM tests. Printing the six paired QMC points, T_lambda, the weights w_i and the 24-bar inputs would make Secs. 6, 10 and 11 reproducible. The one-line roton check (Delta ~ 8.7 K from the Sec. 3 table) is a cheap guard on any re-digitised dispersion. Note that the plateau window (1.4-2.0 K) lies above 1.3 K, where the dilute Landau forms already fail (the 1.0-1.3 K pair gives 7.87 K).

**E. Validation status.** PASS: 30 cross-validation rows and 48 checks (1 DISCREPANCY, 6 UNRESOLVED, no FAIL). Tolerances follow the printed digits and are declared at the top of the script (rounded1/2, n0 from D_Q, linear and pivot for a(tau), figure readings). Cross-checks: Rev10 depths (JWL-REV-heii-10). analysis/jewel/results.json and JWL-REF-000 have no He II quantities, so they do not overlap.

## Checks not passing

| check | status | detail |
|---|---|---|
| Sec. 3 table: reproduction from the measured Landau dispersion (Godfrin et al.) | UNRESOLVED | the dispersion is not printed. Plausibility, dilute linear-phonon + parabolic-roton model with external SVP parameters, roton-side fraction: 0.50 K: 0.143-0.182 (printed 0.196); 0.60 K: 0.573-0.633 (printed 0.663); 0.80 K: 0.933-0.945 (printed 0.953); 1.0 K: 0.978-0.982 (printed 0.985); 1.3 K: 0.990-0.992 (printed 0.992). The temperature dependence fixes the gap (check above); the overall phonon/roton weight depends on the dispersion the note used |
| Secs. 1, 6, 12.1: the six-point a_MLE printed as ~2.26 (Sec. 1), 2.27 (Sec. 6) and ~2.3 (Sec. 12.1) | UNRESOLVED | 2.26 and 2.27 are both roundings of one value only if a_MLE = 2.265 (the shared rounding boundary); otherwise one is a typo. The MLE needs the six paired QMC points, which are not printed |
| Sec. 7: raw 24-bar MLE a ~ 8, the 29% narrowing change and the per-condensate 2.83x | UNRESOLVED | need the Diallo et al. points, their n0-alpha2 fit covariance and the SVP width series, none printed (Sec. 13 tests 4-5) |
| Sec. 10 table: the minimisers 1.8053, 2.1467, 2.1236, 2.1224, 2.1222 themselves | UNRESOLVED | need A_c,i, A_s,i and w_i at 1.40, 1.65, 2.00 K (paired QMC, not printed); Sec. 9 prints only A_c/A_s = 1.045, 1.098, 1.243. The three-point exact minimiser (2.1222) and the six-point likelihood MLE (2.27) are different estimators on different point sets |
| Sec. 11 (and Sec. 1 table): a(tau) = 2.51 - 1.30 tau vs the six tabulated a_MLE(tau) | DISCREPANCY | printed a0 = 2.51, a1 = -1.30 and a table it is said to generate; recomputed: the six rounded entries lie on one line only for a1 in [-1.292, -1.275] (a0 in [2.504, 2.510]); the 0.25 K (1.37) and 2.00 K (2.40) rows alone need a1 >= -1.2935, outside -1.30 +- 0.005. The printed coefficients give 1.359, 1.509, 1.807, 2.046, 2.195, 2.404 (table 1.37, 1.52, 1.81, 2.05, 2.20, 2.40). Reason: the table and the quoted coefficients are not the same line; the table's slope is about -1.28. The note writes the line as 'approximately a(tau) = 2.51 - 1.30 tau', but no unrounded a0, a1 that round to 2.51, -1.30 reproduce the table, so the table was produced from a different (likely unrounded or refitted) line; minor, a1 is far inside its 68% interval |
| Sec. 11: Monte Carlo P(a1 < 0) ~ 0.845 and median -1.45 | UNRESOLVED | needs the Monte Carlo itself. For comparison: a Gaussian with sigma 1.91 centred on -1.30 or -1.45 gives 0.752 or 0.776; the upper half of the profile interval gives 0.706. The printed 0.845 needs a sampling distribution narrower on its upper side than the profile likelihood |
| Secs. 1, 12.1: the local response 0.779 [0.696, 0.873] and GPS 0.942 [0.930, 0.957] themselves | UNRESOLVED | need the same-run 2026 QMC n0(T), rho_s(T) and their draws (Ref. 1), not printed |

## Files

- `JWL-REV-heii-note.wl` - headless script, the executed source of truth
- `JWL-REV-heii-note.nb` - editable notebook generated from the script
- `results.json`, `verification_report.md`
- `figures/a_eff_critical_inversion.png`
- `figures/running_exponent.png`
- `figures/tau_star_hypersensitivity.png`

Run: `../run_all.sh JWL-REV-heii-note`.
