# WL-REV-closure-4 - Closing the Jewel Amplitude, Rev4 (12 Aug 2026): running-depth closure, rank-1 calibration, Frechet-log response, centering theorem, gate covariance law, localized-orbital benchmark and multi-sector response geometry

Source: Closing the Jewel Amplitude - current-to-interaction and accessibility-sector closure, Revision 4 (12 August 2026, 28 pp.), corpus/jewel-statistics/notes/IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf, eqs. (1)-(199) in Parts I-IV. Foundations Rev9 Sec. 13 restates the chain (JWL-REV-foundations-9).
Question: are the closure identities exact as printed, do the benchmark, calibration and six-mode numbers follow from their stated inputs, and which Part IV statements are theorems, which are conditional and which are left open?
Random matrices below (SeedRandom[20261026]) are test inputs for operator identities, not corpus values.

```text
Supplement: JWL-REV-closure-4
Owner: Claude (Mathematica)
Jewel revision: Closing the Jewel Amplitude, Revision 4 (12 Aug 2026): current-to-interaction and accessibility-sector closure
Corpus PDF: corpus/jewel-statistics/notes/IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf
Corpus PDF sha256: 465e03befb78e40708119c45384f4cb7ffa14e5b89077df058b063d32a4b822b
Related supplements: JWL-REV-foundations-9 (Rev9 Sec. 13 restatement), JWL-REF-000 (core)
Test-state seed: SeedRandom[20261026] (test inputs, not corpus values)
Analysis status: EXECUTED
```

Validation status: **PASS** (checks OTHER 1, PASS 75, UNRESOLVED 6; cross-validation PASS 31).

## Findings

**A. Mathematical findings.** One discrepancy for the author (Sec. 38, wording and scope): eq. 180 gives A = (J - J^T)/2 with A_ij = (beta_T/2)(c_i - c_j), c_j = sum_a p_a U_aj. So a reciprocal (symmetric) commuting model has A = 0 only when the p-weighted column means are equal, e.g. the eq. 182 sector at p_i = 1/G. Centring alone produces A != 0 otherwise, so 'A != 0 indicates nonreciprocity' needs that artefact removed first. The algebraic chain is exact. The running-depth closure (eqs. 2-10) gives lambda = D'(0)/g0 with D2 entering first at n^3, and JewelCore's self-consistent law has the same dilute form. The current route (eqs. 20-26) splits exactly into boundary, local-rate and redistribution terms, and the last vanishes for uniform Gamma_I. The rank-1 algebra (eqs. 31-55) holds, including M = exp(-D Pi/2), and M is not a projector for 0 < kappa < 1. The Frechet-log response agrees three ways on a noncommuting 5-level test state: spectral divided differences (eq. 140), s-quadrature (eq. 63) to 0 (below working accuracy 1e-39), and a central difference of -ln rho to 1.9e-39. Centering (eqs. 103, 154-156) holds to 0 (below working accuracy 1e-58). The Gibbs response K'_0 = beta_T (V - <V>) holds for noncommuting H0, V. The gate covariance law, J_I[I] = 0, the complement balance and eq. 171 are exact. Two refinements are new. (i) The coincidence of the kappa'(0) and -f'(0) bounds at 7/32 ('as it must', Sec. 6) holds only at kappa0 = 1/2. (ii) Eq. 168 needs |phi> to be a reference eigenmode: off an eigenmode the trace current and <phi|K'|phi> differ (-2.932 vs -4.149). In the benchmark the small-loss estimator eq. 47 equals (G/g0) tanh(x/2G), with O(1/G^2) error, while eq. 46 carries the O(1/G) term x^2/(6G).

**B. Comparison with the corpus, literature or data.** Reproduced from printed inputs: g0 = 3/4, the bounds 7/6, 7/8 and 7/32 = 0.21875 (eqs. 40-44), the full Sec. 30 table (U = 4.453200 meV, k_B T = 6.635347 meV, x = 0.6711329, J_I = 0.3355665, lambda = 0.4474219, kappa' = 0.0838916), y(1) = 0.2088186 exact and 0.2080542 quadratic, eqs. 146-153 symbolically, and the eq. 189 coefficients 0.015, 0.355, 0.575 and 0.085 exactly. The six-mode counts in the Sec. 31 box hold: two negative, two inside (0, 7/8] and two above it. Equal p_i are impossible because sum J_i = 2.39. Under centring, weights exist that keep the four-mode subspace admissible (J_P = 0.8750) and others that violate it (J_P = 1.170), so the scan's verdict needs its unprinted p_i. Cross-checks: the Rev9 Sec. 13 benchmark values in JWL-REV-foundations-9 agree to 1e-9 relative. The eq. 39 bound is where JewelCore's marginal slope reaches 1 (g = 3/4) and where the Python solver's stored a_max = 1 (g = 1/2, lambda = 3/2). JWL-REF-000 has no closure quantities.

**C. Jewel implications.** The note's hierarchy stands: lambda is a derived readout, J_I = D'(0) comes from a stated accessibility map, and the benchmark closes U -> rho'_0 -> K'_0 -> J_I -> lambda without inserting lambda. Two limits are worth keeping in view. The benchmark imports g0 = 3/4 through D0 (eq. 151). The model fixes only J_I = x/2, so lambda = 0.44742 is conditional on the Rev8 calibration. Centring (eq. 156) makes a nonzero current necessarily sector-relative, and whether a gate is admissible depends on the baseline weights, not on the modal J_i alone (six-mode result). The Sec. 38 circulation reading needs a centring-free definition of A before any nonzero A can be attributed to nonreciprocity or noncommutation. The lower sign lambda > 0 is quoted from Rev8. Its standing follows the open Foundations Rev9 Sec. 11.3 discrepancy (stable band of small negative lambda).

**D. Open questions.** Open: a system modelled both as a projector trace and as a leakage current, to test eqs. 30/84; a physical E_acc(n) with rho(n) to test eq. 175 (fixed gates fail it trivially, since R_acc = 0); the p_i of the six-mode review scan; and the review's own test model behind 8.8e-10 and 3e-11. Also open: the BCH/Duhamel calculation for A (Sec. 38), using a centring-free antisymmetric part; and a universal construction of E_acc (the note's OPEN item).

**E. Validation status.** PASS: 31 cross-validation rows and 82 checks (1 DISCREPANCY, 6 UNRESOLVED, no FAIL). Tolerances: rounded3/rounded5/exact from Common.wl for printed values; relative 1e-9 against JWL-REV-foundations-9 (epsilon0 version); fixed thresholds 1e-40 (spectral identities at 60 digits), 1e-30 (central differences) and 1e-20 (40-digit quadrature) for test-state identities, all declared at the top of the script. Test states are seeded and labelled as test inputs.

## Checks not passing

| check | status | detail |
|---|---|---|
| Sec. 31 box: the J_I of the review scan's gates (needs the six p_i, not printed) | UNRESOLVED | eq. 189 is a condition on the p_i; with eq. 156 imposed both outcomes occur (row above), so the scan's admissibility cannot be decided from the note |
| Eq. 175 in a physical model (needs a stated E_acc(n) together with rho(n)) | UNRESOLVED | the note gives no model with both; listed as conditional/open in Sec. 41 |
| Sec. 38: 'in reciprocal commuting models the centered response is symmetric and A = 0' | DISCREPANCY | printed: reciprocal commuting => A = 0, so A != 0 signals nonreciprocity; recomputed: eq. 180 gives A_ij = (beta_T/2)(c_i - c_j), c_j = sum_a p_a U_aj. The symmetric (reciprocal) U = [[1,2,0],[2,1,0],[0,0,1]] at p_i = 1/3 has A_13 = 0.3333 beta_T != 0; the eq. 182 model has A = 0 at p_i = 1/G (max /A/ = 0) but A_12 = 0.1250 beta_T at p = (1/2, 1/3, 1/6) (U = 2, W = 1/2). Reason: column centring alone makes J non-symmetric unless the p-weighted column means are equal, so A != 0 does not by itself indicate nonreciprocity |
| Sec. 38 / eq. 186: A as an oriented accessibility circulation (BCH/Duhamel commutator calculation) | UNRESOLVED | HYPOTHESIS in the note's own ledger (Sec. 40); not derived there |
| Eqs. 30, 84: current-trace and current-modular consistency (needs one system modelled both as a projector trace and as a leakage current) | UNRESOLVED | no such joint model is given; Sec. 17 makes it a precondition for inserting lambda into the occupation curve |
| Sec. 29 box: the review's 8.8e-10 (V_c) and 3e-11 (eq. 103) agreements | UNRESOLVED | its test model is not printed; on the test states here the spectral form agrees with quadrature to 0 (below working accuracy 1e-39) and eq. 103 holds to 0 (below working accuracy 1e-58) |
| Eq. 39 lower bound lambda > 0 and Sec. 14.1 'DeltaV < 0 conflicts with admissibility' (inherited from Rev8 / Foundations Rev9 Sec. 11.3) | UNRESOLVED | JWL-REV-foundations-9 records a DISCREPANCY for the parent claim (a stable band lambda_crit(g) < lambda < 0); this note only quotes it, so it is not re-listed here and follows the author's decision on that item |

## Files

- `JWL-REV-closure-4.wl` - headless script, the executed source of truth
- `JWL-REV-closure-4.nb` - editable notebook generated from the script
- `results.json`, `verification_report.md`
- `figures/benchmark_available_fraction.png`
- `figures/benchmark_current.png`
- `figures/estimator_convergence.png`

Run: `../run_all.sh JWL-REV-closure-4`.
