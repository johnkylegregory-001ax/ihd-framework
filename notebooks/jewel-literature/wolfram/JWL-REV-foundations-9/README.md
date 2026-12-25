# WL-REV-foundations-9 - Jewel Foundations Rev9 reproduced at 30 digits: kernels, admissibility, onset table, self-consistent branch, amplitude closure

Source: Jewel Accessibility Statistics - Foundations, Origins, and Applications, Revision 9 (14 August 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Foundations_Rev9.pdf, sections 1-16 (pp. 3-21).
Question: does every equation and every recomputable number printed in Rev9 hold under an independent extended-precision recomputation, and where does the corpus disagree with itself?

```text
Supplement: JWL-REV-foundations-9
Owner: Claude (Mathematica); Python reference and JWL-REF-000 read only
Jewel revision: Foundations Rev9 (14 Aug 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Foundations_Rev9.pdf
Corpus PDF sha256: 57faac04a507fad06680a9d17275d8046b6cd38cbbc0cfff756c328df3d7ab5f
Python reference: analysis/jewel/results.json (sha256 bffa5d4c7374ac9f6d8dbd1a6a34e2f8498405419eb38543aaf426773fb7d3b6)
Working precision: 30-60 digits (onset solver 40 digits, eps-parametrised)
Analysis status: EXECUTED
```

Validation status: **PASS** (checks OTHER 7, PASS 70, UNRESOLVED 5; cross-validation PASS 58).

## Findings

**A. Mathematical findings.** Discrepancies first (7, for the author). (1) Sec. 11.3: lambda < 0 is not inadmissible in general. The slope a reaches zero inside the domain only for |lam| >= g/[2(1 - g)]; below that y hits zero first and the law can be stable. At g = 0.7, lam = -0.5 and -1 (inside the printed test range) dPhi/dn < 0 on the whole domain. The stable band is lam_crit < lam < 0 with lam_crit = -0.205 (g = 0.3), -0.484 (g = 0.5), -1.14 (g = 0.7). This touches the bound 0 < lam and the in-branch sign falsifier (Secs. 13.5, 14, 21.1). (2) Sec. 11.5: Tr(S^dag S) is not phase-blind for three or more filters. With pairwise moduli fixed it depends on the Bargmann phase. (3) Sec. 12.2: small omega keeps a' > 0 on the whole domain (omega = 0.2, 0.5 at g = 1/2, |lam| = 1), so omega = 0 is not the unique stable case. (4) Sec. 9.4: g = 0.8, lam = 0.1 is still stable at eps = 1e-6 (onset at eps = 5.15e-18). The theorem holds; the stated numerical confirmation does not. (5) The Rev3 residue (chi <~ 0.8, 55%) in Secs. 8, 9.5, 19 and 21.1. (6) The '3-8' conservatism factor of chi_safe. (7) The location of the eq. 23 minimum: mu = 0.256, not 0.28; the minimum is flat and the value 0.35 stands. Everything else reproduces. Eqs. 1-44 were checked symbolically: the flow, Lemmas 1-3, the edge asymptotics, s*, chi_safe, the self-consistent branch, the conjugate pair, centering and the covariance law.

**B. Comparison with the corpus, literature or data.** Printed numbers reproduced: all 12 chi_c of Sec. 9.7 (3 d.p.), the Sec. 7.1 peak table, min chi_c = 0.3486 (eq. 23), the Rev3 range 0.54-1.37 (eq. 16; the extremes do not depend on the unprinted grid), ln 2 - 1/2, the lam bounds 1 and 3/2, the conjugate-pair turnovers 0.86 and 0.17, the Sec. 11.1 calibration 3/4 and Sec. 11.2 row 1, and the whole Sec. 13.6 benchmark: U = 4.4532 meV, k_B T = 6.6353 meV, x = 0.671133, J_I, lam, and y(1) exact/quadratic/HW. Python overlap: 6 chi_c, 3 a_max and 3 chi at onset agree. The onset n_c agrees with JWL-REF-000 to machine precision. Two independent implementations (JewelCore and the eps solver) agree to 1e-20. Not reproducible from the printed text: the fitted g = 0.7504 and Sec. 11.2 rows 2-3 (the fitted g is not printed; row 2 would need g of about 0.757), and the Rev3 median 0.8 (grid not printed; the median on a 9 x 7 grid is 0.902). The table's sign convention requires 'n^2 coefficient' c to mean y = 1 - g n - c n^2. Stale cross-references (Secs. 11.5/11.6 for 11.3/11.4, etc.) are editorial and listed in the steering file.

**C. Jewel implications.** For the minimal kernel use chi_safe (proved) or 0.35 (g >= 0.01); never 0.8. The self-consistent kernel stays unconditionally stable for lam > 0, but the claim that lam < 0 is excluded holds only for lam <= lam_crit(g). Near g ~ 0.7, a small negative amplitude, i.e. a law lying above Haldane-Wu, is thermodynamically admissible. So 'in-branch => below Haldane-Wu' is a theorem only together with lam > lam_crit excluded on other grounds. In the benchmark the chain closes lam g0 = J_I = x/2 for every g0 (checked symbolically). lam = 0.44742 needs the imported g0 = 3/4. The running-burden integration reproduces eq. 44 exactly.

**D. Open questions.** Open: (i) whether the Sec. 11.3 conclusion should be restated as lam > lam_crit(g), and what fixes lam_crit analytically; (ii) a closed form for chi_c and its g -> 0 limit (chi_c(1e-48) is still decreasing); (iii) whether the Sec. 11 ensemble average removes the Bargmann-phase term, which would rescue the numerical phase result; (iv) the omega bound omega < t*/n_max for the occupation sector; (v) g0 from orbital physics.

**E. Validation status.** PASS: 58 cross-validation rows and 82 checks (7 DISCREPANCY, 5 UNRESOLVED, no FAIL). Tolerances come from the printed digits: Common.wl, plus rounded2, oneSigPct and row1Lambda declared at the top of this script.

## Checks not passing

| check | status | detail |
|---|---|---|
| Sec. 9.4: 'at eps down to 1e-6 every lam > 0 turns positive' | DISCREPANCY | printed: every lam > 0 case (g in {0.3, 0.5, 0.8}, lam in {0.1, 0.5, 2}) turns positive by eps = 1e-6; recomputed: g = 0.80, lam = 0.10 has its onset at eps = 5.154e-18 and dPhi/dn = -317100 < 0 at eps = 1e-6; reason: onset depth scales like exp(-c/mu) with mu = lam (1 - g)/g = 0.025 here; the theorem itself is unaffected (dPhi/dn > 0 at eps = 1e-40) |
| Eq. 16: the Rev3 'chi_c ~ 0.8' was the median of an unprinted scan grid | UNRESOLVED | median on the 9 x 7 grid g = 0.1..0.9, lam = {0.05, 0.1, 0.2, 0.5, 1, 2, 5} is 0.902; the grid is not printed, so the median cannot be reproduced; the deepest onset on this grid lies at eps = 7.41e-79 (g = 0.9, lam = 0.05) |
| Sec. 9.6: 'conservative ... typically by a factor of 3-8' | DISCREPANCY | printed: chi_c exceeds chi_safe typically by a factor 3-8; recomputed: on the Sec. 9.7 table the ratio runs 1.38-7.40 with 7 of 12 entries below 3, and on the Rev3 grid it reaches 930 (small mu, where chi_safe ~ 0.19 mu); reason: wording; the proved guarantee chi <= chi_safe => stable is unaffected |
| Sec. 9.7: infimum of chi_c as g -> 0 (positive near 0.1, or zero) | UNRESOLVED | left open by Rev9; continuing the table: chi_c(1e-24), chi_c(1e-48) = 0.1064, 0.09072 (mu = 0.50); 0.2144, 0.1972 (mu = 2.0) - still decreasing |
| Eq. 23: location of the minimum 'mu ~ 0.28' | DISCREPANCY | printed: min chi_c ~ 0.35 at g = 0.01, mu ~ 0.28; recomputed: minimum 0.34861 at mu = 0.2563 (chi_c(0.01, 0.28) = 0.34927); reason: the minimum is flat (both values round to 0.35), so the printed location is that of an imprecise optimiser; the 0.35 threshold is unaffected |
| Rev3 residue: 'admissible domain chi <~ 0.8' and '~55% ceiling' (Sec. 8 eq. 16, C4 in Sec. 9.5, Sec. 19 table, Sec. 21.1 box) | DISCREPANCY | printed: the minimal kernel is admissible for chi <~ 0.8 and the deficit cannot exceed ~55%; recomputed: chi_c = 0.5457 at g = 0.1, mu = 0.5, and 0.3486 at g = 0.01, so the law is already unstable below 0.8; ceiling 29.4% on g >= 0.01; reason: Sec. 9.7 supersedes the Rev3 figure but these passages were not updated (known; steering file) |
| Sec. 11.3: 'lambda < 0 is thermodynamically inadmissible ... stability fails throughout lam in [-5, -0.5], g in {0.3, 0.5, 0.7}' | DISCREPANCY | printed: for lam < 0 the slope reaches zero before the domain ends and stability fails throughout the tested range, so 0 < lam is forced; recomputed: g = 0.70, lam = -0.50: y = 0 at n = 1.6271 before a = 0 at n = 6.667, max dPhi/dn = -1.741 < 0 on the whole domain; g = 0.70, lam = -1.0: y = 0 at n = 2.0735 before a = 0 at n = 3.333, max dPhi/dn = -0.7655 < 0 on the whole domain; the stable interval is lam_crit < lam < 0 with lam_crit = -0.2053 (g = 0.30), -0.4839 (g = 0.50), -1.136 (g = 0.70); reason: Lemma 2 makes a' < 0 necessary for instability, not sufficient, and a reaches zero inside the domain only when /lam/ >= g/[2(1 - g)]; the lower bound 0 < lam and the in-branch sign argument (Secs. 11.3, 13.5, 14, 21.1) need this restriction |
| Sec. 11.1 calibration: fitted g = 0.7504 at negligible overlap | UNRESOLVED | G, N range and fit window are not printed; the analytic value 3/4 is reproduced exactly above |
| Sec. 11.2 rows sigma^2 = 0.025, 0.1: implied lam from the n^2 coefficient | UNRESOLVED | at g = 3/4 the rows give lam = -10.83 and -28.37 against printed -11.1 and -25.7; the fitted linear coefficient is not printed. Back-solving gives g = 0.7591 and 0.7074 (row 2 needs g > 0.7504, the zero-overlap calibration, even with all rounding allowed); c/sigma^2 = 38.6, 40.6, 26.6 |
| Sec. 11.5 / Sec. 14 'dimension observable is phase-blind: Tr(S^dag S) depends on /<phi_i/phi_j>/^2 only' (graded proved) | DISCREPANCY | printed: Tr(S^dag S) depends on /<phi_i/phi_j>/^2 only, so phases cannot enter; recomputed: three kappa = 1/2 filters in C^3 with all pairwise moduli fixed at {1/2, 1/2, 2/5} give Tr(S^dag S) = (1803 - 90*Cos[psi])/1600 while the Bargmann invariant <1/2><2/3><3/1> = E^(I*psi)/10 (values 1.07062 at psi = 0 and 1.18312 at psi = pi); reason: for N >= 3 the trace contains Re of triple products, a geometric phase; N = 2 is phase-blind (check above). The negative numerical result may stand; the structural reason, and the Sec. 12 relocation argument built on it, need restating |
| Sec. 12.2: the turnover n = t*/omega (t* = root of cos t = t sin t) is independent of g and /lam/; phi = 0 is implied, not stated | UNRESOLVED | t* = 0.8603335890; with phi != 0 the turnover moves (phi is not printed for the quoted values) |
| Sec. 12.2 / Sec. 14: 'omega = 0 is the only case with a' > 0 throughout the domain' (graded proved) | DISCREPANCY | printed: any oscillatory kernel forfeits unconditional stability; recomputed at g = 1/2, /lam/ = 1, phi = 0: omega = 0.20: domain ends at n = 1.4708 before the turnover n = 4.302, min a' = 0.2179 > 0, max dPhi/dn = -2.304; omega = 0.50: domain ends at n = 1.5091 before the turnover n = 1.721, min a' = 0.05293 > 0, max dPhi/dn = -2.238; reason: a' < 0 needs omega n ~ t* inside the domain, so the occupation-sector condition is omega < t*/n_max, not omega = 0 |

## Files

- `JWL-REV-foundations-9.wl` - headless script, the executed source of truth
- `JWL-REV-foundations-9.nb` - editable notebook generated from the script
- `results.json`, `verification_report.md`
- `figures/onset_chi_c_vs_g.png`
- `figures/negative_lambda_stability.png`

Run: `../run_all.sh JWL-REV-foundations-9`.
