# Jewel cross-validation

Each row compares the 30-digit Mathematica value with an independent implementation (the Python Jewel solver, Codex or Kiro outputs, or a corpus table). Tolerances were fixed in `Common.wl` before any comparison was run; a disagreement stays FAIL with both values.

Rows: 191 (PASS 191).

| supplement | quantity | reference | reference_value | mathematica | difference | tolerance | status |
|---|---|---|---|---|---|---|---|
| JWL-REF-000 | HW solver vs closed form, max abs error (Python) | zero | 0.0 | 2.0261570199409107e-14 | 2.0261570199409107e-14 | abs 1.e-12 | PASS |
| JWL-REF-000 | chi_c (g = 0.1, mu = 0.5) | python | 0.5457 | 0.5456799673153812 | -2.0032684618829388e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.1, mu = 0.5) | corpus Rev9 | 0.546 | 0.5456799673153812 | -0.0003200326846188294 | abs 0.000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.1, mu = 2.) | python | 0.7502 | 0.7502378251117362 | 3.782511173622251e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.1, mu = 2.) | corpus Rev9 | 0.75 | 0.7502378251117362 | 0.0002378251117362225 | abs 0.000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.01, mu = 0.5) | python | 0.3778 | 0.3778110317130521 | 1.103171305208532e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.01, mu = 0.5) | corpus Rev9 | 0.378 | 0.3778110317130521 | -0.00018896828694791467 | abs 0.000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.01, mu = 2.) | python | 0.5375 | 0.5374504250345323 | -4.957496546767461e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.01, mu = 2.) | corpus Rev9 | 0.537 | 0.5374504250345323 | 0.0004504250345323254 | abs 0.000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.001, mu = 0.5) | python | 0.2921 | 0.2921362065947214 | 3.62065947213832e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.001, mu = 0.5) | corpus Rev9 | 0.292 | 0.2921362065947214 | 0.0001362065947213832 | abs 0.000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.001, mu = 2.) | python | 0.4324 | 0.4324053707281743 | 5.3707281742958026e-06 | abs 0.0000505 | PASS |
| JWL-REF-000 | chi_c (g = 0.001, mu = 2.) | corpus Rev9 | 0.432 | 0.4324053707281743 | 0.0004053707281742958 | abs 0.000505 | PASS |
| JWL-REF-000 | self-consistent unstable cases in the 133-point scan | python | 0.0 | 0 | 0.0 | abs 0. | PASS |
| JWL-REF-000 | sc lambda=0.5: saturation occupation | python | 1.65685 | 1.6568542494923801 | 4.249492380195207e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=0.5: n(x = 0) | python | 0.79907 | 0.7990703025281402 | 3.0252814013386474e-07 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=0.5: n/n_HW at x = +2 | python | 0.99661 | 0.9966140061943843 | 4.006194384361933e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=0.5: n/n_HW at x = 0 | python | 0.89339 | 0.8933877576271217 | -2.2423728783006933e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=0.5: n/n_HW at x = -6 | python | 0.8282 | 0.828195645390371 | -4.354609628947516e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=0.5: max marginal slope a(n_max) | python | 0.70711 | 0.7071067811865476 | -3.2188134524755993e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: saturation occupation | python | 1.4641 | 1.4641016151377546 | 1.615137754587055e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: n(x = 0) | python | 0.73519 | 0.7351912170376909 | 1.2170376909058696e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: n/n_HW at x = +2 | python | 0.99328 | 0.9932782510275258 | -1.7489724742818051e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: n/n_HW at x = 0 | python | 0.82197 | 0.8219687688785392 | -1.2311214607840974e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: n/n_HW at x = -6 | python | 0.73124 | 0.7312351897530411 | -4.810246958860054e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.: max marginal slope a(n_max) | python | 0.86603 | 0.8660254037844386 | -4.596215561353237e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: saturation occupation | python | 1.33333 | 1.3333333333333333 | 3.3333333333333333e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: n(x = 0) | python | 0.68772 | 0.687715316446899 | -4.683553100967295e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: n/n_HW at x = +2 | python | 0.98999 | 0.9899913270235463 | 1.327023546318594e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: n/n_HW at x = 0 | python | 0.76889 | 0.7688890983715226 | -9.016284773113964e-07 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: n/n_HW at x = -6 | python | 0.66504 | 0.6650375113582301 | -2.488641769871402e-06 | abs 5.05e-6 | PASS |
| JWL-REF-000 | sc lambda=1.5: max marginal slope a(n_max) | python | 1.0 | 1.0 | 0.0 | abs 5.05e-6 | PASS |
| JWL-REF-000 | min lambda=0.5: jump x_t (exact tie vs grid) | python | -1.18 | -1.1804314791482895 | -0.0004314791482895745 | abs 0.001 | PASS |
| JWL-REF-000 | min lambda=0.5: n just above jump (at the grid x) | python | 1.6599 | 1.6598756351602062 | -2.4364839793898107e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: chi at jump (at the grid x) | python | 0.4708 | 0.47082665614600505 | 2.665614600503346e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: instability onset n_c | python | 1.8232 | 1.8232192946086179 | 1.9294608617801595e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: chi at onset | python | 0.7572 | 0.7571914001956443 | -8.599804355683115e-06 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 1000, x = x_t + 0.05 | python | 1.609 | 1.609 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 1000, x = x_t - 0.05 | python | 1.998 | 1.998 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 10000, x = x_t + 0.05 | python | 1.6112 | 1.6112 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 10000, x = x_t - 0.05 | python | 1.9999 | 1.9999 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 100000, x = x_t + 0.05 | python | 1.6114 | 1.61139 | -1e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=0.5: exact counting n, G = 100000, x = x_t - 0.05 | python | 2.0 | 1.99999 | -1e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: jump x_t (exact tie vs grid) | python | -0.94 | -0.9402965871362763 | -0.00029658713627623944 | abs 0.001 | PASS |
| JWL-REF-000 | min lambda=1.: n just above jump (at the grid x) | python | 1.3545 | 1.3544798169831005 | -2.018301689959372e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: chi at jump (at the grid x) | python | 0.4536 | 0.45360607399176317 | 6.073991763173471e-06 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: instability onset n_c | python | 1.628 | 1.628033039867507 | 3.3039867507019e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: chi at onset | python | 0.8681 | 0.8680809061277692 | -1.9093872230742363e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 1000, x = x_t + 0.05 | python | 1.312 | 1.312 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 1000, x = x_t - 0.05 | python | 1.998 | 1.998 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 10000, x = x_t + 0.05 | python | 1.3133 | 1.3133 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 10000, x = x_t - 0.05 | python | 1.9998 | 1.9998 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 100000, x = x_t + 0.05 | python | 1.3135 | 1.31345 | -5e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.: exact counting n, G = 100000, x = x_t - 0.05 | python | 2.0 | 1.99998 | -2e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: jump x_t (exact tie vs grid) | python | -0.83 | -0.8309778836985684 | -0.0009778836985683912 | abs 0.001 | PASS |
| JWL-REF-000 | min lambda=1.5: n just above jump (at the grid x) | python | 1.1835 | 1.1835276902391136 | 2.7690239113701337e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: chi at jump (at the grid x) | python | 0.4562 | 0.4562184238851093 | 1.842388510932144e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: instability onset n_c | python | 1.5011 | 1.5010608858129304 | -3.91141870696452e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: chi at onset | python | 0.9568 | 0.9568319159786842 | 3.1915978684171385e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 1000, x = x_t + 0.05 | python | 1.148 | 1.148 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 1000, x = x_t - 0.05 | python | 1.997 | 1.997 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 10000, x = x_t + 0.05 | python | 1.149 | 1.149 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 10000, x = x_t - 0.05 | python | 1.9997 | 1.9997 | 0.0 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 100000, x = x_t + 0.05 | python | 1.1491 | 1.14906 | -4e-05 | abs 0.0000505 | PASS |
| JWL-REF-000 | min lambda=1.5: exact counting n, G = 100000, x = x_t - 0.05 | python | 2.0 | 1.99997 | -3e-05 | abs 0.0000505 | PASS |
| JWL-REV-closure-4 | Eq. 36: g0 = 2 kappa0 - kappa0^2 at kappa0 = 1/2 | corpus note | 0.75 | 0.75 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 40: lambda bound (1 + g0)/(2 g0) at g0 = 3/4 | corpus note | 1.1666666666666667 | 1.1666666666666667 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 41: D'(0) bound g0 lambda_max | corpus note | 0.875 | 0.875 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 42: kappa'(0) bound (1 - kappa0) D'_max/2 = 7/32 | corpus note | 0.21875 | 0.21875 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 42: kappa'(0) bound printed as 0.21875 | corpus note | 0.21875 | 0.21875 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eqs. 43-44: -f'(0) bound f0 D'_max = (1 - g0^2)/2 | corpus note | 0.21875 | 0.21875 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | JewelCore: marginal slope a at y = 0 for g = 3/4, lambda = 7/6 (the eq. 40 bound is a_max = 1) | eq. 39 bound | 1.0 | 1.0 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Python solver: max marginal slope at g = 1/2, lambda = (1 + g)/(2g) = 3/2 (eq. 39 bound attained) | python | 1.0 | 1.0 | 0.0 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Python solver: saturation occupation at g = 1/2, lambda = 3/2 | python | 1.33333 | 1.3333333333333333 | 3.3333333333333333e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: Coulomb cost U (meV), eq. 145 | corpus note | 4.453 | 4.453199538089393 | 0.00019953808939276538 | abs 0.000505 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: k_B T (meV) at 77 K | corpus note | 6.635 | 6.635346611851786 | 0.0003466118517866239 | abs 0.000505 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: x = beta_T U | corpus note | 0.67113 | 0.671132918683595 | 2.918683595008716e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: J_I(0) = x/2 | corpus note | 0.33557 | 0.3355664593417975 | -3.540658202495642e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: lambda = J_I/g0 at g0 = 3/4 | corpus note | 0.44742 | 0.44742194578906336 | 1.945789063339144e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30 table: kappa'(0) = J_I/4 | corpus note | 0.08389 | 0.08389161483544938 | 1.6148354493760895e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30: exact y(1), eq. 152 | corpus note | 0.20882 | 0.20881855058005705 | -1.4494199429621608e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30: quadratic Jewel y(1) = 1 - 3/4 - x/16 | corpus note | 0.20805 | 0.2080541925822753 | 4.192582275311955e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30: Haldane-Wu y(1) = 1 - g0 | corpus note | 0.25 | 0.25 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Sec. 30: quadratic y(1) through JewelCore JY (self-consistent, g = 3/4, lambda = J_I/g0) | corpus note | 0.20805 | 0.2080541925822753 | 4.192582275311955e-06 | abs 5.05e-6 | PASS |
| JWL-REV-closure-4 | Sec. 30: D'(0) of eq. 150 by central difference (h = 1e-25) vs J_I = x/2 | eq. 149 | 0.3355664593417975 | 0.3355664593417975 | 0.0 | abs 9.999999999999999e-31 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): U (meV) | JWL-REV-foundations-9 | 4.453199535071702 | 4.453199538089393 | 3.017690765388113e-09 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): k_B T (meV) | JWL-REV-foundations-9 | 6.635346611851786 | 6.635346611851786 | 6.239210176872421e-16 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): x | JWL-REV-foundations-9 | 0.6711329182288048 | 0.671132918683595 | 4.547902087160194e-10 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): J_I | JWL-REV-foundations-9 | 0.3355664591144024 | 0.3355664593417975 | 2.273951043580097e-10 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): lambda | JWL-REV-foundations-9 | 0.4474219454858699 | 0.44742194578906336 | 3.031934391440129e-10 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): exact y(1) | JWL-REV-foundations-9 | 0.2088185506069575 | 0.20881855058005705 | -2.690046216076276e-11 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Rev9 Sec. 13 restatement (JWL-REV-foundations-9): quadratic y(1) | JWL-REV-foundations-9 | 0.20805419261069968 | 0.2080541925822753 | -2.8424368044751213e-11 | rel 1.e-9 | PASS |
| JWL-REV-closure-4 | Eq. 189 coefficient of p2 (0.89 - 7/8) | corpus note | 0.015 | 0.015 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 189 coefficient of p3 (1.23 - 7/8) | corpus note | 0.355 | 0.355 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 189 coefficient of p4 (7/8 - 0.30) | corpus note | 0.575 | 0.575 | 0.0 | abs 0. | PASS |
| JWL-REV-closure-4 | Eq. 189 coefficient of p6 (7/8 - 0.79) | corpus note | 0.085 | 0.085 | 0.0 | abs 0. | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 peak location g* at n = 0.1 | corpus Rev9 | 0.509 | 0.5087008074588963 | -0.0002991925411036576 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 chi at the peak (lam = 1), n = 0.1 | corpus Rev9 | 0.0013 | 0.0012936859568842376 | -6.314043115762465e-06 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 peak location g* at n = 0.5 | corpus Rev9 | 0.554 | 0.5538519362720533 | -0.00014806372794668655 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 chi at the peak (lam = 1), n = 0.5 | corpus Rev9 | 0.038 | 0.03811614296658069 | 0.00011614296658068592 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 peak location g* at n = 0.9 | corpus Rev9 | 0.639 | 0.6393809142538064 | 0.0003809142538063872 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 chi at the peak (lam = 1), n = 0.9 | corpus Rev9 | 0.159 | 0.1586375215489617 | -0.0003624784510382957 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 peak location g* at n = 0.99 | corpus Rev9 | 0.678 | 0.6781300024642153 | 0.00013000246421528684 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 7.1 chi at the peak (lam = 1), n = 0.99 | corpus Rev9 | 0.21 | 0.20951204240769253 | -0.0004879575923074684 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Eq. 16 (Rev3) lowest onset chi over g in [0.1,0.9], lam in [0.05,5] (corner g = 0.1, lam = 0.05) | corpus Rev9 | 0.54 | 0.5372282156304876 | -0.0027717843695123467 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Eq. 16 (Rev3) highest onset chi on the 9 x 7 grid (g = 0.2, lam = 5) | corpus Rev9 | 1.37 | 1.3651177474351899 | -0.004882252564810188 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Sec. 8 arithmetic: 1 - e^-0.8 (superseded Rev3 ceiling) | corpus Rev9 | 0.55 | 0.5506710358827784 | 0.0006710358827784086 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Eq. 22: ln 2 - 1/2 | corpus Rev9 | 0.1931 | 0.19314718055994531 | 4.718055994530942e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-1, mu = 0.5) | corpus Rev9 | 0.546 | 0.5456799673153812 | -0.0003200326846188294 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-2, mu = 0.5) | corpus Rev9 | 0.378 | 0.3778110317130521 | -0.00018896828694791467 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-3, mu = 0.5) | corpus Rev9 | 0.292 | 0.2921362065947214 | 0.0001362065947213832 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-4, mu = 0.5) | corpus Rev9 | 0.243 | 0.24329385630218284 | 0.0002938563021828234 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-6, mu = 0.5) | corpus Rev9 | 0.191 | 0.19111977069915725 | 0.00011977069915724523 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-12, mu = 0.5) | corpus Rev9 | 0.136 | 0.13582976813787576 | -0.0001702318621242438 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-1, mu = 2.) | corpus Rev9 | 0.75 | 0.7502378251117362 | 0.0002378251117362225 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-2, mu = 2.) | corpus Rev9 | 0.537 | 0.5374504250345323 | 0.0004504250345323254 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-3, mu = 2.) | corpus Rev9 | 0.432 | 0.4324053707281743 | 0.0004053707281742958 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-4, mu = 2.) | corpus Rev9 | 0.374 | 0.37381568645288665 | -0.00018431354711333608 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-6, mu = 2.) | corpus Rev9 | 0.312 | 0.3121723725342149 | 0.00017237253421492448 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 1e-12, mu = 2.) | corpus Rev9 | 0.248 | 0.2478628444353585 | -0.00013715556464150984 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.1, mu = 0.5) | python | 0.5457 | 0.5456799673153812 | -2.0032684618829388e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.1, mu = 2.) | python | 0.7502 | 0.7502378251117362 | 3.782511173622251e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.01, mu = 0.5) | python | 0.3778 | 0.3778110317130521 | 1.103171305208532e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.01, mu = 2.) | python | 0.5375 | 0.5374504250345323 | -4.957496546767461e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.001, mu = 0.5) | python | 0.2921 | 0.2921362065947214 | 3.62065947213832e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Sec. 9.7 chi_c (g = 0.001, mu = 2.) | python | 0.4324 | 0.4324053707281743 | 5.3707281742958026e-06 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | Eq. 23: min chi_c over mu at g = 0.01 | corpus Rev9 | 0.35 | 0.3486106539949754 | -0.0013893460050246043 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Sec. 14 / 21.1: deficit ceiling on g >= 0.01, 1 - e^-min chi_c ('~30%') | corpus Rev9 | 0.3 | 0.29433217426048147 | -0.005667825739518536 | abs 0.0505 | PASS |
| JWL-REV-foundations-9 | Sec. 10.5: lambda bound at the Fermi end g = 1 | corpus Rev9 | 1.0 | 1.0 | 0.0 | abs 0. | PASS |
| JWL-REV-foundations-9 | Sec. 10.5: lambda bound at g = 1/2 | corpus Rev9 | 1.5 | 1.5 | 0.0 | abs 0. | PASS |
| JWL-REV-foundations-9 | Sec. 11.1 calibration: analytic g = 2 kappa - kappa^2 at kappa = 1/2 | corpus Rev9 | 0.75 | 0.75 | 0.0 | abs 0. | PASS |
| JWL-REV-foundations-9 | Sec. 11.2 row sigma^2 = 0.0063: implied lam = 2c/[g(1 - g)] at g = 3/4, c = -0.243 | corpus Rev9 | -2.59 | -2.592 | -0.002 | abs 0.010436666666666667 | PASS |
| JWL-REV-foundations-9 | Sec. 12.2: a' turns negative at n = t*/omega, omega = 1 (phi = 0) | corpus Rev9 | 0.86 | 0.8603335890193797 | 0.00033358901937976246 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Sec. 12.2: a' turns negative at n = t*/omega, omega = 5 (phi = 0) | corpus Rev9 | 0.17 | 0.17206671780387595 | 0.0020667178038759524 | abs 0.00505 | PASS |
| JWL-REV-foundations-9 | Eq. 43: U (meV) at eps_r = 12.9, a = 20 nm | corpus Rev9 | 4.453 | 4.453199535071702 | 0.00019953507170240514 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Sec. 13.6: k_B T (meV) at 77 K | corpus Rev9 | 6.635 | 6.635346611851786 | 0.0003466118517866239 | abs 0.000505 | PASS |
| JWL-REV-foundations-9 | Eq. 43: x = beta_T U | corpus Rev9 | 0.67113 | 0.6711329182288048 | 2.91822880484676e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | Eq. 43: J_I = x/2 | corpus Rev9 | 0.33557 | 0.3355664591144024 | -3.5408855975766202e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | Sec. 13.6: lam = J_I/g0 at g0 = 3/4 (g0 imported, not derived) | corpus Rev9 | 0.44742 | 0.4474219454858699 | 1.94548586989784e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | Sec. 13.6: exact y(1) | corpus Rev9 | 0.20882 | 0.2088185506069575 | -1.4493930425072565e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | Sec. 13.6: quadratic Jewel y(1) = 1 - 3/4 - x/16 | corpus Rev9 | 0.20805 | 0.20805419261069968 | 4.192610699697078e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | Sec. 13.6: Haldane-Wu y(1) = 1 - g0 | corpus Rev9 | 0.25 | 0.25 | 0.0 | abs 0. | PASS |
| JWL-REV-foundations-9 | eq. 29 a_max at g = 1/2, lam = 0.5 | python | 0.70711 | 0.7071067811865476 | -3.2188134524755993e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | eq. 29 a_max at g = 1/2, lam = 1. | python | 0.86603 | 0.8660254037844386 | -4.596215561353237e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | eq. 29 a_max at g = 1/2, lam = 1.5 | python | 1.0 | 1.0 | 0.0 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 0.5: chi at onset | python | 0.7572 | 0.7571914001956443 | -8.599804355683115e-06 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 0.5: onset n_c | JWL-REF-000 | 1.823219294608618 | 1.8232192946086179 | -9.840606843994388e-17 | abs 1.e-12 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 1.: chi at onset | python | 0.8681 | 0.8680809061277692 | -1.9093872230742363e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 1.: onset n_c | JWL-REF-000 | 1.628033039867507 | 1.628033039867507 | 1.9002259626340138e-17 | abs 1.e-12 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 1.5: chi at onset | python | 0.9568 | 0.9568319159786842 | 3.1915978684171385e-05 | abs 0.0000505 | PASS |
| JWL-REV-foundations-9 | minimal kernel g = 1/2, lam = 1.5: onset n_c | JWL-REF-000 | 1.5010608858129304 | 1.5010608858129304 | -4.520018456076328e-17 | abs 1.e-12 | PASS |
| JWL-REV-foundations-9 | repository finding g_sat at g = 1/2, lam = 0.5 (not corpus) | python | 0.60355 | 0.6035533905932737 | 3.3905932737622003e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | repository finding g_sat at g = 1/2, lam = 1. (not corpus) | python | 0.68301 | 0.6830127018922193 | 2.7018922193233817e-06 | abs 5.05e-6 | PASS |
| JWL-REV-foundations-9 | repository finding g_sat at g = 1/2, lam = 1.5 (not corpus) | python | 0.75 | 0.75 | 0.0 | abs 5.05e-6 | PASS |
| JWL-REV-heii-10 | Sec. 1: Delta D_Q = D_Q(24 bar) - D_Q(SVP) | corpus Rev10 | 0.938 | 0.938 | 0.0 | abs 0.000505 | PASS |
| JWL-REV-heii-10 | Eq. 8: d_p D_Q = 24 bar x 0.0331/bar | corpus Rev10 | 0.794 | 0.7944 | 0.0004 | abs 0.001717 | PASS |
| JWL-REV-heii-10 | Eq. 8: its uncertainty 24 bar x 0.0081/bar | corpus Rev10 | 0.194 | 0.1944 | 0.0004 | abs 0.001717 | PASS |
| JWL-REV-heii-10 | Sec. 6: cancelled fraction 1 - /int sigma//int /sigma/ at u = 0.80 (from eqs. 20-21) | corpus Rev10 | 0.916 | 0.916 | 0.0 | abs 0.0009179777777777778 | PASS |
| JWL-REV-heii-10 | Eq. 29 from eqs. 20-21 (bipolar): chi_SC = int sigma/int /sigma/ | corpus Rev10 | -0.084 | -0.084 | 0.0 | abs 0.0009179777777777778 | PASS |
| JWL-REV-heii-10 | Eq. 29 from eqs. 20-21 (bipolar): R_chi,SC = (1 + chi)/(1 - chi) | corpus Rev10 | 0.845 | 0.8450184501845018 | 1.845018450184502e-05 | abs 0.001207907398077671 | PASS |
| JWL-REV-heii-10 | Eq. 29: chi_SC = (R - 1)/(R + 1) at R = 0.845 | corpus Rev10 | -0.084 | -0.08401084010840108 | -1.084010840108401e-05 | abs 0.0008017075741218116 | PASS |
| JWL-REV-heii-note | Sec. 2: p_crit = 2 beta/nu | corpus note | 1.03796 | 1.0379633765073693 | 3.376507369361322e-06 | abs 5.05e-6 | PASS |
| JWL-REV-heii-note | Secs. 1, 2, 12.1: p_crit ~ 1.038 | corpus note | 1.038 | 1.0379633765073693 | -3.662349263063868e-05 | abs 0.000505 | PASS |
| JWL-REV-heii-note | Sec. 9: 2 beta - nu | corpus note | 0.0255 | 0.0255 | 0.0 | abs 0. | PASS |
| JWL-REV-heii-note | Sec. 9: 1/(2 beta - nu) ~ 39.2 | corpus note | 39.2 | 39.21568627450981 | 0.01568627450980392 | abs 0.0505 | PASS |
| JWL-REV-heii-note | Sec. 8: nu - 1 | corpus note | -0.3283 | -0.3283 | 0.0 | abs 0. | PASS |
| JWL-REV-heii-note | Sec. 8: 2 beta - 1 | corpus note | -0.3028 | -0.3028 | 0.0 | abs 0. | PASS |
| JWL-REV-heii-note | Sec. 4: nu_R = f0/0.15 at f0 = 0.070 | corpus note | 0.47 | 0.4666666666666667 | -0.0033333333333333335 | abs 0.00505 | PASS |
| JWL-REV-heii-note | Sec. 4: nu_R = f0/0.15 at f0 = 0.076 | corpus note | 0.51 | 0.5066666666666667 | -0.0033333333333333335 | abs 0.00505 | PASS |
| JWL-REV-heii-note | Sec. 3: 50/50 crossover temperature (Landau-asymptotic interpolation of the 0.5 and 0.6 K rows) | corpus note | 0.56 | 0.562623937902514 | 0.002623937902514024 | abs 0.00505 | PASS |
| JWL-REV-heii-note | Sec. 6: AICc (GPS, k = 1: n0(0) nuisance) | corpus note | -54.75 | -54.75 | 0.0 | abs 0. | PASS |
| JWL-REV-heii-note | Sec. 6: AICc (free a, k = 2) | corpus note | -58.8 | -58.8 | 0.0 | abs 0. | PASS |
| JWL-REV-heii-note | Sec. 9: n0(0) at SVP from Rev10 D_Q(SVP) = 2.638 (n0 = e^-D) | corpus note vs Rev10 | 0.0715 | 0.0715041349132339 | 4.1349132338980625e-06 | abs 0.0000866075 | PASS |
| JWL-REV-heii-note | Sec. 9: its uncertainty n0 sigma_D (sigma_D = 0.008) | corpus note vs Rev10 | 0.0006 | 0.0005720330793058712 | -2.7966920694128816e-05 | abs 0.0000866075 | PASS |
| JWL-REV-heii-note | Sec. 7: n0(0) at 24 bar from Rev10 D_Q(24 bar) = 3.576 | corpus note vs Rev10 | 0.028 | 0.02798742435149241 | -1.2575648507591517e-05 | abs 0.00006464 | PASS |
| JWL-REV-heii-note | Sec. 7: its uncertainty n0 sigma_D (sigma_D = 0.071) | corpus note vs Rev10 | 0.002 | 0.001987107128955961 | -1.2892871044038998e-05 | abs 0.00006464 | PASS |
| JWL-REV-heii-note | Fig. 14: a_eff at tau = 1e-6, B_c/B_s = 0.50 (B_s = 1) | figure (read off) | -60.0 | -60.49408669286449 | -0.4940866928644913 | abs 2. | PASS |
| JWL-REV-heii-note | Fig. 14: a_eff at tau = 1e-6, B_c/B_s = 1.0 (B_s = 1) | figure (read off) | -27.0 | -27.700331528646018 | -0.7003315286460186 | abs 2. | PASS |
| JWL-REV-heii-note | Fig. 14: a_eff at tau = 1e-6, B_c/B_s = 2.0 (B_s = 1) | figure (read off) | 38.0 | 37.89040526888526 | -0.1095947311147367 | abs 2. | PASS |
| JWL-REV-heii-note | Sec. 9: weighted mean ~1.12 (inverse-variance, sigma = half of each 68% interval) | corpus note | 1.12 | 1.1223011201900304 | 0.0023011201900303567 | abs 0.00505 | PASS |
| JWL-REV-heii-note | Fig. 17: log10 tau_* at B_c/B_s = 1.073 | figure (read off) | -1.2 | -1.1999890967039641 | 1.0903296035916027e-05 | abs 0.15 | PASS |
| JWL-REV-heii-note | Fig. 17: log10 tau_* at B_c/B_s = 1.138 | figure (read off) | -2.2 | -2.2016573356491125 | -0.001657335649112451 | abs 0.15 | PASS |
| JWL-REV-heii-note | Fig. 17: log10 tau_* at B_c/B_s = 1.325 | figure (read off) | -4.8 | -4.792779540110849 | 0.007220459889150776 | abs 0.15 | PASS |
| JWL-REV-heii-note | Sec. 10: third order within 'about 0.07%' of the exact minimiser (percent) | corpus note | 0.07 | 0.06596927716520593 | -0.0040307228347940816 | abs 0.00505 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 0.250 K (tau = 0.8852) | corpus note | 1.37 | 1.35924 | -0.01076 | abs 0.01457026 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 0.500 K (tau = 0.7703) | corpus note | 1.52 | 1.50861 | -0.01139 | abs 0.013990015 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 1.00 K (tau = 0.5406) | corpus note | 1.81 | 1.80722 | -0.00278 | abs 0.01283003 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 1.40 K (tau = 0.3569) | corpus note | 2.05 | 2.04603 | -0.00397 | abs 0.011902345 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 1.65 K (tau = 0.2420) | corpus note | 2.2 | 2.1954 | -0.0046 | abs 0.0113221 | PASS |
| JWL-REV-heii-note | Sec. 11 table: a_MLE at T = 2.00 K (tau = 0.08120) | corpus note | 2.4 | 2.40444 | 0.00444 | abs 0.01051006 | PASS |
| JWL-REV-heii-note | Sec. 11: a_p = a0 + a1 tau_p | corpus note | 2.24 | 2.2383 | -0.0017 | abs 0.01181195 | PASS |
