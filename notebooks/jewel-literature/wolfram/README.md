# Jewel Mathematica supplements

Wolfram Language supplements for Jewel accessibility statistics, written and run by Claude. Python notebooks belong to Codex and R notebooks to Kiro; their outputs are read here only as references.

- `JewelCore.wl` - the three available-fraction laws, entropy, occupation by global maximisation, the minimal kernel's jump, exact finite-G counting, Wu's closed form, BE/FD; 30-digit working precision.
- `Common.wl` - references, predeclared tolerances, report writer.
- `JWL-REF-000/` - reproduction of the Python Jewel solver (the base every later supplement builds on).
- `JWL-REV-*/` - one supplement per Jewel corpus revision (weekend compute queue).
- `run_all.sh` - runs everything headless under a memory cap; `tools/` - notebook builder/checker, this report.

## Supplements

| id | title | status | checks | cross-checks |
|---|---|---|---|---|
| [JWL-REF-000](JWL-REF-000/README.md) | Jewel reference reproduction: the Python solver's checks recomputed independently at 30 digits | PASS | PASS 12 | PASS 65 |
| [JWL-REV-closure-4](JWL-REV-closure-4/README.md) | Closing the Jewel Amplitude, Rev4 (12 Aug 2026): running-depth closure, rank-1 calibration, Frechet-log response, centering theorem, gate covariance law, localized-orbital benchmark and multi-sector response geometry | PASS | OTHER 1, PASS 75, UNRESOLVED 6 | PASS 31 |
| [JWL-REV-foundations-9](JWL-REV-foundations-9/README.md) | Jewel Foundations Rev9 reproduced at 30 digits: kernels, admissibility, onset table, self-consistent branch, amplitude closure | PASS | OTHER 7, PASS 70, UNRESOLVED 5 | PASS 58 |
| [JWL-REV-heii-10](JWL-REV-heii-10/README.md) | Jewel Rev10 (He II) application layer: depth split, Jacobian, SCI identities and the internal consistency of the printed numbers | PASS | PASS 22, UNRESOLVED 8 | PASS 7 |
| [JWL-REV-heii-note](JWL-REV-heii-note/README.md) | He II accessibility-response working note (14 Aug 2026): critical endpoint, GPS response, Taylor inversion, running exponent and the internal consistency of the printed numbers | PASS | OTHER 1, PASS 41, UNRESOLVED 6 | PASS 30 |

Cross-validation: 191 rows (PASS 191); see [CROSS_VALIDATION.md](CROSS_VALIDATION.md).
