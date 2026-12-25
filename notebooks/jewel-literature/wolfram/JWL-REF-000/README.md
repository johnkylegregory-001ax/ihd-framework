# WL-REF-000 - Jewel reference reproduction: the Python solver's checks recomputed independently at 30 digits

Source: Jewel Accessibility Statistics Foundations Rev9 (corpus/jewel-statistics), sections 6.2 and 10.2; Python reference analysis/jewel/run_jewel.py -> results.json (read only).
Question: does an independent extended-precision implementation reproduce every stored Jewel number, and the Rev9 minimal-kernel onset table?

```text
Supplement: JWL-REF-000
Owner: Claude (Mathematica); Python reference by the earlier analysis (read only)
Jewel revision: Foundations Rev9 sections 6.2, 10.2
Python reference: analysis/jewel/results.json (sha256 bffa5d4c7374ac9f6d8dbd1a6a34e2f8498405419eb38543aaf426773fb7d3b6)
Working precision: 30 digits
Analysis status: EXECUTED
```

Validation status: **PASS** (checks PASS 12; cross-validation PASS 65).

## Findings

**A. Mathematical findings.** An independent 30-digit implementation (symbolic y(n), exact derivatives, Brent roots) reproduces the Python Jewel solver: Haldane-Wu agrees with Wu's closed form to below 1e-25, Wu's law gives Fermi-Dirac at g = 1 and Bose-Einstein as g -> 0. The minimal kernel's first-order jump is located exactly as the tie between the interior maximum and the saturated edge.

**B. Comparison with the corpus, literature or data.** All six Rev9 minimal-kernel onset values chi_c are reproduced to their printed three decimals, and the Python recomputations to four.

**C. Jewel implications.** The self-consistent kernel is stable at every point of the 133-point (g, lambda) scan; the minimal kernel jumps to saturation before its local instability (n_t < n_c), at x_t = NumberForm[-1.1804314791482895, 7] for lambda = 1/2.

**D. Open questions.** None introduced here. This supplement is the reference that later Jewel supplements (revisions and papers) build on.

**E. Validation status.** PASS: 65 cross-validation rows and 12 checks; tolerances are set by the reference's stored rounding and grid step, declared in Common.wl before comparison.

## Files

- `JWL-REF-000.wl` - headless script, the executed source of truth
- `JWL-REF-000.nb` - editable notebook generated from the script
- `results.json`, `verification_report.md`
- `figures/occupation_laws.png`

Run: `../run_all.sh JWL-REF-000`.
