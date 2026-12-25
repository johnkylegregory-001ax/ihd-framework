# Gate 4 pre-registration — rev 4

**Frozen 2026-09-04, before `JWL_04` is executed.**

Supersedes rev 3. All predecessors retained unmodified:

```
rev 1  GATE4_PREREGISTRATION_rev1.md   72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca
rev 2  GATE4_PREREGISTRATION_rev2.md   cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0
rev 3  GATE4_PREREGISTRATION_rev3.md   cba56e7c1598755d43fb58c26211a560406d693b1bf790d4e415b0ca70a143a3
```

`JWL_04` has not run.

## 0 · Why rev 4

Rev 3's estimator matched the ideal exclusion model directly to the measured
slope. Running that as a pre-flight fired the registered falsifier **F6**: α
landed outside `[0, 1]` at the two lowest temperatures, the measured slope being
3.5× the fermionic ceiling. Two investigations followed, and both changed the
specification.

| Finding | Consequence |
|---|---|
| The interacting-gas layer was missing. Wei et al. match GES to **Yang–Yang + LDA**, not to the data | §2 now carries a validated TBA solver as the intermediate |
| `ε` is a **truncated second moment** of a measured momentum distribution, and the cutoff is unstated | §2c registers an unquantified systematic; §7 is reframed around trends, not absolute values |

Rev 4 is frozen now, unlike rev 3, because the outstanding unknown has been
shown to be **undeterminable from the archive** rather than merely undetermined.
Registering honest ignorance is legitimate; registering an assumption is what
produced revs 1–3.

---

## 1 · Established, and not to be re-derived

**1a · Stage 1 replication** (rev 3 §1, unchanged). Their Fig2d slope reproduced
from Fig2b to 2.63% at 260 nK; the Methods C reduction shown to collapse to
`ξ_γξ_T = 1/√(2πy)` at `4.1e-16`; `ω_z(T)/2π = 210.8·(T/260)^0.383` Hz recovered
against their stated 213 Hz, carrying 16% log-scatter.

**1b · Yang–Yang thermodynamics**, `src/lieb_liniger.py`. Units: lengths in
`1/c`, energies in `ħ²c²/2m`, `c = −2/a_1D = 1.3347e7 m⁻¹`, energy scale
3591.8 nK. Validated where the answer is known exactly:

```
Tonks limit          P_YY/P_free = 1.0000   at μ = −0.5, T = 0.05
beyond-Tonks lift    P_YY/P_free = 1.96     at μ =  1.0
classical trap       ε/(k_BT) → 0.500284    as N_1D → 0;  exact 0.5
γ across the trap    18.5 … 6887;  26.8 at the 260 nK mean N_1D
```

`γ` falling in the paper's stated `γ ≥ 20` band, with nothing tuned, is the
check that the whole unit chain is sound.

**1c · The tube-weighting hypothesis is dead.** FigS2b's QMC comparison of the
weighted array against a single tube: `⟨k²⟩` differs by **0.5%**, `n(0)` by
**0.0%**. `N_1D = Σ N_j²/Σ N_j` does its job. Both axes of Fig2b refer to the
same effective tube.

---

## 2 · Model

### 2a · The chain, in the order it must be evaluated

```
Yang–Yang TBA (uniform)  →  LDA over the trap  →  ε(N_1D, T),  slope = ∂ε/∂N_1D
                                                        ↕
GES on 1D levels E_j = (j+½)ħω_z, transverse frozen  →  slope(y, α)
```

Two matchings, both computed and **both reported**:

- **Route A, theory-to-theory** — their own primary construction. Match the
  Yang–Yang + LDA slope to the GES slope and invert for α. No experimental
  datum enters; its uncertainty is calibration uncertainty, not measurement error.
- **Route B, data-side** — substitute the measured slope for the Yang–Yang one.
  This is the route that fired F6 in rev 3.

Reporting only one would hide the disagreement between them, which is the most
informative quantity available.

### 2b · Numerics

GES evaluated by **direct level sum**, not the closed form: with the §1a
calibration `t = k_BT/ħω_z` spans about 25 to 175, and rev 2 §2b established the
continuum form fails by up to 10% as `g → 0` below `t ≈ 2000`. Anisotropic EOS
(rev 2 §2b, `ω_⊥/2π = 6.95 kHz`) supplies `α_aniso`.

### 2c · The cutoff systematic — declared, unquantified

`ε` is defined as `∫n(k_z)k_z²dk_z / 2m ÷ ∫n(k_z)dk_z`. On the only momentum
distribution the archive contains, that integral is dominated by its far tail:

```
fit over 18 ≤ |k|a_ho ≤ 50:   n(k) = A/k⁴ + B
   A = 11500.3   (Tan term)     B = 0.098257   (flat, on a peak-normalised n)

85.4% of ∫n k² dk and 38.1% of ∫n dk come from the flat component.
⟨k²⟩ varies by a factor of 52 as the cutoff runs from |k|a_ho = 5 to 50.
```

The paper states **no momentum cutoff and no background-subtraction procedure**.
So:

1. **Absolute `ε` is not reconstructible from the archive.** The 1.46× between
   our Yang–Yang model and the measured `ε` at 260 nK corresponds to cutoffs of
   11.2 versus 14.2 in units of `1/a_ho` — 1.56 against 1.98 thermal momenta,
   both entirely ordinary places to truncate a noisy `n(k)`.
2. **Whether the slope is protected is undeterminable.** It depends on how the
   cutoff and background scale with `N_1D`, and the archive holds `n(k)` at one
   `N_total` and one temperature. There is no answer in these files.

This is registered as a **declared systematic of unquantified size**. It is not
estimated, not modelled, and not assumed away. Every conclusion in §7 is
conditional on it.

### 2d · Registered domain

Unchanged from rev 3: `T < T_TG = 4000 nK`, eight temperatures (260, 525, 840,
1330, 1680, 2607, 3102, 3911). `D_⊥ > 1` for fourteen of fifteen; only 260 nK is
certified by the paper as deep in the Tonks–Girardeau regime.

---

## 3 · Free parameters

One per temperature, `α_T ∈ [0, 1]`, by root-find. Fixed from independent
calibration: `T`, `N_1D` (Fig2e where available, else the `0.3V` FigS2a
interpolation), `ω_z` (§1a law), `c` (from `a_1D = 2831.6 a₀`). No global fit, no
strength shared between temperatures — their procedure, including its weaknesses.

Uncertainty by Monte Carlo, 2000 draws, propagating the fitted slope error, `T`
within its quoted parenthetical, and `ω_z` within its 16% log-scatter. Report the
16th, 50th and 84th percentiles. **The cutoff systematic of §2c is NOT in this
budget** and must be quoted separately, in words, wherever a number from §7 is
stated.

## 4 · Declared outputs

Computed and hashed **before** `JWL_05` opens α(T):

| Symbol | Route | Definition |
|---|---|---|
| `α_theory` | A | GES matched to Yang–Yang + LDA |
| `α_raw` | B | GES matched to the measured slope, uncorrected |
| `α̃` | B | `α_raw / D_⊥²`, their published correction |
| `α_aniso` | B | measured slope through the anisotropic EOS |

`D_⊥ ∝ T`, so `s_corr = s_raw − 2` **exactly, by construction, whatever the data
says**. That identity is why all four are declared rather than one.

## 5 · Convergence

Root-find to `|Δα| < 1e-9`, bracket verified by sign change over `[0,1]`,
`∂slope/∂α = ½` asserted before each inversion. Yang–Yang TBA to `1e-12` with the
shared-grid solver. Cost ledger per the standing rule.

## 6 · Blind protocol

1. `Fig3b1`/`Fig3b2` are not read, plotted or printed in `JWL_04`.
2. All four outputs with uncertainties are written to
   `outputs/fits/JWL_04_blind_fit.json` and SHA-256 hashed into
   `outputs/fits/JWL_04_blind_fit.sha256` **before** `JWL_05` opens α(T).
3. Only then may `JWL_05` compare.

Disclosed exposures **E1** (the `JWL_01` quick-look figure, quarantined), **E2**
(the reviewing session's own readout of `fig3b1` during the audit), and **E3**
(two subagent extractions from arXiv:2606.19009 under apparatus-and-method-only
instruction, which reported discarding outcome content that surfaced unprompted).
Full text in rev 3 §6; carried forward unchanged.

---

## 7 · Decision rules

Fit `log α = c + s·log T` over the primary domain, `k = 2`, `ν = 6`, separately
for each declared output.

| # | Test | Threshold |
|---|---|---|
| **R1 — replication** | reframed from rev 3. Absolute agreement is **not** required, because §2c makes it unreconstructible. Registered instead: `α_raw ∈ [0,1]` at every primary-domain temperature, **and** `s_raw` agrees with the published trend in sign and within `2σ` | failure of either is a replication failure |
| **R2 — where the trend lives** | `s_raw` against `s_corr = s_raw − 2` | if `\|s_raw\| < 3σ_s` while the published trend matches `s_corr`, the published state-dependence is dominated by the `D_⊥²` division |
| **R3 — Jewel support** | `s_aniso` | supports `g_I = 1 − e^{−D_I}` only if `\|s_aniso\| > 3σ` **and** it agrees in sign with `s_raw`. Agreement with `s_corr` alone does not count |
| **R4 — leverage floor** | measured `∂ε/∂α` against the error bar | any temperature where `α ∈ [0,1]` spans `< 1σ` is **uninformative** and excluded from R2 and R3 |
| **R5 — route disagreement** | `α_theory` against `α_raw` | if they differ by more than their combined uncertainty, the discrepancy is between interacting-gas theory and the measurement, not between statistics models, and must be reported as such before any α is interpreted |

## 8 · Falsifiers

1. **F1.** `α_raw` constant within uncertainty across the primary domain ⇒ no
   support for state-dependent statistics in Dataset 001.
2. **F2.** `s_aniso` opposite in sign to `g_I = 1 − e^{−D_I}` under the corpus's
   own `D_I(T)` ⇒ the Jewel reading is contradicted, not merely unsupported.
3. **F3.** Transfer to Dataset 002 at `JWL_12` requiring recalibration ⇒ the
   result does not generalize.
4. **F4.** The §1a `ω_z` law inconsistent with the paper's trap. Partially
   discharged at 260 nK (210.8 against 213 Hz); the 25% miss at 1400 nK stands.
5. **F5.** R1 fails ⇒ report a **replication failure**, not a Jewel result.
6. **F6.** `α_raw` outside `[0,1]` at a primary-domain temperature ⇒ the forward
   model is outside its domain there; exclude that temperature and say so. Rev 3
   fired this; rev 4's Yang–Yang route exists because of it.
7. **F7, new.** If R5 fires — if theory and measurement disagree beyond their
   uncertainties — then **Gate 4 cannot decide the Jewel question on this
   dataset**, and the honest report is that the observable carries an
   irreducible systematic (§2c) larger than the effect under test. That outcome
   is registered here as acceptable and publishable, so that it cannot later be
   mistaken for a failure of the analysis.

## 9 · Integrity

```bash
shasum -a 256 -c GATE4_PREREGISTRATION.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev3.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev2.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev1.sha256
```

All four must verify. `tests/test_sequence_lock.py` recomputes them and fails on
any mismatch. Superseded revisions are retained, never edited: four documents,
four hashes, one history.
