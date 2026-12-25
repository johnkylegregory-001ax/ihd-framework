# Gate 4 pre-registration — rev 2

**Frozen 2026-09-04, before `JWL_04` is executed.**
Supersedes rev 1, which is retained unmodified as `GATE4_PREREGISTRATION_rev1.md`
with its original hash `72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca`.
Rev 1 was frozen before `JWL_M06` existed; deriving the equation of state
invalidated its §3, so this is a new document rather than an edit.

`JWL_04` has not run. Nothing below may change once it does.

## 0 · What rev 2 changes, and why

| § | Rev 1 | Rev 2 |
|---|---|---|
| 3 | `g` global + **15 nuisance `μ_T`**, `k = 16`, `ν = 219` | `μ` **is not free** — the EOS fixes it. `k = 2`, `ν = 233` |
| 2 | "EOS to be derived in `JWL_M06`" | Derived. Closed form below, plus its **domain of validity** |
| 7 | `χ²_red > 1.287` | Recomputed for `ν = 233`: **`χ²_red > 1.278`** |
| 6 | Discloses the α(T) figure rendered on 3 Sep | Adds a **second exposure, mine** |

---

## 1 · Fit target

Unchanged from rev 1.

| Role | File | Why |
|---|---|---|
| Primary | `Fig2b_epsilon-Ntotal.xlsx` | 235 experimental points, 15 temperatures, `n_avg, ε_avg, n_err, ε_err` |
| Independent check | `Fig2d_slope_experiment.txt` | 15 temperatures with `Terror`; shipped separately from `_theory` |

Excluded: `Fig1a1` (theory curves; `JWL_03` fixture), `Fig1b1` (theory curves,
`BE`/`FD` only — now a `JWL_M06` fixture, see §2c), `Fig3b1`/`Fig3b2` (the
authors' α(T), sealed until `JWL_05`), `Fig2d_slope_theory.txt`.

```
260:9   525:12   840:15   1330:16  1680:16  2607:17  3102:16  3911:13
4233:10 4939:18  5468:16  6043:16  6678:22  7129:24  7680:15     Σ = 235
```

---

## 2 · Model — derived, not assumed

### 2a · The closed form

For an ideal fractional-exclusion gas in a 1D harmonic trap, in the
semiclassical limit (constant density of states `1/ħω`), with
`t = k_B T / ħω` and `y = N/t`:

```
E/(N k_B T)  =  (g/2)·y  +  ln(1 − e^−y)  +  [π²/6 − Li₂(e^−y)] / y
```

It follows from one identity. Since `dx/dw = (g+w)/(w(1+w))` and `n = 1/(w+g)`,

```
n dx = dw / (w(1+w)) = du,        u = ln(w/(1+w))
```

— the Jacobian cancels the occupation and `g` leaves the measure. Hence
`N = −t·u₀` for every `g`, so `s = e^{−N/t}` carries no `g`, and **`μ` is
determined by `N` and `T`**. That is the fact that invalidates rev 1 §3.

**Consequence.** `g` enters the energy per particle *only* through `(g/2)y`.
Everything else is universal. So the EOS measures `g` through the **slope** of
`E/N` against `N` at fixed `T`, never its magnitude, and
`∂(slope)/∂g = 1/2` exactly.

Limits, both exact: `g=0, y→∞ ⇒ y·E/(N k_BT) → π²/6` (i.e. `E = (π²/6)(k_BT)²/ħω`);
`g=1, T→0 ⇒ E → N²ħω/2`.

### 2b · Domain of validity — the closed form is NOT fit-grade everywhere

Measured against an exact sum over trap levels `ε_k = (k+½)ħω`:

| `t` | `y` | `g=0` rel. err | `g=1` rel. err |
|---|---|---|---|
| 20.8 | 2 | 1.7e-03 | 3.4e-05 |
| 20.8 | 10 | **1.0e-01** | 1.9e-06 |
| 200 | 10 | 9.4e-03 | 2.0e-08 |
| 2000 | 10 | 5.6e-04 | 2.0e-10 |

The continuum form converges as `O(1/t)` and degrades sharply as `g → 0` at
large `y`: without an exclusion ceiling, level occupations stop being `O(1)` and
a constant density of states misses ground-state crowding. On the fermionic side
the ceiling `n ≤ 1/g` caps them and the closed form is excellent.

The exact `g`-separation degrades the same way — `E(g) − E(0)` versus `g·y/2`:
`9.5e-04` at `t = 21`, `1.0e-05` at `t = 200`, `1.0e-07` at `t = 2000` (`y = 2`).

**Therefore:** the Gate 4 likelihood is evaluated by **direct summation over
trap levels**, not by the closed form, unless `t_T > 2000` is verified for every
temperature. The closed form's role is (i) the analytic proof that `g` enters
only through the slope, (ii) a `t → ∞` limit check on the level-sum code, (iii)
a source of falsifiers. Using it as the fit model where `t ≲ 200` would inject a
`g`-dependent bias of the same order as the effect being measured.

### 2c · `Fig1b1` as the `JWL_M06` fixture

`Fig1b1_epsilontotal-N1D.txt` holds two theory curves, `BE` and `FD`, over
`N1D = 1 … 496`. No anyonic row, no α, so it is blind-safe. One fitted parameter:

```
FD (g=1), closed form,  best-fit t = 20.82,  log-RMS = 6.8e-04
BE (g=0), closed form,  best-fit t = 24.33,  log-RMS = 7.4e-02   <- fails
BE (g=0), level sum at t = 20.82:  0.09161 vs their 0.09164 at N1D = 496
```

The authors' `BE` curve tracks the **level sum**, not the continuum. That is how
§2b's limitation was found, and it is independent confirmation that the level
sum is the correct fit model.

### 2d · Implementation

`src/thermodynamics.py`, dilogarithm implemented in-project (the package depends
on numpy alone; an EOS needing a new dependency is harder to reproduce).
`tests/test_eos_consistency.py` enforces the Python↔Wolfram agreement at `1e-10`
against `outputs/mathematica/JWL_M06/JWL_M06_eos_grid.csv`. **That test must pass
before `JWL_04` runs** — it is the rev 1 §2 requirement, made executable.

---

## 3 · Free parameters

| Parameter | Count | Bounds | Role |
|---|---|---|---|
| `g` | 1, global | `(0, 1)` open | The exclusion parameter |
| `ω` | 1, global | `2π · [1, 10⁴]` Hz | One trap, so one frequency; enters as `t_T = k_B T/ħω` |

`k = 2`, `N = 235`, **`ν = 233`**.

`μ` appears nowhere: `s = e^{−N/t}` fixes it from `N` and `T`. The 15 nuisance
`μ_T` of rev 1 were an artifact of not having derived the EOS.

**Secondary fit, reported alongside and not instead.** Temperatures carry
`Terror`, so a variant releases `T_T` as 15 nuisances with Gaussian priors at the
quoted errors — not free parameters. Report both; if they disagree on `g` by
more than the quoted uncertainty, the temperature calibration is doing work the
model should be doing, and that must be said.

**Alternative hypothesis.** Release `g → g_T` (15 values). `k = 16`, `ν = 219`.
The comparison between the two is the whole content of Gate 4.

## 4 · Loss

Unchanged. Both axes carry uncertainty, so effective-variance χ²:

```
σ²_eff,i = σ²_ε,i + (∂ε/∂n)²_i · σ²_n,i

χ² = Σ_i [ ε_i − ε_model(n_i; g, ω) ]² / σ²_eff,i
```

`∂ε/∂n` evaluated at the current estimate and iterated to self-consistency. No
other weighting.

## 5 · Convergence

Unchanged: relative parameter change `< 1e-8`; gradient infinity-norm `< 1e-6`;
20 Latin-hypercube restarts of which ≥18 land within `1e-6` of the same optimum,
otherwise the surface is reported as multimodal rather than as a fit. Cost ledger
per the standing rule: iterations, wall-clock, peak memory, χ² improvement per
unit compute.

With `k = 2` the surface should be near-trivial. If it is not, that is itself a
finding — report it rather than tuning around it.

## 6 · Blind protocol

1. `Fig3b1`/`Fig3b2` are not read, plotted or printed in `JWL_04`.
2. The blind result — `g`, `ω`, `χ²`, covariance — is written to
   `outputs/fits/JWL_04_blind_fit.json` and SHA-256 hashed into
   `outputs/fits/JWL_04_blind_fit.sha256` **before `JWL_05` opens α(T)**.
3. Only then may `JWL_05` compare.

### Disclosed exposures

Two, both recorded rather than papered over.

**E1 — the quick-look figure.** `quick_fig3b1_alpha_vs_t.png` was generated by
`JWL_01` on 2026-09-03 23:23, displaying α(T) four notebooks early. Quarantined
in `outputs/_blinded_until_JWL05/`; the producing cell is replaced.

**E2 — mine, during the 2026-09-04 audit.** While auditing column structure I
printed the first rows of `data/processed/wei_2026/fig3b1_alpha_t.csv`, which
include the authors' extracted α values at the two lowest temperatures. That
readout is in the reviewing session's context. It was not used to choose the fit
target, the model, the parameterization, or any threshold in this document —
§2's model comes from the derivation and §2c's fixture is `BE`/`FD` only — but a
value that has been seen cannot be unseen, and a pre-registration that concealed
it would be worth less than one that admits it.

Both exposures are the reason §2–§5 and §7 are frozen and hashed in advance. A
specification fixed before the fit cannot be tuned toward a remembered answer,
and the hash is what makes that checkable rather than merely asserted.

---

## 7 · What counts as residual structure — pre-registered for `JWL_09`

Jewel's content beyond Haldane–Wu is that `g` is state-dependent
(`g_I = 1 − e^{−D_I}`), visible only if constant-`g` fails:

```
constant g adequate  ⇒  no residual  ⇒  JWL_09 finds nothing  ⇒  JWL_10 explains nothing
```

**A clean constant-`g` fit is the adverse outcome for the Jewel claim.**

Structure is declared only if **all three** hold:

| Test | Statistic | Threshold |
|---|---|---|
| **A — goodness** | reduced χ² of the global constant-`g` fit, `ν = 233` | `χ²_red > 1.278` (`1 + 3√(2/ν)`) |
| **B — trend** | `g_T = g₀ + s(T − T̄)` over the 15 per-temperature values | `\|s\| > 3σ_s` **and** `ΔBIC > 10` for `g_T` over constant `g` |
| **C — shape** | Wald–Wolfowitz runs test on residual signs, ordered in `n` within each temperature | `p < 0.01` |

If the secondary fit of §3 is used instead, `ν = 218` and test A's threshold is
`χ²_red > 1.287`. State which was used.

Any one alone is insufficient: A alone is consistent with an underestimated
error model, B with a smooth trap-calibration systematic, C with correlated
extraction noise from a digitized figure.

If structure is not declared, `JWL_10` does not run, and the honest report is
that Wei et al. are described by constant-`g` Haldane–Wu within their own error
bars. That is a publishable negative result about IHD/Jewel and should be
written up as one.

---

## 8 · Falsifiers

1. **F1.** Global constant-`g` fit with `χ²_red ≤ 1.278` across all 15
   temperatures ⇒ the dynamic-accessibility extension has no support in
   Dataset 001.
2. **F2.** Structure declared but the fitted `g_T` trend opposite in sign to
   `g_I = 1 − e^{−D_I}` under the corpus's own `D_I(T)` ⇒ the Jewel reading is
   contradicted, not merely unsupported.
3. **F3.** Transfer to Dataset 002 at `JWL_12` requiring recalibration to reach
   `χ²_red ≤ 1.278` ⇒ the Gate 4 result does not generalize and must not be
   reported as a distribution-level confirmation.
4. **F4, new in rev 2.** The fitted `ω` is a physical trap frequency, not a free
   shape parameter. If the best-fit `ω` is inconsistent with the trap Wei et al.
   report, the model is absorbing a calibration error into `g` and the fit does
   not measure statistics. Check this **before** looking at α(T).

---

## 9 · Integrity

```bash
shasum -a 256 -c GATE4_PREREGISTRATION.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev1.sha256
```

Both must verify. `tests/test_sequence_lock.py` recomputes both and fails on a
mismatch. A mismatch means a specification moved after freezing, and the Gate 4
result is not blind.
