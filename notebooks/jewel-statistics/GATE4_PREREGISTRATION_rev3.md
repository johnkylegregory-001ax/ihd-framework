# Gate 4 pre-registration — rev 3

**Frozen 2026-09-04, before `JWL_04` is executed.**

Supersedes rev 2. Both predecessors are retained unmodified:

```
rev 1  GATE4_PREREGISTRATION_rev1.md   72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca
rev 2  GATE4_PREREGISTRATION_rev2.md   cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0
```

`JWL_04` has not run. Nothing below may change once it does.

## 0 · Why rev 3, and what it changes

Rev 2 specified a single-shot fit of our own EOS to Fig2b. Two things
invalidated that. First, deriving the anisotropic EOS showed the energy data
carries almost no information about the statistical parameter above the lowest
temperature. Second, a method extraction from the source paper showed that Wei
et al. do not fit the energy at all — they fit its **slope**, under a strictly
1D model, and then divide the answer by `D_⊥²`.

| § | Rev 2 | Rev 3 |
|---|---|---|
| 2 | Our EOS, level sum, fitted to `ε` | **Their pipeline**, fitted to `∂ε/∂N_1D`, plus our anisotropic model as the comparison |
| 3 | `g` + `ω`, `k = 2`, `ν = 233` | Two stages; stage 2A is a per-temperature **root-find**, not a fit |
| 7 | trend test on `g_T` | trend test on **three separately declared** parameters, because their correction imposes a trend by construction |
| — | — | **§1 stage-1 results, already obtained and blind-safe** |

---

## 1 · Stage 1 — completed 2026-09-04, before this document was frozen

Stage 1 used only published intermediates — Fig2b, Fig2e, FigS2a and
`Fig2d_slope_experiment` — and extracted no statistical parameter. Recorded in
`outputs/logs/JWL_04_stage1_replication.json`; enforced by
`tests/test_wei_replication.py`.

**1a · Their published slope is reproducible.** At 260 nK, where Fig2e supplies
experimental `N_1D` and its nine points pair one-to-one with Fig2b:

```
ours   (1/ħω) ∂ε/∂N_1D = 0.4792 ± 0.0340
paper                   = 0.4670          →  2.63%, inside our own error bar
```

**1b · The Methods C reduction collapses to one variable.** The scattering
length cancels from the product:

```
ξ_γ · ξ_T = a_ho/(λ_T √N_1D) = √(t / 2πN_1D) = 1/√(2πy),   y = N_1D/t
```

verified to `4.1e-16`. Their two-argument universal function is a one-argument
function of `y`, and it is the derivative of the reduced energy that `JWL_M06`
derives. `a_1D = 2831.6 a₀` never enters this observable.

**1c · `ω_z(T)` recovered.** The paper calibrates `ω_z(u_ODT) = b₁√(u+b₂)` but
never states `b₁`, `b₂` or a per-run value. Requiring our fit to reproduce their
slopes fixes it:

```
mapping   ω_z(260 nK)   exponent   log-RMS
 0.3V       210.8 Hz      0.383      0.156     ← paper states 213 Hz
 5.5V       266.2 Hz      0.380      0.158
```

**Registered calibration:** `ω_z(T)/2π = 210.8 · (T/260 nK)^0.383` Hz with the
`0.3V` mapping, carrying a **16% log-scatter** as its uncertainty. Three
caveats, registered so they cannot be quietly dropped: the exponent is 0.383,
not the 0.5 an ODT with `U ∝ T` implies; the 1400 nK cross-check gives 471 Hz
against the 378 Hz of their S2 QMC run; and amplitude is degenerate with the
`N_1D` mapping, so this solution is selected by consistency with their stated
213 Hz, not proven.

Temperatures 4233, 4939 and 5468 sit at the slope's zero crossing and were
excluded from **1c only** — dividing by a near-zero slope carries no calibration
information. They are **not** excluded from parameter extraction, where
`∂(slope)/∂α = ½` exactly and a near-zero slope is perfectly well determined.

---

## 2 · Model

### 2a · Stage 2A — their pipeline, replicated

```
forward model   GES on 1D harmonic levels E_j = (j+½)ħω_z, transverse frozen
observable      (1/ħω_z) ∂ε/∂N_1D  =  slope(y, α),   y = N_1D/t
estimator       root-find: α = slope⁻¹(measured slope; y)
```

Evaluated by **direct level sum**, not the closed form. With the §1c
calibration, `t = k_BT/(ħω_z)` spans about 25 to 175, and rev 2 §2b established
that the continuum form is not fit-grade below `t ≈ 2000`, failing by up to 10%
as `g → 0`.

### 2b · Stage 2B — the honest model

The same data through the anisotropic EOS: transverse modes as independent 1D
channels with offset `(n+1)Λ` and degeneracy `(n+1)`, `Λ = ħω_⊥/k_BT`. Validated
against the full discrete double sum to `1.3e-4` at `t = 25`, `5e-7` at
`t = 300`. `ω_⊥/2π = 6.95 kHz`.

### 2c · Registered domain

Two independent conditions restrict where either model is defensible:

```
D_⊥ = k_BT/ħω_⊥ > 1  for 14 of 15 temperatures  (ħω_⊥/k_B ≈ 334 nK)
T_TG = 4000 nK       exceeded by 5 of 15; paper certifies only 260 nK
                     as deep in the Tonks–Girardeau regime, T/T_TG ≈ 0.07
```

**Primary domain: `T < T_TG = 4000 nK`** — eight temperatures (260, 525, 840,
1330, 1680, 2607, 3102, 3911). The remaining seven are reported separately and
carry no weight in any conclusion. The paper states no validity window; this one
is ours and is registered here rather than chosen afterwards.

---

## 3 · Free parameters

**Stage 2A.** One free parameter per temperature: `α_T`, bounded to the physical
interval `[0, 1]`. Everything else is fixed from independent calibration —
`T` (their thermometry), `N_1D` (Fig2e where available, otherwise the `0.3V`
FigS2a interpolation), `ω_z` (the §1c law). No global fit; no strength shared
between temperatures. This mirrors their procedure exactly, including its
weaknesses.

**Stage 2B.** Identical, with the anisotropic model in place of the 1D one.

Uncertainty by **Monte Carlo resampling**, 2000 draws per temperature,
propagating: the fitted slope within its error, `T` within its quoted
parenthetical, and `ω_z` within the 16% log-scatter of §1c. Report the 16th,
50th and 84th percentiles. The paper states no propagation method, so this is
ours and is registered rather than reconstructed later.

## 4 · Three separately declared outputs

All three are computed and hashed **before** `JWL_05` opens α(T):

| Symbol | Definition | What it is |
|---|---|---|
| `α_raw(T)` | stage 2A root-find, uncorrected | their intermediate |
| `α̃(T)` | `α_raw / D_⊥²` | their published correction applied |
| `α_aniso(T)` | stage 2B root-find | the same data without the correction, in a model valid where `D_⊥ > 1` |

Declaring all three in advance is the point. `D_⊥ ∝ T`, so `α̃ = α_raw/D_⊥²`
imposes a `T⁻²` factor **by construction**, independent of any measurement.
Written as power laws `α ∝ T^s`:

```
s_corr  =  s_raw − 2      exactly, always, whatever the data says
```

A trend test run only on the corrected parameter therefore cannot distinguish
physics from the correction. That is why rev 2 §7's single trend test is
withdrawn.

## 5 · Convergence

Root-find to `|Δα| < 1e-9`; bracket verified by sign change over `[0, 1]`;
monotonicity of `slope(α)` at fixed `y` asserted before each inversion (it is
`∂slope/∂α = ½`, so a failure means the level sum is broken, not the physics).
Cost ledger per the standing rule.

## 6 · Blind protocol

1. `Fig3b1`/`Fig3b2` are not read, plotted or printed in `JWL_04`.
2. `α_raw`, `α̃` and `α_aniso` with their uncertainties are written to
   `outputs/fits/JWL_04_blind_fit.json` and SHA-256 hashed into
   `outputs/fits/JWL_04_blind_fit.sha256` **before** `JWL_05` opens α(T).
3. Only then may `JWL_05` compare.

### Disclosed exposures

**E1.** `quick_fig3b1_alpha_vs_t.png` was generated by `JWL_01` on 2026-09-03
23:23, four notebooks early. Quarantined in `outputs/_blinded_until_JWL05/`;
the producing cell is replaced.

**E2.** During the 2026-09-04 audit the reviewing session printed the first rows
of `fig3b1_alpha_t.csv`, which include the authors' α at the two lowest
temperatures. That readout is in its context. It informed no choice in this
document.

**E3, new in rev 3.** Two extractions from arXiv:2606.19009 were performed by a
subagent under explicit instruction to report apparatus and method only, and to
report no value, range, trend or dependence of the statistical parameter. The
subagent reported discarding outcome content that surfaced unprompted. No α
value reached this session through that channel. Every quantity in §1 comes from
the Zenodo archive, not from the paper.

## 7 · Decision rules — registered in advance

Fit `log α = c + s·log T` over the **primary domain only** (eight temperatures,
`k = 2`, `ν = 6`), separately for each of the three declared outputs.

| # | Test | Threshold |
|---|---|---|
| **R1 — replication** | `α_raw` reproduces the paper's published α at the same temperatures | median absolute relative deviation `< 10%` over the primary domain |
| **R2 — where the trend lives** | compare `s_raw` against `s_corr = s_raw − 2` | If `\|s_raw\| < 3σ_s` while the published trend matches `s_corr`, **the published state-dependence is dominated by the `D_⊥²` division and is not evidence of state-dependent statistics.** |
| **R3 — Jewel support** | `s_aniso` from the model valid where `D_⊥ > 1` | State-dependence supports `g_I = 1 − e^{−D_I}` only if `\|s_aniso\| > 3σ` **and** `s_aniso` agrees in sign with `s_raw`. Agreement with `s_corr` alone does not count. |
| **R4 — leverage floor** | measured `∂ε/∂α` against the error bar, per temperature | Any temperature where the full `α ∈ [0,1]` range spans `< 1σ` of the measured slope is reported as **uninformative** and excluded from R2 and R3, however tidy its α looks. |

R4 exists because the anisotropic model already predicts that the `g = 0 → 1`
spread falls below the error bar above roughly 500 nK. If that prediction holds,
most of the primary domain is uninformative and R3 will be decided by two or
three temperatures. That would be a legitimate and publishable outcome; it is
registered now so it cannot be presented as a failure of nerve later.

## 8 · Falsifiers

1. **F1.** `α_raw` constant within uncertainty across the primary domain ⇒ no
   support for state-dependent statistics in Dataset 001.
2. **F2.** `s_aniso` opposite in sign to `g_I = 1 − e^{−D_I}` under the corpus's
   own `D_I(T)` ⇒ the Jewel reading is contradicted, not merely unsupported.
3. **F3.** Transfer to Dataset 002 at `JWL_12` requiring recalibration ⇒ the
   result does not generalize.
4. **F4.** The §1c `ω_z` law inconsistent with the paper's stated trap ⇒ the
   model is absorbing calibration error. Partially discharged: 210.8 Hz against
   their 213 Hz at 260 nK. The 25% miss at 1400 nK stands as an open discrepancy.
5. **F5, new.** If R1 fails — if we cannot reproduce their published α from
   their own published slopes with their own published method — then nothing
   downstream is interpretable, and the correct report is a **replication
   failure**, not a Jewel result.
6. **F6, new.** If `α_raw` falls outside `[0, 1]` at any temperature in the
   primary domain, the 1D forward model is being applied outside its domain and
   that temperature is excluded, with the exclusion stated.

## 9 · Integrity

```bash
shasum -a 256 -c GATE4_PREREGISTRATION.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev2.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev1.sha256
```

All three must verify. `tests/test_sequence_lock.py` recomputes them and fails
on any mismatch. Superseded revisions are retained, never edited: three
documents, three hashes, one history.
