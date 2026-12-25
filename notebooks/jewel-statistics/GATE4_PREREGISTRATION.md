# Gate 4 pre-registration — rev 5

**Frozen 2026-09-04, before `JWL_04` is re-executed.**

Supersedes rev 4. All predecessors retained unmodified:

```
rev 1  72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca
rev 2  cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0
rev 3  cba56e7c1598755d43fb58c26211a560406d693b1bf790d4e415b0ca70a143a3
rev 4  fb2124ee45c1aaa9871067ce5441baa550425283103deb16517938755d315ada
```

## 0 · Why rev 5, and what it retracts

The rev 4 run put `α` above 1 at seven of eight temperatures. The cause was not
physics. It was two defects in the specification, and both are retracted here.

| Retracted | Why |
|---|---|
| **The rev 4 §1a `ω_z` calibration, 210.8 Hz.** | It was obtained by requiring our Fig2b-derived slope to equal their Fig2d value. Those are different quantities (§1). The fit absorbed the difference; the 1% agreement with their stated 213 Hz was not evidence. **`ω_z` is not determined by anything in this document.** |
| **Fig2d as the observable.** | Its theory bands are total-energy; its plotted points are, per its own caption, slopes from the Fig2b linear fits, which are internal-energy. Two quantities on one axis. Rev 5 does not use it. |

Rev 5 replaces both with a test that needs neither.

---

## 1 · Convention audit — settled, with the evidence

Every quantity now carries an explicit tag. Mixing them is what produced revs 3
and 4.

| Source | Quantity | Evidence |
|---|---|---|
| **Fig1b** | `ε_total/(k_BT)` | → 1.01 at `N=1`, the classical **total** value. Our total-energy model fits its FD **and** BE curves at `t = 20.88`, log-RMS **0.0020** and **0.0015** — two independent curves, one fitted parameter |
| **Fig2b** | `ε_internal/(k_BT)` | → 0.44 at high `T`, the classical **internal** value `½`. Matches the paper's `ε = ε_total − ε_V` |
| **Fig2d bands** | total-energy slope | `d(Fig1b)/dN × t` reproduces them: FD `[+0.265, +0.497]` vs their Fermi `[+0.259, +0.486]`; BE `[−0.234, −0.003]` vs their Bose `[−0.239, −0.003]`. Their files only, no model |
| **Fig2c** | `ε(0)/(k_BT)`, the intercept | our fitted intercepts agree with theirs to **0.5–8%** across all fifteen temperatures |

**The two slopes are not related by a constant.** `ε_total = ε_internal + ε_V`,
and `dε_V/dN` equals `dε_int/dN` only for an ideal gas. Computed from the
Yang–Yang LDA at the experimental conditions:

```
   T        d(ε_int)/dy   d(ε_tot)/dy    ratio
  260         0.12188       0.22205      1.822
  840         0.13021       0.11769      0.904
 1330         0.11818       0.08487      0.718
 3102         0.08148       0.00504      0.062
```

Not 2, not constant, and ill-conditioned at high `T` where both slopes vanish
(classically `ε_tot/k_BT → 1` and `ε_int/k_BT → ½`, both `N`-independent). **No
conversion factor exists.** Any comparison must be made within one convention.

---

## 2 · The primary test — calibration-free

### 2a · The construction

Both Fig2b observables are internal-energy. In reduced form, with `y = N_1D/t`:

```
f (y,α)  =  (α/4) y + F(y)/2          the intercept,  ε/(k_BT)
f'(y,α)  =   α/4    + F'(y)/2         the slope,      d[ε/(k_BT)]/dy
```

Subtracting `y f'` from `f` cancels **α and ω_z simultaneously**:

```
2 [ f(y,α) − y f'(y,α) ]  =  F(y) − y F'(y)  ≡  K(y)
```

`K` is a pure function of `y` with no free parameter. And for a straight-line
fit `ε(N) = a + bN`, the quantity `ε − N dε/dN` **is** the intercept `a`,
exactly, at every `N`. So:

```
K_data  =  2 a E_r / (k_B T)  =  2 × [ Fig2c value ]
```

**`K_data` depends on the fitted intercept, `E_r` and `T` — and on nothing
else.** Rescaling `N_1D` changes the slope and leaves the intercept untouched,
so `K` is independent of the `N_total → N_1D` calibration, of `ω_z`, and of `α`.

### 2b · The bound

```
      y      K(y)
   0.02   0.99999
   0.20   0.99889
   1.00   0.97303
   5.00   0.60783
  30.00   0.10966
```

`K` decreases monotonically from `K → 1` as `y → 0`. So

```
K ≤ 1        ⟺        ε(0)/(k_B T) ≤ 1/2
```

which is simply the Maxwell–Boltzmann limit: as `N_1D → 0` all statistics
collapse and the internal energy per particle is exactly `k_BT/2`. The paper
states this itself and draws the line — *"the black dashed line indicates the
Maxwell-Boltzmann limit ε = k_B T/2."*

**`K > 1` places the data outside the exclusion-statistics family for every `α`
and every trap frequency.** No calibration can rescue it.

### 2c · What their own published intercept does

From Fig2c, their values, their errors:

```
    T      ε(0)/(k_BT)      σ        excess over ½
  260        0.5695      0.0215        +3.2 σ
  525        0.6385      0.0302        +4.6 σ
  840        0.5051      0.0196        +0.3 σ
 1330        0.4313      0.0097        −7.1 σ
 4939        0.4263      0.0072       −10.2 σ
```

Above the bound at five of fifteen; significantly so at the two lowest
temperatures. Note also that a straight-line fit to a **convex** `ε(N)` must
*under*-shoot the true `ε(0)`, so the excess is a lower bound on the discrepancy.

This is computed entirely from their published numbers. It is not an artifact of
our pipeline, our `N_1D` mapping, or our trap frequency — none of which enter.

---

## 3 · Procedure

**Step 1 — feasibility, per temperature.** Compute `K_data = 2 a E_r/(k_BT)`
from our own weighted fit of Fig2b, and independently as `2 ×` the Fig2c value.
The two must agree within 10%; a larger gap means the `E_r` chain or the ε units
are wrong and the run stops.

**Step 2 — gate.** `K_data > 1 + 2σ_K` ⇒ that temperature is **outside the
model family**. It is excluded from everything downstream and reported as such.
No `α` is quoted for it, at any confidence.

**Step 3 — inversion, feasible temperatures only.** `K` is monotone, so it
inverts to a unique `y`. Then

```
λ ≡ ħω_z/k_B = y T / N̄        α = 4 [ f(y) − F(y)/2 ] / y
```

`ω_z` is an **output**, never an input. It is never fitted to the quantity under
test.

**Step 4 — the `ω_z` sanity check, and it is a hard gate.** The recovered
`ω_z(T)` must satisfy all three:

- monotone in `T`;
- `ω_z < ω_⊥ = 6.95 kHz` at every temperature — an axial frequency approaching
  the radial one is not a tube;
- exponent consistent with `0.5 ± 0.2` for an ODT with `U ∝ T`.

**If `ω_z` fails these, the inversion is not measuring a trap frequency and no
`α` from step 3 may be reported.** This gate exists because rev 4's `ω_z` looked
plausible only because it had been fitted to look plausible.

**Step 5 — uncertainties.** Monte Carlo, 2000 draws, over the fitted intercept
and slope within their errors and `T` within its quoted parenthetical. `ω_z` is
not drawn — it is derived. The §4 systematic is not in this budget.

---

## 4 · The declared systematic, unchanged and unquantified

`ε` is a truncated second moment of a measured momentum distribution. On the one
distribution the archive contains, fitting `n(k) = A/k⁴ + B` over
`18 ≤ |k|a_ho ≤ 50` gives `A = 11500.3` and a flat pedestal `B = 0.0983` on a
peak-normalised `n`, and that pedestal carries **85.4%** of `∫n k² dk`. `⟨k²⟩`
varies by a factor of **52** across the plotted range. The paper states no
cutoff and no background subtraction.

**This is the leading candidate explanation for `K > 1`**, since an inflated `ε`
raises the intercept directly, and the intercept has a hard theoretical ceiling
it is observed to exceed. It cannot be quantified from the archive, which holds
`n(k)` at one condition only.

---

## 5 · Decision rules

| # | Test | Threshold |
|---|---|---|
| **Q1 — chain validation** | our intercept vs Fig2c | agree within 10% at every temperature, else stop |
| **Q2 — feasibility** | `K_data` vs 1 | `K > 1 + 2σ` ⇒ outside the family, excluded, no `α` reported |
| **Q3 — trap sanity** | recovered `ω_z(T)` | monotone, `< 6.95 kHz`, exponent `0.5 ± 0.2`; failure voids every `α` |
| **Q4 — bounds** | `α ∈ [0,1]` | outside ⇒ that temperature excluded, stated |
| **Q5 — trend** | `log α` vs `log T` over surviving temperatures only | reported with the surviving count; fewer than four survivors ⇒ no trend claim |

## 6 · Falsifiers

1. **G1.** `K > 1` at any temperature ⇒ that temperature cannot be described by
   exclusion statistics at any `α`. Report it as a **bound violation**, not a
   fit result.
2. **G2.** `K > 1` at more than half the primary domain ⇒ the observable, not
   the model, is the problem; the correct report is that Fig2b's `ε` carries a
   systematic exceeding the effect under test.
3. **G3.** Q3 fails ⇒ no `α` is reportable and the analysis stops.
4. **G4.** Our intercept disagrees with Fig2c beyond 10% ⇒ the `E_r` chain is
   wrong; fix that before anything else.
5. **G5.** Fewer than four temperatures survive Q2–Q4 ⇒ no trend, and therefore
   no statement about state-dependent statistics from this dataset.

## 7 · Blind protocol

`Fig3b1`/`Fig3b2` unread; outputs hashed before `JWL_05`. Exposures **E1**, **E2**
and **E3** carried forward from rev 4 §6 unchanged. Fig2c and Fig2d are **not**
sealed — they are intermediates, not the exclusion parameter — and rev 5 uses
Fig2c openly as the cross-check in Q1.

## 8 · Integrity

```bash
shasum -a 256 -c GATE4_PREREGISTRATION.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev4.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev3.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev2.sha256
shasum -a 256 -c GATE4_PREREGISTRATION_rev1.sha256
```

All five must verify. Five documents, five hashes, one history. Two of the five
were superseded because a calibration was fitted to the quantity it was meant to
calibrate; that failure mode is what §3 step 4 exists to prevent.
