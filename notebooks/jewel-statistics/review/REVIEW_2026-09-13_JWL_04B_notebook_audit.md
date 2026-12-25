# JWL_04B review — Python notebook and Mathematica companion

**13 Sep 2026.** Read against `JWL_04B_SPECIFICATION_rev8.md` (hash verified) and
`JWL_M04B_BRIEF.md`. Files inspected:

- `notebooks/JWL_04B_Dynamics_and_Thermodynamic_Closure.ipynb` (36 cells, 23 executed, 0 errors, 12 Sep 07:18)
- `mathematica/notebooks/JWL_M04B_Dynamics_and_Thermodynamic_Closure.nb` (stub + emitter call)
- `mathematica/scripts/JWL_M04B_emit_record.wl` (the substance)
- `outputs/mathematica/JWL_M04B/JWL_M04B_symbolic_closure.json` (`validation_passed: true`, written 13 Sep 00:25)
- `tests/test_mathematica_records.py`

Every number below was recomputed independently, not read out of the notebook.

---

## 1 · What is established and should be kept

**M04B closes rev 8's most load-bearing unproven claim.** Brief A2 asked whether
`f(u) = 1/u − 1/(e^u − 1)` is monotone decreasing on `u > 0`; rev 8 §5b had only a
2000-point 40-digit sweep. `Reduce[D[flatBound[u],u] < 0 && u > 0, u, Reals]`
returned `u > 0`, recorded verbatim in the record. **§5b's `sup_u dlnΩ/du = 1/2`
is now a theorem, not evidence.** With the series `1/2 − u/12 + u³/720 − u⁵/30240`
and `Limit → 1/2` also symbolic, A2 is fully discharged.

**A1** — `Integrate` returns `u(1 + 1/(e^u − 1))`, `FullSimplify`d equal to
`u/(1 − e^{−u})`. Closed form, theorem.

**A4** — `D[s_g(n),n] − Log[a_g(n)/n]` simplifies to exactly `0` under
`0 < g < 1 ∧ 0 < n < 1/g`. Endpoint residuals exactly 0. Wu equivalence shown by
elimination: `a_g(1/(w+g)) = w^g(1+w)^{1−g}/(g+w)`, so
`n/a_g(n) = 1/[w^g(1+w)^{1−g}]` identically. Rev 8 §5e.2's `≤1.1e-16` root-find is
replaced by an identity.

**B1 — a real advance.** The *Concrete Mathematics* §5.4 conjecture, previously
checked only at `g = 0, 1`:

```
𝒢_g(x) = B^(2−t)/(t − (t−1)B),   B = 1 + x B^t,   t = 1 − g
```

The emitter solves `B` as a formal power series to order 8, substitutes, and
`FullSimplify`s the difference against `Σ_m C((m−1)t+1, m) x^m` — to zero, **in
symbolic `t`**. That settles brief B1 affirmatively to order 8 for all `g`
simultaneously. It correctly declines to claim a global proof
(`closed_form_proved_by_sum: false`).

**B2 / B3 are honestly null.** `heat_kernel_func_eq.holds = null` with the reason
given ("No frozen `P_acc` and `H` matrices; M04B does not invent them"), and
`fixed_point_derived = false` with a note saying the anchor is an input, not a
result. That is the correct behaviour and is what S19 asks for.

**Part C honored.** Zero re-implementation of the DP, the saddle sweeps, the
H-theorem Monte Carlo or the `α_T` SVD.

**Python cells 23–24 are correct.** This is the one block doing real work. I
re-ran it end to end:

```
stationary max|ṅ| = 6.8e-14
log–log slope, repaired  s̃ :  2.000     (rev 8 §5e.4: 2.000)   Ṡ > 0 in all 6 amplitudes
```

`a_g`, `χ_g = ln(a_g/n)`, `s_g`, `∂_g s = n ln[(1−gn)/(1+(1−g)n)]`, the
Uehling–Uhlenbeck net rate and the N,E projector all match rev 8 §5e exactly. The
§5e.5 repair reproduces at machine level.

---

## 2 · Python notebook — findings

### P1 · The state-count layer is synthetic and disconnected from the project

```python
def state_count_shape_alpha(T_nK, g):
    return 0.05 + 0.12*(1.0 - g) + 0.025*np.log10(T_nK/260.0 + 1.0)

def omega_hat_reference(u_abs, T_nK, g):
    return (1 + 0.2*log10(T/260+1)) * (1.0 + u_abs**2)**alpha
```

These coefficients have no derivation anywhere in the repo. Token counts over all
code cells:

```
import src / from src / sys.path      0
multipair_counting                    0
spectral_saddle                       0
sector_partition / saddle_exponent    0
_choose_n_spectrum                    0
legacy_floor_cap / edge_trim          0
assert                                0
```

Nothing in the notebook touches the corrected DP, the Lieb–Liniger spectrum, or
the frozen 4A arrays. Blocks I, III and IV — 14 of the 21 figures — are pictures
of `(1+u²)^α`. The notebook says so in its own handoff cell, but the figures carry
no such marking and the block titles read as results.

### P2 · The KMS check is a tautology

```python
omega_signed_reference(u) = exp(u/2) * omega_hat_reference(|u|)
⟹ Ω(−u)/Ω(u) = e^{−u/2}Ω̂(|u|) / (e^{u/2}Ω̂(|u|)) ≡ e^{−u}
```

Measured over all `T ∈ {260,840,3911} × g ∈ {0,0.5,0.75,1} × u ∈ [0.05,8]`:

```
max |R_KMS| = 4.44e-16
```

Zero by algebra, not by physics. S9 exists to catch a construction bug in the real
`Ω_J`; on this object it cannot fail. Same class as §5d.3 — a correspondence that
would hold for any state count is not evidence about this one.

### P3 · Central curvature has the wrong sign and a spurious (T, g) dependence

From §5c, `Ω̂ = u/(2 sinh(u/2))` for a flat DOS, so `ln Ω̂ = −u²/24 + O(u⁴)`:

```
κ_J(0) ≡ d²lnΩ̂/du²|₀ = −1/12 = −0.083333      universal — no T, no g
```

Confirmed to 16 digits. The notebook's reference gives `κ_J(0) = +2α(T,g)`:

| T (nK) | g=0 | g=1 |
|---|---|---|
| 260 | +0.3551 | +0.1151 |
| 840 | +0.3713 | +0.1313 |
| 3911 | +0.4003 | +0.1603 |

`JWL_04B_central_curvature.png` plots `κ_J` rising with `T` and falling with `g`.
The true object is a constant. **This figure will be read as a result and there is
nothing in it.**

### P4 · The slope panel gives the right verdict for the wrong reason

For `Ω̂ = (1+u²)^α`:

```
dlnΩ_J/du = 1/2 + 2αu/(1+u²),   sup_u = 1/2 + α   (at u = 1)
```

| T | g=0 | g=0.5 | g=0.75 | g=1 | true |
|---|---|---|---|---|---|
| 260 | 0.6775 | 0.6175 | 0.5875 | 0.5575 | 0.5 |
| 840 | 0.6857 | 0.6257 | 0.5957 | 0.5657 | 0.5 |
| 3911 | 0.7001 | 0.6401 | 0.6101 | 0.5801 | 0.5 |

All below the threshold 1, so `JWL_04B_log_slope_threshold.png` reads as
confirming the headline no-saddle result. It confirms nothing: the values sit
0.06–0.20 above the flat-DOS bound and would have crossed 1 for
`α > 1/2`, a parameter with no physical content. The companion figure is worse —
the true `Ω̂` *decreases* (`dlnΩ̂/du ≤ 0`), the reference *increases*, so the two
panels differ in sign of the quantity being bounded.

### P5 · The Gate-4 anchor table has one independent column

The brief flagged the 840 nK pair. It is all eight rows:

| T (nK) | D_⊥ | g_⊥ in table | 1 − e^{−D_⊥} | diff |
|---|---|---|---|---|
| 260 | 0.7795 | 0.54136 | 0.54136473 | 4.7e-06 |
| 525 | 1.5740 | 0.79278 | 0.79278534 | 5.3e-06 |
| 840 | 2.5184 | 0.91941 | 0.91941155 | 1.6e-06 |
| 1330 | 3.9874 | 0.98145 | 0.98145212 | 2.1e-06 |
| 1680 | 5.0368 | 0.99351 | 0.99350550 | 4.5e-06 |
| 2607 | 7.8160 | 0.99960 | 0.99959677 | 3.2e-06 |
| 3102 | 9.3000 | 0.99991 | 0.99990858 | 1.4e-06 |
| 3911 | 11.7255 | 0.99999 | 0.99999191 | 1.9e-06 |

Every `g_⊥` is `g_I = 1 − e^{−D_I}` evaluated at `D = D_⊥`, to 5-decimal rounding.
The table is a restatement of the accessibility law, so it cannot be used as
evidence for it, and `ENDPOINT_G_VALUES = [0.0, 0.91941, 1.0]` propagates it into
five figures as "Jewel g*". Both notebooks treat it as eight anchors.

### P6 · The §5i.2 fixed point is computed, misses the anchor, and is never compared

`fixed_point_map_frame` solves `g = F(g) = 1 − ⟨E_acc⟩_{ρ_eq(g)}` with
`E_acc = 1 − e^{−0.45x}` on `x ∈ [0.05, 8]`. Recomputed:

```
g* = 0.65503     residual = −5.13e-04
anchor            0.91941
Δ                 0.264
```

The notebook returns `fixed_point_summary` in the preview dict, plots
`JWL_04B_fixed_point_map.png` — and never puts the two numbers side by side. S19
requires the solved value *and* the residual against IHD's claim.

And `g*` is entirely set by the invented slope in `E_acc`, which nothing derives:

| slope in `E_acc = 1 − e^{−s x}` | 0.2 | 0.3 | **0.45** | 0.6 | 0.9 | 1.5 |
|---|---|---|---|---|---|---|
| `g*` | 0.810 | 0.738 | **0.655** | 0.591 | 0.496 | 0.383 |

(`x`-window is irrelevant above `xmax = 8`.) So the "zero free parameters" claim
of §5i.2 is here a one-parameter fit to an invented operator. Either `E_acc` comes
from somewhere, or this block must be labelled as illustrative and the fixed point
not reported.

### P7 · No gate is ever evaluated

`VALIDATION_GATES_4B` is a dict of 20 **strings**. It is written into
`JWL_04B_visual_block_plan.json` and never compared to anything. There is no
`assert`, no threshold comparison, and no pass/fail field anywhere in the
notebook. Every S-rule in rev 8 §8 is descriptive text here.

### P8 · The 4A dependency is unenforced, and would fail soft if it were

`load_4a_bundle` is **defined once and called zero times**. If it were called:

```python
validation_passed=bool(data.get("validation_passed", False))
```

`outputs/logs/JWL_04A_validation_ledger.json` has keys
`[notebook, implementation, blind_status, execution_status, accessibility_field,
action, action_landscape, validation_gates, per_temperature, not_taken]` —
**no `validation_passed`, no `quantities`**. So the call returns
`validation_passed=False, quantities={}` silently. Rev 8 §6 requires 4B to *raise*
rather than silently substitute. (The ledger does not in fact carry saddle fields —
`interior_stationary_points: []` — so B3 is not violated in substance, only
unchecked.)

### P9 · S18 rank is asserted, not justified

```python
def low_rank_basis_coefficients(K, retained_modes: int = 3):
    ...  "coefficient_label": ["level", "trend", "curvature"][:retained_modes]
```

Three modes, hardcoded, labelled unconditionally — on a kernel of invented
Gaussians (`center = 1 + 2.2 log10(T/260+1)`, `width = 0.55 + 0.20 log10(...)`),
not the forward model of §5i.3. Each row is then normalised to unit integral,
which discards exactly the diagnostic §5i.3 declared: row sums drifting
`1.005 → 0.909` from the level-cap truncation. S18 requires the retained rank be
justified against the singular spectrum; here the spectrum is of a different
matrix and the rank is a default argument.

### P10 · S12's domain assertion is absent

```python
np.log(np.maximum(1.0 - g*n, 1e-300))              # clamp, not assert
np.where(N < 0.999/G, a_g(N, G), np.nan)           # both branches evaluated
```

The saved output carries `RuntimeWarning: invalid value encountered in power` —
that is `a_g` evaluated at `1 − gn < 0`. S12 requires `assert 1 − g n > 0` at every
evaluation point; clamping to `1e-300` and letting NaN through is the failure mode
the rule was written against.

### P11 · S13's diagnostic is plotted in a form that hides the thing being tested

`plot_htheorem_scaling` plots `|Ṡ|` on log–log. Re-running the cell:

```
     eps     Sdot_chain    Sdot_repaired
   1e-06     -2.441e-08        2.121e-10
   3e-06     -7.177e-08        1.908e-09
   1e-05     -2.221e-07        2.121e-08
   3e-05     -5.196e-07        1.908e-07
   1e-04     -1.993e-08        2.121e-06     ← Ṡ_chain crossing zero
   3e-04     +1.462e-05        1.909e-05

slope(repaired)   = 2.000   ✓   (rev 8: 2.000)
slope(chain-rule) = 0.715   ✗   (rev 8: 0.943)
```

`Ṡ_chain` changes sign inside the probe window, so the fitted exponent is
contaminated — 0.715, not 0.943. The absolute value erases the sign, which *is*
the §5e.4 anomaly. No slope is extracted and no threshold is applied. S13 asks for
`Ṡ` printed in both signs and calls a linear dependence a fail.

### P12 · Sector amplitudes contradict §11

```python
amplitude = math.exp(0.62*sector_n) / math.factorial(max(sector_n-1, 0))
```

peaks at small `n`; §11 records the true `Σ_n Ω_n` as dominated by `n = n_max` at
every `u`. `JWL_04B_sector_decomposition.png` therefore shows the inverted
ordering.

### P13 · minor

- `conserved_pair_quads` uses `(i,j) < (k,l)`, which includes `(0,2)→(1,1)` but not
  `(2,0)→(1,1)`. The `Ṡ ≥ 0` argument survives any quad subset (each term is
  `(X−Y)ln(X/Y) ≥ 0`), so this is not fatal, but the stationary state is then
  detailed-balanced on a lopsided subset.
- `np.trapezoid` requires numpy ≥ 2.0 — worth pinning in `requirements.txt`.
- `metadata.jewel_status.figure_count = 21`; the run returned `figures_created: 19`.

---

## 3 · Mathematica M04B — findings

### M1 · A check that cannot fail

```wolfram
cPrimeEqualsTwoC = TrueQ[Simplify[cp == 2 c /. cp -> 2 c]];
```

The replacement fires first, giving `Simplify[2c == 2c] → True`. This returns
`True` for any physics whatsoever. It is in `criticalChecks`, it feeds
`validation_passed`, and `tests/test_mathematica_records.py:107` asserts it.

### M2 · A3 is hardcoded — and the derivation is 90 % done

```wolfram
hagedornThresholdC      = 1.0;    (* "mathematica" -> 1.0, "python_value" -> 1.0 *)
matrixElementThresholdCp = 2.0;   (* 2.0 vs 2.0 *)
```

Both sides of both "cross-checks" are literals in the same file. Brief A3 said
derive `max(1/2, c)`, don't tabulate it.

**The material is already there and correct.** The emitter's convergent closed form

```
I(u,c) = e^{cu} π (1 − e^{−2cu}) / [(1 − e^{−u}) sin(2πc)]
```

is right (I re-derived it: `t = e^x`, `s = 2c+1`, `∫₀^∞ t^{s−1}/[(t+1)(t+e^{−u})]dt`),
and so is `hagedornLogSlopeExpected`:

```
dlnI/du = c + 2c/(e^{2cu} − 1) − 1/(e^u − 1)
        = 1/2 + u(c²/3 − 1/12) + O(u²)        (u → 0)
        → c                                   (u → ∞)
```

Both limits, plus A2's monotonicity, give `sup_u dlnI/du = max(1/2, c)` and hence
threshold `c = 1`, `c′ = 2c = 2`. Numerically, from that formula alone:

| c | 0.0001 | 0.25 | 0.5 | 0.75 |
|---|---|---|---|---|
| `sup_u` | 0.500000 | 0.500000 | 0.500000 | 0.750000 |
| `max(1/2,c)` | 0.500000 | 0.500000 | 0.500000 | 0.750000 |

matching rev 8 §5b's table (`c = 0.75 → 0.7500`) exactly. The emitter **computes
`hagedornSmallULimit` and then never uses it or records it** — the variable is
assigned at line ~85 and never read again. Four lines finish A3:

```wolfram
hagedornSupLaw = Simplify[Max[hagedornSmallULimit,
                   Limit[hagedornLogSlopeExpected, u -> Infinity]]];   (* Max[1/2, c] *)
hagedornThresholdC = c /. First[Solve[hagedornSupLaw == 1 && c > 1/2, c]];  (* 1 *)
matrixElementThresholdCp = 2 hagedornThresholdC;                            (* 2 *)
cPrimeEqualsTwoC = TrueQ[matrixElementThresholdCp == 2 hagedornThresholdC];
```

The declared caveat (`literal_integral_convergence: "-1/2 < c < 1/2"`) is honest
and should stay — the threshold lives outside the strip and reaches it by the
continuation of the closed form, which is worth saying in one line.

### M3 · The Stirling limit is not proved; an alias reports that it is

```wolfram
stirlingMarginalProof = sPrimeIdentity;
```

A literal alias of the A4 derivative identity. Brief A4's last item —
`∂lnW_g/∂N → Log[a_g(n)/n]` as `G → ∞` at fixed `n = N/G`, which rev 8 §5g.1 only
has converging as `1/G` — is not attempted. The record's
`stirling_limit.verified_by_derivative: true` and the pytest assertion on it both
describe a different theorem.

### M4 · Three more entries in `criticalChecks` that cannot fail

```wolfram
alpha0 = 0.0054; alphaInf = 1.6449;      (* typed in, not read from any artifact *)
zetaStripEmpty = TrueQ[2.6449 >= 1.0054];        (* always True *)
routeCExternalCurlZero = True;                   (* literal *)
anchorRelationOK = |1 − e^{−2.5184} − 0.91941| < 2e-6;   (* circular, see P5 *)
```

Of the 15 entries in `criticalChecks`, **9 are genuine** (spec hash, admissibility,
monotonicity, bound limits, Hagedorn log-slope, `a_g` endpoints, `s′` identity, Wu
equivalence, generating-function series + endpoints) and **5 are vacuous or
circular** (`cPrimeEqualsTwoC`, `stirlingMarginalProof` as a duplicate,
`zetaStripEmpty`, `routeCExternalCurlZero`, `anchorRelationOK`).
`validation_passed: true` is therefore weaker than it reads.

### M5 · Part D is satisfied in shape, not in substance

Brief D's complaint about M04A was that the record "carries no results, so it
cannot detect a disagreement between the two implementations." M04B's record has
the right JSON shape, and `test_m04b_symbolic_closure_contract_if_present`
iterates it correctly. But **every `python_value` is a constant typed into the
`.wl` file** — none is read from a Python artifact. The five numeric
cross-checks:

| field | mathematica | python_value | status |
|---|---|---|---|
| `bound_series` | 0.5 | 0.5 | real (but the Python side is a literal) |
| `hagedorn_threshold_c` | 1.0 | 1.0 | both hardcoded — self-comparison |
| `matrix_element_threshold` | 2.0 | 2.0 | both hardcoded — self-comparison |
| `s_prime_identity` | 0 | 3.1e-10 | real (Python side a literal from the spec text) |
| `anchor_g_from_D` | 0.9194116 | 0.91941 | circular |

If `scripts/jwl04a_saddle_structural_bound.py` changed its answer tomorrow, this
record would not notice. S4 is still open. The fix is to have the emitter `Import`
the Python JSON (`outputs/logs/JWL_04A_saddle_n_sweep_corrected.json`,
`JWL_04B_energy_dependent_g.json`) and pull the comparison values from there.

### M6 · `monotonicityProved` is brittle

```wolfram
monotonicityProved = TrueQ[monotonicityReduce === (u > 0)];
```

Structural identity, not logical equivalence. It happened to return exactly
`u > 0`, so it passed — but a correct proof returned as `0 < u < ∞` would silently
report `False` and fail the whole record. `Reduce[Implies[u > 0, D[flatBound[u],u] < 0]]`
or `Resolve[ForAll[...]]` compared with `True` is the robust form.

### M7 · The `.nb` is a shell

Six input cells, all of which duplicate the emitter, then `Get` the emitter. A
front-end evaluation and a headless run do produce the same artifact (which is
what `test_notebooks_call_their_emitter` checks), but the notebook itself contains
no exposition of the results, and cell 3's comment defers B1 entirely to the
emitter. Brief items B2, B3, B4 have no notebook presence at all.

---

## 4 · Suggested order of repair

1. **M04B, small and immediate.** Delete `cPrimeEqualsTwoC`'s tautology and finish
   A3 from `hagedornLogSlopeExpected` (four lines above). Drop
   `stirlingMarginalProof` or implement the Stirling limit. Drop
   `zetaStripEmpty`, `routeCExternalCurlZero` and `anchorRelationOK` from
   `criticalChecks` — keep them in `cross_check` as recorded facts, not as
   validators. Harden `monotonicityProved`. Point the `python_value` fields at the
   Python JSON artifacts. Update the pytest assertions to match.
2. **04B, structural.** Replace the `*_reference` family with the corrected DP on
   the real spectrum (§6 B1/B2). The block that survives untouched is cells 23–24.
3. **04B, gates.** Turn `VALIDATION_GATES_4B` from strings into callables that
   return `(bool, value)`, and make cell 8 call `load_4a_bundle()` and raise.
4. **The anchor.** Decide whether `E_acc` is supplied or `g` is fitted, then either
   report `g*` against 0.91941 with its residual (S19) or stop calling 0.91941 a
   prediction. Until then the `ENDPOINT_G_VALUES` label "Jewel g*" should read
   "accessibility law at D_⊥", since that is what it is.

## 5 · Not opened

`outputs/_blinded_until_JWL05/` was not read, listed or touched.
