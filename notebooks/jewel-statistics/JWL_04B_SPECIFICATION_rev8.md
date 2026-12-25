# JWL_04B specification — rev 8

**Written 6 Sep 2026, before `JWL_04B` is executed.** Supersedes revs 1–7, all retained
unmodified. `JWL_04B` is a scaffold: 13 cells, 0 executed,
`EXECUTION_STATUS = "scaffold_only_not_executed"`.

Rev 2 added §5b: the absence of the saddle is a **bound on the state count**, in closed
form. Rev 3 added §5c (the exact symmetry of `Ω_J`, which is where the bound comes from)
and §5d (the generating-function / Mellin layer). Rev 4 added §5e: the kinetics and the
H-theorem implied by that symmetry — including a failure mode specific to IHD's
`g_I = 1 − e^{−D_I}`, and its repair.

**Rev 5 was a consistency pass**, listed in §5f. Its retraction was §5e.1: rev 4 called
`|M_hp|²` symmetry an independent assumption about the probe; it is a theorem for any
Hermitian coupling, and the KMS relation survives arbitrary Hermitian weighting.

**Rev 6 added §5g: two upgrades and one restriction on §5e.** The upgrades close the chain
— `a_g` is *derived* from `W_g` rather than fitted to Wu, and for fixed `g` the state-count
entropy and the per-state entropy are the same object, not two levels. The restriction:
§5e.5's repair covers only `g_i = g(n_i)`; for a `g` depending on the whole state the
1-form is not exact and no entropy functional exists. §5g.3 gave the exact integrability
condition and three ways out.

**Rev 7 records the answer: `D_I` is a field the geometry supplies, not a functional of the
gas — route (c).** §5h. The H-theorem becomes unconditional, integrability is not a
question, `S_acc = k_B ln Ω_J` is correct as originally written, and G10 does not fire. The
DP now accepts a per-bin `g(ε)`; verified that no `g(ε)` profile moves the saddle bound
(0 of 36, max `0.5044`). Two obligations follow, both in §5h: the corpus definition
`D = −ln Tr(ρE_acc)` must name *which* `ρ`, and Gate 4's single `α_T` measures a spectrum
average of `g(ε)`, which limits what decision rules R2/R3 can conclude.

**Rev 8 discharges both of those obligations.** §5i: `ρ` is the **equilibrium state**,
which closes route (c) by construction rather than by intent, and makes `g` a **fixed
point** `g = 1 − Tr[ρ_eq(g)E_acc]` rather than a free parameter — so IHD predicts `α_T`
with zero free parameters where Gate 4 grants one per temperature. And `α_T` is a linear
transform of `g(ε)` whose kernel is computable *before* Gate 4 runs: eight temperatures
resolve **two to three** features of `g(ε)`, not a profile.

This document does two things. §1–§5e record five corrections to the 4A counting layer,
each independently verified, plus the structural results that survive them. §6–§11 are the
frozen specification 4B is built against.

**One constraint recurs in three independent places** and should be treated as the
skeleton of the whole exclusion layer: `n < 1/g`. It is acceptance criterion J3's
saturation ceiling, the degree of the per-orbital generating polynomial (§5d.5), and the
domain of the availability factor that makes the Boltzmann collision operator vanish at
equilibrium (§5e.2).

**Headline: the saddle is a Hagedorn condition on the single-particle density of states,
and the particle–hole state count cannot meet it.** For a flat DOS the admissibility factor
`θ_h(1−θ_p)` alone caps `d lnΩ/du` at exactly **1/2**. A saddle needs 1, which requires the
DOS to grow by a factor of `e` per `k_B T`. The 1D Lieb–Liniger DOS falls as `E^{-1/2}`.
Measured on the real spectrum at 10× resolution: **0.4976** — the flat-DOS value. No
exclusion parameter, no pair number, and no sum over sectors changes this, because none of
them is a DOS growth rate.

---

## 1 · Established, and not to be re-derived

**1a · The particle–hole admissibility measure.** Unchanged and correct:

```
dμ₁ = ρ_t(k_h) ρ_t(k_p) θ_h (1 − θ_p) dk_h dk_p
```

`θ_h(1−θ_p)` is admissibility — remove only from an occupied state, add only to an empty
one — not population weighting. Frozen.

**1b · Subsets already carry indistinguishability.** The DP works with subsets `H ⊂ 𝒪`,
`P ⊂ ℰ`, `|H| = |P| = n`. The `(n!)⁻²` divisor must not be applied again on top; it belongs
to the ordered-integral construction it was invented to repair. Unchanged.

**1c · The occupied/empty split does not overdraw.** `occ_j + emp_j = N_j` exactly, so `A`
drawing `m_h` from `occ_j` while `B` draws `m_p` from `emp_j` never exceeds a bin's
capacity. This was checked specifically because it looked like a candidate double-count;
it is not one. The split is mean-field (fractional occupancies, not a sampled
configuration) and is declared as such, not repaired.

**1d · The A/B factorisation is exact given 1c.** `ΔE_total = Σ ε_p − Σ ε_h` separates, so
`Ω_n(U) = Σ_E A_n(E) B_n(E+U)`. Unchanged.

---

## 2 · Five corrections

### C1 · The bin cap discarded most of the orbital inventory — **the load-bearing one**

`_choose_n_spectrum` capped `m ≤ floor(N_j)`. The orbital counts are real numbers
(`occ_j = 2 L_eff ∫ ρ_t θ dk`), and with 1040 bins over 14–30 occupied orbitals the typical
bin holds `occ_j ≈ 0.01`. `floor(0.01) = 0`, so the entire bin was dropped — including its
`m = 1` term, whose weight `C(N,1) = N` is perfectly well defined for `N < 1`.

`Σ_E A_1(E)` must equal `Σ_j occ_j` exactly; it is a plain linear sum. It did not:

| T (nK) | occupied inventory | `A_1` under `floor(N)` | kept | `A_3` under `floor(N)` | `A_3` corrected |
|---|---|---|---|---|---|
| 260 | 13.673 | 2.117 | **15.5%** | 0 (sector empty) | 390.9 |
| 840 | 18.928 | 4.432 | **23.4%** | 5.65 | 1044 |
| 3911 | 30.052 | 11.315 | **37.7%** | 174.3 | 4246 |

The all-NaN 260 nK exclusion row in `JWL_04A_exclusion_n2.json` is this cap, not a physical
absence of states — and 260 nK is the only temperature the source certifies as deep
Tonks–Girardeau.

**Fix.** Cap on the domain of the weight itself, `N − g(m−1) > 0`, so `m = 1` is always
admissible. Sum rule now exact to `1.11e-16` across every run. The legacy cap is retained
as `legacy_floor_cap=True` for reproducing frozen 4A outputs, and is pinned by a test so it
cannot become the default again.

### C2 · `D_eff` must be evaluated at the saddle, and there it is not an independent test

The code reported `D_eff = 2(1 + max_u α)`. `α` runs — that is the headline of 4A §A — so
the maximum over the grid is an upper envelope, not the exponent at the saddle.

With `α(u) ≡ dlnΩ/dlnu = u · dlnΩ/du` and the saddle condition `dlnΩ/du = 1`:

```
α(u_*) = u_*        hence        D_eff(u_*) = 2[1 + α(u_*)] = 2(1 + u_*)   IDENTICALLY
```

Verified to `1e-8` on three closed-form `Ω` with running exponents, and to 0.4% on the
840 nK n=3 sector (2.977 against 2.990). The pre-correction table already showed it
without naming it: `JWL_04A_multipair_saddle.csv` has `max_alpha` and `u_star` agreeing to
3–4 figures in every row (0.7483/0.7469, 1.6134/1.6097, 33.699/33.625).

**Consequence.** `D_eff > 2` at the saddle reduces to `u_* > 0`, which any saddle at
positive `u` satisfies. It carries no information beyond the saddle location. It is not
retained as a decision rule; see §8.

The envelope overstates: 840 nK n=3 read 3.284 against the true 2.977; on `exp(2√u)` it
reads 14.65 against 4.00.

### C3 · `α > 0` somewhere does not imply a saddle

The `local_exponent` docstring asserted "a saddle exists if and only if α > 0 somewhere."
True for constant `α` only. Counterexample on the frozen data: **840 nK, n = 2, exclusion
on — reported `D_eff = 2.2415 > 2`, and `max_u dlnΩ/du = 0.172`, which never reaches 1.
There is no saddle in that sector.** `u_star_excl` was `null` in the same JSON row.

The `u_*` values quoted as the two-pair result, ≈ 0.39–0.53, are the **n = 3** rows
(0.4952 at 840 nK, 0.4075 at 3911 nK). The two-pair sector had no saddle at any
temperature.

Separately, `jwl04a_deff_and_factorials.py:57` writes `"u_star": alpha if alpha > 0 else
None` — the `u*` column of `JWL_04A_factorial_sectors.csv` contains `α`, not a location
in `u`.

### C4 · Support-boundary artifact

`np.gradient` uses a one-sided difference at each array end, and at the edge of the
supported window `Ω` falls off a cliff. Left in, the last retained point of the 840 nK n=1
sector gave `α = −3.0e-10`, printing `D_eff = 2.0000`, while the interior exponent was
`α = −0.157` (`D_eff = 1.685`). `saddle_exponent` now trims `edge_trim=3` points from each
end before any exponent, derivative or saddle statistic.

### C5 · The comparison baseline was Maxwell–Boltzmann, not the Bose endpoint

`exclusion=False` used `N^m/m!`. The `g = 0` endpoint is `C(N+m−1, m)`. `N^m/m!` is its
large-`N` limit and undercounts by up to 55% in sparse bins (`N=3, m=3`: 4.50 against
10.00). So the exclusion-vs-unconstrained contrast in 4A measured *Fermi against
Boltzmann*, not *Fermi against Bose*. Retained as an explicitly labelled MB reference.

---

## 3 · Where generalized exclusion enters — and where it cannot

**The inertness theorem.** If exclusion enters as a factor multiplying an already-counted
`Ω_n(u)`,

```
Ω_n^J(u) = X_g(n) Ω_n(u)   ⇒   ∂ln Ω_n^J/∂ln u = ∂ln Ω_n/∂ln u
```

identically, so the saddle and `D_eff` are unchanged. **Any `u`-independent exclusion
factor is dynamically inert.**

This condemns the global Haldane count as an input: `W_g(G,N)/W_1(G,N)` depends on `(G,N)`
only, so it *is* an `X_g(n)`. Feeding it in downstream would do nothing.

**The admissible placement is per energy bin, and only there.** Replace `C(N_j,m)` by

```
W_g(N, m) = Γ[N + (m−1)(1−g) + 1] / ( m! · Γ[N − g(m−1)] )

  g = 1 → Γ(N+1)/(m! Γ(N−m+1))  = C(N, m)       Fermi
  g = 0 → Γ(N+m) /(m! Γ(N))     = C(N+m−1, m)   Bose
```

Both endpoints verified exact to `1e-12` over `N ∈ {2, 3, 3.7, 8, 25, 120.5}`,
`m ∈ {1,2,3,4}`. Applied per bin and then convolved, `g` reshapes `Ω_n(u)` rather than
rescaling it. `Σ_E A_n(E)` is monotonically decreasing in `g`, as it must be.

**This is already the cell decomposition** `Ω_J(U) = Σ_{N_i} Π_i W_g(G_i,N_i) δ(U − Σ ε_i N_i)`.
The DP was energy-local before the correction; only the per-bin coefficient needed
replacing. No restructuring.

---

## 4 · Identifiability, and why IHD stays diagonal here

A 2×2 mutual-exclusion matrix under the particle–hole constraint `N_h = N_p = n` gives

```
Δd_h = −(g_hh + g_hp) Δn        Δd_p = −(g_ph + g_pp) Δn
```

so only the **row sums** appear. Four postulated parameters, two measurable combinations:
`ḡ_h = g_hh + g_hp`, `ḡ_p = g_ph + g_pp`. The off-diagonals are not separable from the
diagonals by any observable in this sector.

**Consequence for gate J0 and register item §8.** Any mutual-exclusion matrix here is
observationally equivalent to `diag(ḡ_h, ḡ_p)`, so the particle–hole constraint delivers
the diagonal limit for free. The A/B factorisation enforces it structurally — the two DPs
never couple — which makes J0 checkable rather than merely asserted. **Do not "generalise"
this by coupling A and B**: it buys no observable, and it walks into the unresolved
Anghel–Wu dispute, where the diagonal case is conceded by both parties and the off-diagonal
case is not.

`ḡ_h ≠ ḡ_p`. The sectors are strongly asymmetric — at 840 nK, 18.9 occupied against 482.8
empty orbitals — so the symmetric one-parameter reduction `ḡ_h = ḡ_p` is not available and
must not be assumed.

---

## 5 · The result that survives

`scripts/jwl04a_saddle_n_sweep_corrected.py`, 84 sectors:
T ∈ {260, 840, 3911} nK × g ∈ {1.0, 0.75, 0.5, 0.0} × n ∈ 1…7.

```
saddles found                                      0 of 84
max over ALL sectors of max_u dlnΩ/du         0.4919      (needs 1.0)
A_1 sum-rule worst relative error             1.11e-16
```

*(0.4919 is the 4A bin resolution, `de/T = 0.025`. At 10× finer binning the same
quantity reads **0.4976**, converging on the analytic 1/2 of §5b/§5c. Both numbers are
correct at their own resolution; the headline quotes the converged one. No sector gains a
saddle at either resolution.)*

`max_u dlnΩ/du` at 840 nK, g=1, by pair number:

```
n     1        2        3        4        5        6        7
   -0.021   +0.105   +0.440   +0.471   +0.476   +0.477   +0.477
```

**It saturates near 0.477 and turns over.** Adding pairs does not approach the threshold,
so the negative result is not a statement about `n ≤ 3`. The hard cap `n ≤ N_1D` (18 at
840 nK) is not the binding constraint; saturation is.

**Exclusion barely moves it.** `g = 1` against `g = 0` at n=3, 840 nK: 0.4395 against
0.4524 — about 3%, against a factor-of-two gap. Generalized exclusion is not going to
produce this saddle, and the `g`-sweep is the evidence, not an assumption.

**Honest reading.** The pre-correction saddle was an artifact of C1. The envelope values
still print above 2 for n ≥ 2 (2.15–3.18), which is exactly why C2 matters: those numbers
are `2(1 + max_u α)` for sectors with no saddle.

---

## 5b · The bound. Why no saddle exists, in closed form

`scripts/jwl04a_saddle_structural_bound.py`. This section is why §5 is not a statement
about Dataset 001.

**Step 1 — the admissibility factor has an exact integral.**

```
∫ dx θ(x)[1 − θ(x+u)]  =  ∫ dx 1/[(e^x+1)(e^{−(x+u)}+1)]  =  u/(1 − e^{−u})
```

Verified against quadrature to `4e-16`.

**Step 2 — its log-derivative is capped at 1/2.**

```
d/du ln[ u/(1−e^{−u}) ] = 1/u − 1/(e^u − 1) = 1/2 − u/12 + u³/720 − …
```

Exactly `1/2` as `u → 0`, monotonically decreasing, `→ 0` as `u → ∞`. Confirmed in 40-digit
arithmetic; the float form cancels catastrophically below `u ~ 10⁻⁶` and must not be used
there. So for a flat single-particle DOS,

```
Φ'(u) = 1 − dlnΩ/du ≥ 1/2 > 0        for all u.  No saddle, at any n, any g.
```

**Step 3 — only the DOS can lift it, and it must be exponential.** With
`g(ε) = exp(c ε/k_B T)`:

| `c` | DOS growth per `k_B T` | `sup_u dlnΩ/du` | saddle |
|---|---|---|---|
| 0.00 | 1.000 | 0.4995 | no |
| 0.25 | 1.284 | 0.4996 | no |
| 0.50 | 1.649 | 0.5085 | no |
| 0.75 | 2.117 | 0.7500 | no |
| 1.00 | 2.718 | 1.0000 | **YES** |

`sup_u dlnΩ/du = max(1/2, c)`, so the saddle condition is `c ≥ 1`: **the single-particle
DOS must grow by a factor of `e` per `k_B T` of excitation energy.** That is a Hagedorn
condition — `e^{−u} Ω(u) ~ e^{(c−1)u}` is marginal at `c = 1` — i.e. a *limiting
temperature*, a property of the spectrum. It is not a statistics effect, which is why `g`
cannot supply it: `g` enters the per-bin weight, not the DOS growth rate.

**Step 4 — where the 1D gas sits.** `g(E) ~ E^{−1/2}`, so `c < 0`. The measured value on
the real spectrum, at 10× the 4A bin resolution, is `0.4976` — the flat-DOS value to within
grid error. **The spectrum contributes nothing.** `lnΩ_total` rises only 3.88 nats over
`u ∈ [0.003, 20]` while the Boltzmann cost over the same range is 20, and `Φ_J` is monotone
increasing with its minimum at the `u → 0` boundary.

**Step 5 — what the convolution route was actually measuring.** `multi_pair_omega` builds
`Ω_n` from an `Ω_1` with `Ω_1(0) = 0`, so the `n`-fold convolution vanishes as a power at
the origin and `dlnΩ_n/du ~ p_n/u` **diverges** at small `u`, crossing 1 at `u_* = p_n`.
Against `JWL_04A_multipair_saddle.csv`, `n = 2…40`:

```
u_* = 0.8653 n − 0.9865        max residual 2.9e-03
```

Exactly linear over a factor of 20 in `n`. A saddle location proportional to pair number is
a property of convolving a function that vanishes at the origin, not of a transition. The
exact DP has `Ω_n(0) > 0` — degenerate near-Fermi rearrangements cost nothing — which
removes the divergence and with it the saddle.

**Consequence.** The two criteria have come apart and must be stated separately from here
on:

| | achievable in the state count? |
|---|---|
| `D_eff > 2` | **Yes.** The multi-pair envelope reaches 2.15–3.18 for `n ≥ 2`. |
| A saddle of `Φ_J` | **No**, unless the DOS satisfies `c ≥ 1`. |

They were conflated by the constant-`α` assumption (C3). IHD must now say which one it
predicts. If it predicts `D_eff > 2`, that is met and testable on this spectrum. If it
predicts a saddle, it is predicting a limiting temperature, and this spectrum falsifies it.

---

## 5c · The exact symmetry of `Ω_J`, and why the bound is 1/2

**The identity.** For Fermi occupations, pointwise in the integrand,

```
θ(x+u)[1 − θ(x)]  /  { θ(x)[1 − θ(x+u)] }  =  e^{−u}
```

Verified to `0.0e+00` at `u = 1`, `6.9e-18` at `u = 4`. Because it holds *pointwise*, no
density of states can spoil it, and it integrates to

```
Ω_J(−u) = e^{−u} Ω_J(u)          exactly, for any spectrum
```

This is detailed balance / KMS. It survives multi-pair and exclusion — tested on the
corrected DP at 840 nK, `g = 1`:

| n | u | `Ω(−u)/Ω(u)` | `e^{−u}` | rel. err |
|---|---|---|---|---|
| 1 | 1.0 | 0.367953 | 0.367879 | 2.0e-04 |
| 2 | 1.0 | 0.368704 | 0.367879 | 2.2e-03 |
| 3 | 4.0 | 0.018419 | 0.018316 | 5.6e-03 |

Residuals are grid discretisation and grow with `n` as expected.

**The consequence.** Define the symmetrised count

```
Ω̂(u) ≡ e^{−u/2} Ω_J(u)     ⇒     Ω̂(−u) = Ω̂(u)     (even)
```

For a flat DOS this is `Ω̂(u) = u / [2 sinh(u/2)]`, manifestly even.

**This is where 1/2 comes from.** `Ω̂` even ⇒ `dΩ̂/du = 0` at `u = 0`. Writing
`Ω_J = e^{u/2} Ω̂`,

```
d lnΩ_J/du = 1/2 + d lnΩ̂/du
```

and the second term vanishes at `u = 0` **by symmetry**. So `d lnΩ_J/du|_0 = 1/2` is not a
property of the Lieb–Liniger spectrum — it is forced by detailed balance. §5b's bound and
this symmetry are the same statement.

**The saddle, restated.** `d lnΩ_J/du = 1` becomes

```
d lnΩ̂/du = 1/2
```

**the symmetrised state count must grow at rate 1/2.** For a flat DOS `Ω̂` decreases in
`|u|`, so it cannot. This is the cleanest form of the criterion and 4B should use it: it
separates the part fixed by equilibrium (the `e^{u/2}`) from the part that carries physics
(`Ω̂`).

## 5d · Generating functions, Mellin, and what the zeta framing does and does not give

**5d.1 · The dictionary is right.** With `Ω ~ u^α`, `s ≡ α + 1 = D_eff/2`, and the saddle
`α(u_*) = u_*` becomes `s_eff(u_*) = 1 + u_*`. Equivalent to §5b's
`D_eff(u_*) = 2(1 + u_*)`.

**5d.2 · `s > 1` is NOT the saddle criterion.** `s > 1 ⟺ α > 0 ⟺ Ω increasing`. Measured on
the corrected `Ω_J` at 840 nK:

```
u        0.003   0.03    0.30    1.00    3.00   10.02
s_eff    1.0015  1.0148  1.1436  1.4283  1.9753 2.6227
```

`s_eff > 1` across the entire window — and there is still no saddle. Near the IR edge

```
s_eff(u) = 1 + u/2 + O(u²)        while the saddle needs        s_eff(u) = 1 + u
```

The factor of two is §5b/§5c again, in these coordinates. This is the useful thing the
zeta framing does: it makes the obstruction a slope comparison.

**5d.3 · The `s = 1` / ζ-pole alignment is a tautology, not evidence.** `D_eff = 2 ⟺ s = 1`
is the definition of `D_eff`. The Mellin IR boundary `Re s < α₀ + 1` is the definition of
Mellin convergence. Both say `Ω ~ E⁰`, and the ζ pole at `s = 1` is the harmonic series
diverging. Three restatements of one marginal logarithmic integral. Nothing is transferred
from `ζ` to Jewel by matching them, and the correspondence would hold for any state count
whatsoever. It is not registered as a result.

**5d.4 · The Mellin strip is EMPTY on the real `Ω_J`.** Measured at 840 nK, `g = 1`:

```
α₀   (u ∈ [0.003, 0.03])  = +0.0054     s₀   = 1.0054
α_∞  (u ∈ [8, 20])        = +1.6449     s_∞  = 2.6449

strip requires  α_∞ + 1 < Re s < α₀ + 1,  i.e.  2.6449 < Re s < 1.0054   -- EMPTY
```

The accessible DOS gets *steeper* with energy, so `ζ_J(s) = ∫ Ω_J E^{−s} dE` is not an
ordinary transform here and needs analytic continuation or a regulator. This is normal in
spectral zeta theory but must be declared, not assumed away.

**5d.5 · The per-orbital generating function `𝒢_g(x)` — answered, with an obstruction.**
The Haldane weight at `N = 1` reduces to a generalized binomial with an `m`-dependent top:

```
W_g(1, m) = C( (m−1)(1−g) + 1 , m )
```

so `𝒢_1(x) = 1 + x` and `𝒢_0(x) = 1/(1−x)` as required. But for `0 < g < 1`:

| g | 1/g | coefficients `m = 0…5` |
|---|---|---|
| 1 | 1 | 1, 1, 0, 0, 0, 0 |
| 3/4 | 1.333 | 1, 1, 0.15625, **−0.0625**, 0.01709, 0 |
| 1/2 | 2 | 1, 1, 0.375, 0, **−0.0391**, 0 |
| 1/3 | 3 | 1, 1, 0.55556, 0.17284, 0, **−0.0302** |
| 0 | ∞ | 1, 1, 1, 1, 1, 1 |

Every coefficient beyond the Haldane domain `m < 1 + 1/g` is negative or zero. So:

1. `𝒢_g` is a **polynomial of degree ⌈1 + 1/g⌉ − 1**, not a power series, and that degree is
   exactly the FES saturation ceiling `n ≤ 1/g` already carried by acceptance criterion J3.
2. The series closes by itself — coefficient exactly 0 — **only when `1/g` is an integer**
   (verified for `g = 1, 1/2, 1/3, 1/4`). For every other `g` the next coefficient is
   strictly negative and must be cut by hand.

**Consequence for the product construction.** `𝒵_J(q,g) = Π_j 𝒢_g(q^{ε_j})` is therefore not
available for general `g`: a state count cannot have negative coefficients, and the cut is
an imposed cutoff rather than an algebraic property. **Haldane statistics does not
factorise over individual orbitals** — which is precisely why `W_g(G,N)` is defined on a
box of `G` states. The DP's per-*bin* `W_g(N_j, m)` with the domain cap is the correct
object and is already what §3 specifies. The generating-function route reproduces it; it
does not replace it.

**5d.6 · The cluster coefficients `c_r(g)` already exist in the literature.** The expansion
`ln Z_J = Σ_r c_r(g) Z_1(rβ)/r` with `c_r(0) = 1`, `c_r(1) = (−1)^{r+1}` is the FES
cluster/virial problem, and the acquisition register already holds the papers that solve
it: **P3-41 Isakov** (*PRL* **73**, 2150), **P3-42 Nayak & Wilczek** (*PRL* **73**, 2740 —
low-temperature properties, fluctuations, duality), **P3-43/44 Murthy & Shankar** (*PRL*
**73**, 3331 and **72**, 3629 — 1D thermodynamics and the second virial coefficient). 4B
should compute `c_r(g)` and compare against these, not derive them from scratch. Note also
that `r` is a fugacity/cycle index entering as `Z_1(rβ)`; it is **not** the pair number `n`.
Any alignment between `r = 2` and a two-pair sector is coincidental, and in any case there
is no two-pair saddle (§5b).

---

## 5e · From the symmetry to the H-theorem. What closes, and what does not

The proposed chain is
`Ω_J(−u) = e^{−u}Ω_J(u) → detailed balance → C_J[f_eq] = 0 → Ṡ_J ≥ 0`.
It closes, with **one missing link** and **one hazard that is specifically IHD's**.

**5e.1 · There is no missing link. CORRECTED in rev 5.**

Rev 4 stated that detailed balance for the *rates* needs `|M_hp|²` symmetric under
`h ↔ p`, and registered that as an independent assumption about the probe. **That was
wrong, and rev 5 retracts it.** The symmetry is derived, not assumed:

1. For any **Hermitian** coupling `V`, `⟨h|V|p⟩ = ⟨p|V|h⟩*`, so `|M_ph|² = |M_hp|²`
   identically. Verified to `0.00e+00` on random Hermitian `V` (40×40); a non-Hermitian
   control fails, as it must. Every physical probe coupling is Hermitian, so
   microreversibility is automatic and is not a property of the protocol.
2. The KMS relation **survives arbitrary Hermitian `|M|²` weighting**. Writing
   `Ω̃(u) = Σ_{hp} |M_hp|² θ_h(1−θ_p) δ(ε_p−ε_h−u)` and relabelling `h ↔ p`,

   ```
   Ω̃(−u) = e^{−u} Ω̃(u)
   ```

   Verified to `≤ 1.6e-14` for unweighted, random-Hermitian, and strongly growing
   (`e^{0.7}` per `k_B T`) weights.

So §5c's symmetry, `C_J[f_eq] = 0`, and the H-theorem of §5e.3 all stand **without** any
assumption about the probe. §5e.2–§5e.5 are strengthened by this correction, not weakened:
what rev 4 assumed, rev 5 derives.

**What `|M|²` does change is the bound, not the symmetry.** With
`|M|² = exp[c′(ε_h+ε_p)/2k_BT]`:

| `c′` | `\|M\|²` growth per `k_B T` | `sup_u dlnΩ̃/du` | saddle |
|---|---|---|---|
| 0.0 | 1.000 | 0.4994 | no |
| 1.0 | 2.718 | 0.5085 | no |
| 1.5 | 4.482 | 0.7500 | no |
| 2.0 | 7.389 | 1.0000 | **YES** |
| 2.5 | 12.182 | 1.2500 | YES |

Threshold at `c′ = 2`, exactly the §5b DOS condition at `c = c′/2 = 1`: the matrix element
and the density of states enter the bound **identically**, because both multiply the
admissibility factor and neither touches it. This sharpens falsifier G4 into a measurable
number rather than a warning — see §9.

**5e.2 · The availability factor is forced by the counting — not chosen.** Requiring the
stationarity condition `n/a(n) = 1/ξ` to reproduce Wu's occupancy gives, uniquely,

```
a_g(n) = (1 − g n)^g · (1 + (1−g) n)^{1−g}
```

`g = 1 → 1 − n` (Fermi), `g = 0 → 1 + n` (Bose), both exact. Verified against a direct
solve of `w^g(1+w)^{1−g} = ξ` to `≤ 1.1e-16` over `g ∈ {0, ¼, ½, ¾, 1}`, `ξ ∈ {1.5, 4, 20}`.
Its domain `1 − gn > 0` is the FES ceiling `n < 1/g` — **the same bound as acceptance
criterion J3 and as the degree of the generating polynomial in §5d.5. Three independent
appearances of one constraint.**

The generalized Boltzmann (Uehling–Uhlenbeck) equation is then

```
∂f₁/∂t = Σ [ W f₃f₄ a_g(f₁)a_g(f₂) − W f₁f₂ a_g(f₃)a_g(f₄) ]
```

and `C_J[f_eq] = 0` with `f_eq` = Wu, by construction.

**5e.3 · The entropy, and Ṡ ≥ 0.** With

```
s_g(n) = [1+(1−g)n] ln[1+(1−g)n] − n ln n − (1−gn) ln(1−gn)
```

one has `s_g'(n) = ln[a_g(n)/n]` (verified numerically to `≤ 3e-10` across `g`), which is
the collision invariant, and `Ṡ = ¼ Σ W (Y−X) ln(Y/X) ≥ 0`. Confirmed: **0 of 600**
N- and E-conserving perturbation directions around the stationary state give `Ṡ < 0`, for
constant `g` and for `g = g(ε)`.

**5e.4 · THE HAZARD. It fails when `g` is a functional of the occupations.**

`g = g(ε)` is safe — state-dependence in *energy* costs nothing, because the stationarity
condition is per-state. But IHD's `g_I = 1 − e^{−D_I}` with `D = −ln Tr(ρ E_acc)` depends on
the **state**, hence on the occupations. Then `S = Σ_i s_{g(n_i)}(n_i)` picks up a chain-rule
term,

```
dS/dn_i = ∂_n s  +  ∂_g s · g'(n_i),        ∂_g s = n ln[(1−gn)/(1+(1−g)n)]
```

and the second term is **not** a collision invariant. Near equilibrium the classical term
is `O(ε²)` while the anomaly is `O(ε)`, so the anomaly wins. Measured on `g = 1 − e^{−1.5n}`
at the stationary state:

| | directions with `Ṡ < 0` | log–log slope of `Ṡ(ε)` |
|---|---|---|
| classical part (`∂_n s` only) | 0 of 600 | **2.000** (quadratic — the collision operator is fine) |
| total (with the chain-rule term) | **223 of 600** | **0.943** (linear — and negative) |

Constant `g`: 0 of 600. So the collision operator is never at fault; **the entropy
functional is.**

**5e.5 · The repair.** Do not plug `g(n)` into Wu's entropy. Define instead

```
s̃(n) = ∫₀ⁿ ln[ a_{g(m)}(m) / m ] dm
```

so that `dS̃/dn_i = ln[a/n]` exactly, with no chain-rule term. Then:

- `Ṡ̃ < 0` in **0 of 600** directions (worst value exactly `+0.000e+00`);
- the quadrature derivative matches `ln[a/n]` to `≤ 2.4e-10`, so `s̃` is a genuine state
  function;
- equilibrium is unchanged — `dS̃/dn = (ε−μ)/T` is the same stationarity condition, `f_eq`
  is still Wu with `g` evaluated self-consistently;
- `s̃` is concave on the tested range.

**This is a real constraint on IHD, not a technicality.** If `g_I = 1 − e^{−D_I}` is to
carry a second law, the accessibility entropy `S_acc` must be the integral form `s̃`, not
`k_B ln Ω_J` with `g` substituted after the fact. Those two differ by exactly the anomaly,
and the difference is the H-theorem.

---

## 5f · Consistency audit, rev 1 → rev 5

Every claim across the four earlier revisions and the analysis scripts was cross-checked
for collisions. Four were found. All are resolved here; none of the *results* changed.

| # | Collision | Resolution |
|---|---|---|
| **A** | §5e.1 (rev 4) called `\|M_hp\|²` symmetry an independent assumption; the derivation shows it is automatic for Hermitian coupling and that KMS survives arbitrary Hermitian weighting. Check **S14** told 4B to test something whose answer is known a priori. | §5e.1 rewritten and the claim **retracted**; S14 replaced with the measurable quantity, the growth rate `c′`. |
| **B** | **B4** ("`D_eff > 2` — Retired") read against §5b's table ("`D_eff > 2` — Yes, achievable, 2.15–3.18") as a flat contradiction. It is not: B4 retires it *as a saddle criterion*, §5b affirms it *as a growth statement*. The wording did not carry the distinction. | B4 restated to name the distinction explicitly. |
| **C** | §5 quotes `max_u dlnΩ/du = 0.4919` (4A binning) while the headline quotes `0.4976` (10× binning). Both correct; a reader hitting §5 first sees an unflagged mismatch. | Resolution noted inline at §5, where the number is used. |
| **D** | `src/sector_partition` returned `"alpha": nanmax(alpha)` next to a `u_star` from the correct crossing, so any caller forming `D_eff = 2(1+alpha)` got an envelope — a live contradiction with §5b **inside the shared library**. Same pattern in `plot_04A_deff_sectors.py`, `plot_04A_states_vs_population.py`, `jwl04a_sector_populations.py`. | `sector_partition` rewritten on `saddle_exponent`, fields renamed (`alpha_at_saddle`, `D_eff_at_saddle`, `alpha_max_envelope`, `has_saddle`, `max_dlnOmega_du`); the bare `alpha` key is gone and a test asserts it cannot return. The three plot/analysis scripts carry an explicit envelope annotation at each site. |

**Checked and found consistent:** the `n < 1/g` ceiling across J3, §5d.5 and §5e.2; the
`α(u_*) = u_*` identity across §5b, §5d.1 and the new `sector_partition` contract; the
diagonality argument of §4 against gate J0; §5c's KMS relation against §5e's kinetics; the
`Ω̂` even-function statement against the 1/2 bound. The frozen 4A logs and the
pre-correction sources in `review/pre_correction_backup_20260906/` are untouched, and the
four Gate 4 pre-registration hashes still verify.

**Not yet reconciled, and declared:** the original `jwl04a_exclusion_n2.py` and
`jwl04a_deff_and_factorials.py` still contain the pre-correction estimators. They are kept
byte-identical on purpose, so that the frozen 4A outputs remain reproducible from their own
sources. They are superseded by the `*_corrected.py` scripts and must not be re-run as
current analysis.

---

## 5g · Two upgrades and one restriction on §5e

`scripts/jwl04b_availability_from_counting.py`, `scripts/jwl04b_entropy_integrability.py`.

**5g.1 · `a_g` is DERIVED from the counting, not fitted to Wu.** Rev 5 obtained `a_g` by
requiring the kinetic fixed point to reproduce Wu occupancy, which left the chain link
`W_g(G,N) → a_g(n)` looking like a fit. It is not. Differentiating the Haldane count
directly, at fixed `n = N/G`:

```
∂ ln W_g(G,N) / ∂N  →  ln[ a_g(n) / n ]        as G → ∞
```

Verified across `g ∈ {0, 0.3, 0.6, 1}` and `n ∈ {0.3, 0.8}`, converging as `1/G`
(`4.8e-04` at `G = 2000` → `4.8e-05` at `G = 20000`). So `a_g` is the **marginal entropy
cost of adding one particle**, computed from the combinatorics. The chain
`W_g → a_g → C_J → δS/δn → Ṡ ≥ 0` is closed at every link.

**5g.2 · For fixed `g`, the "two entropies" are one object.** Also verified:

```
(1/G) ln W_g(G, nG)  →  s_g(n)
```

converging as `1/G` (`8.8e-04` at `G = 5000` → `1.1e-04` at `G = 50000`). So
`k_B ln Ω_J` and `k_B Σ_i s_g(n_i)` are the **same** quantity in the Stirling limit, not
two levels of description. They come apart *only* when `g` moves with the state. Any
framing that treats them as distinct for fixed `g` is wrong.

**5g.3 · THE RESTRICTION. The §5e.5 repair covers only diagonal state-dependence.**

`s̃(n) = ∫₀ⁿ ln[a_{g(m)}(m)/m] dm` presumes `g_i` depends on `n_i` alone. IHD's
`g_I = 1 − e^{−D_I}` with `D = −ln Tr(ρ E_acc)` depends on the **whole state**, so
`g_i = g({n_j})`. Then `S̃` exists at all only if the 1-form

```
ω = Σ_i F(n_i, g_i) dn_i ,        F ≡ ln[a_{g_i}(n_i)/n_i]
```

is **exact**. Measured:

| `g` structure | `max_ij \|curl_ij\|` | closed loop inside the N,E-conserving manifold |
|---|---|---|
| `g_i = g(n_i)` — diagonal | `0.000e+00` | `+2.8e-16` — path-independent |
| `g_i = g(Σ_j w_ij n_j)` — coupled | **`1.46e-01`** | **`−2.9e-04` — PATH DEPENDENT** |

The loop lies inside the N- and E-conserving manifold, the only directions the collision
operator can move along, so this is not an artifact of leaving the physical shell.

**A nonzero closed-loop integral does not mean the entropy is the wrong one. It means
there is no entropy** — no function whose gradient is the collision invariant, hence no
Lyapunov function of this form and no H-theorem to repair.

**The exact condition.** For `g_i = g(y_i)`, `y_i = Σ_j w_ij n_j`, `w` symmetric:

```
curl_ij = Φ(n_i,g_i) g'(y_i) w_ij − Φ(n_j,g_j) g'(y_j) w_ji ,
Φ(n,g) ≡ ∂_g ln a_g(n) = ln[(1−gn)/(1+(1−g)n)] − gn/(1−gn) − (1−g)n/(1+(1−g)n)
```

so exactness `⟺ Φ(n_i,g_i)·g'(y_i)` is the **same constant for every coupled pair**.
Confirmed against the measured curl to `1.11e-16`. `Φ` depends on `n_i`, so this is
fine-tuning, not a generic property — the measured spread on a random state was `0.33`.

**Three ways out, and the third is probably IHD's.**

| | condition | consequence |
|---|---|---|
| (a) | `g' = 0` — `g` external and constant | ordinary Wu entropy, `S = k_B ln Ω_J` |
| (b) | `w_ij = δ_ij` — `g_i` depends only on its own occupation | §5e.5's `s̃` is correct and sufficient |
| (c) | `g = g(ε)` — `D_I` an **external field**, set by geometry rather than by the gas | `g` is external, `S = k_B ln Ω_J` is correct, and the anomaly never arises |

**This is the question 4B must put to IHD before any second-law claim: is `D_I` a
functional of the occupations, or a field the spectrum supplies?** If the former, IHD does
not have an entropy in this sector — not a wrong one, none — unless the fine-tuning
condition above happens to hold and is demonstrated. If the latter, everything reduces to
the fixed-`g` case and §5e is unconditional.

---

## 5h · G10 answered: `D_I` is a field the geometry supplies

**Decision recorded 6 Sep 2026.** `D_I` is external — set by the geometry, not a functional
of the gas occupations. This selects route **(c)** of §5g.3, and it is the best of the
three outcomes. What it settles, immediately:

| | status under `D_I` external |
|---|---|
| H-theorem | **Unconditional.** `g = g(ε)` was already verified at 0 of 600 negative directions. |
| Integrability of `ω` | **Not a question.** `∂g_i/∂n_j = 0`, so `curl ≡ 0` identically. |
| `S_acc = k_B ln Ω_J` | **Correct as originally written.** §5g.2 shows it equals `k_B Σ_i s_g(n_i)` in the Stirling limit. |
| The integral repair `s̃` of §5e.5 | **Not needed.** It reduces to `s_g(n)` when `g` does not depend on `n`. |
| Falsifier **G10** | **Does not fire.** |
| Anghel–Wu exposure | **Still nil.** A diagonal `g` varying across the spectrum is uncontested by both parties (register §8). |

### 5h.1 · Implementation: the DP now takes a per-bin `g`

`_choose_n_spectrum` accepted only a scalar `g`, which could not express `g_I(ε)`. It now
accepts a scalar **or** a per-bin array `g_j = g(ε_j)`, with a `[0,1]` range guard that
raises rather than running silently. A constant array reproduces the scalar path bit for
bit (`max diff 0.0`), so nothing frozen moves.

### 5h.2 · An external `g(ε)` does not move the saddle bound — verified

§5b predicts this: `g` enters the per-bin weight `W_g(N_j,m)`, while the bound is set by
the admissibility factor and the DOS growth rate, and `g(ε)` is neither. Tested on the real
spectrum, three temperatures × six profiles spanning the full `[0,1]` range including sharp
variation (`1−e^{−5x}`, `½[1+tanh(x−3)]`), `n ∈ {2,4}`:

```
saddles found                                          0 of 36
max over ALL g(eps) profiles of max_u dlnOmega/du     0.5044     (needs 1.0)
```

Still pinned at 1/2. **No choice of `g(ε)` produces a saddle**, and the count stays
bracketed between the `g=1` and `g=0` endpoints — pinned by a test.

### 5h.3 · The caveat that must be written into the definition

The corpus defines `D = −ln Tr(ρ E_acc)`. **That is manifestly a functional of `ρ`.**
Declaring `D_I` geometric therefore requires naming *which* `ρ` — a fixed reference state
(vacuum, or the equilibrium state at the calibration point), not the evolving one. If `ρ`
in that trace is the state the kinetics is evolving, then `g_i = g({n_j})` regardless of
intent, §5g.3's coupled case applies, the closed-loop integral is nonzero, and there is no
entropy. **The declaration and the definition must be made consistent in the corpus, not
only here.** This is a documentation obligation, and until it is discharged G10 is answered
by intent rather than by construction.

### 5h.4 · A mismatch this opens with Gate 4 — flagged, not resolved

`GATE4_PREREGISTRATION` rev 4 §3 registers **one** free parameter per temperature:
*"One per temperature, `α_T ∈ [0,1]`, by root-find … No global fit, no strength shared
between temperatures."* That fits a single `α` **constant across the spectrum**.

If `g_I = 1 − e^{−D_I(ε)}` varies with energy, then what Gate 4 extracts is not `g` but a
spectrum average

```
α_T  ≈  ∫ g(ε) w_T(ε) dε
```

whose temperature dependence has two sources: any `T`-dependence of `g` itself, **and** the
thermal weight `w_T` sliding across a fixed `g(ε)`. The second exists even for a completely
`T`-independent `g(ε)`.

This bears directly on decision rules **R2** and **R3**, which read the sign and magnitude
of `s = d log α / d log T` as evidence for or against `g_I = 1 − e^{−D_I}`. Under an
energy-dependent `g` those rules are testing a convolution, and a nonzero `s` is **not**
by itself evidence of state-dependent statistics.

**This is not a correction to the Gate 4 pre-registration**, which is hashed and frozen and
must not be edited. It is a declared interpretive limit on what R2/R3 can conclude, to be
carried wherever their result is stated. If 4B wants to test `g(ε)` directly it needs an
energy-resolved observable, not `α_T`.

---

## 5i · `ρ = ρ_eq`, and `α_T` as a transform

**Decision recorded 6 Sep 2026, discharging S16:** the `ρ` in `D = −ln Tr(ρE_acc)` is the
**equilibrium state**.

### 5i.1 · Why that closes route (c) — and the one condition it rests on

`ρ_eq` is fixed by `N` and `E`, and the collision operator conserves both, so `ρ_eq` — and
therefore `g` — is **constant along any trajectory**. `∂g_i/∂n_j = 0`, the curl vanishes,
and §5h's route (c) holds by construction rather than by intent. S16 is discharged.

**The scope this fixes, and it must be stated:** `g` is external *because* `N` and `E` are
conserved. Any process in IHD that exchanges particles or injects energy moves `ρ_eq`,
hence `g`, and for that process §5g.3's coupled case applies again. Route (c) is a
statement about the closed collisional sector, not a global property.

### 5i.2 · `g` becomes a fixed point, not a free parameter

With `ρ = ρ_eq` and `e^{−D} = Tr(ρE_acc)`, the accessibility law closes on itself:

```
g = 1 − Tr[ ρ_eq(g) · E_acc ]
```

`g` appears on both sides, because `ρ_eq` is the Wu equilibrium *at parameter* `g`. Two
consequences worth stating plainly:

1. **The range constraint is automatic.** If `E_acc` has spectrum in `[0,1]`, then
   `Tr(ρ_eq E_acc) ∈ [0,1]` and `g ∈ [0,1]` follows — no clipping, no imposed bound. The
   FES admissibility range comes free from the accessibility operator.
2. **`g` is determined, not fitted.** Given `E_acc`, the fixed point fixes `g`. IHD
   therefore predicts `α_T` with **zero** free parameters, while `GATE4_PREREGISTRATION`
   §3 grants **one per temperature**. The registered procedure is *more permissive than
   IHD's own claim*. That is a strengthening — the sharper test is available — but it means
   a successful one-parameter-per-temperature fit is weaker evidence for IHD than a
   zero-parameter prediction would be, and R3 should say so.

### 5i.3 · `α_T` is a transform, and its conditioning is a property of the design

`scripts/jwl04b_alpha_kernel_resolution.py`. Since `g = g(ε)` while Gate 4 fits one `α` per
temperature,

```
α_T = ∫ g(ε) K_T(ε) dε ,        K_T(ε) = [ ∂ slope_T / ∂ g(ε) ] / (s₁ − s₀)
```

a Fredholm problem of the first kind. The kernel is computable from the forward model
alone — **no measured `α`, no sealed figure** — so this is a property of the experiment
*design*, available before Gate 4 runs. Validation: the per-level path reproduces the
frozen scalar `ges_slope` to `0.0` at `g = 0.5` and `2e-11` at `g = 0`.

Singular values of the 8 × 14 kernel over the primary domain:

```
1.97   1.35   0.187   4.8e-03   2.0e-04   2.1e-06   2.5e-08   8.3e-12
ratio  1.00   0.685   0.095     2.5e-03   1.0e-04   1.1e-06   1.3e-08   4.2e-12
```

**The decay is the result.** Modes above `10⁻³` of the leading value: 4. But Gate 4's
Monte Carlo carries percent-level uncertainties, so the operative threshold is nearer
`10⁻²`, leaving **two to three** resolvable features.

**Eight temperatures can determine a level and a trend in `g(ε)`, and possibly a curvature.
They cannot determine a profile.** Any `g(ε)` reported from `α_T` alone must state its
basis and its rank, and must not be plotted as a continuous curve.

*Caveat, declared:* the level cap was truncated to 2500 for runtime, against a default of
`40·t_reduced ≈ 5500` at the hottest temperatures. The truncation shows as row sums
drifting from `1.005` at 260 nK to `0.909` at 3911 nK, where a uniform `δg` should shift
`α` by exactly `δg`. The singular-value decay is generic for smooth kernels and robust to
this; the exact mode count is not. **Re-run at full cap before quoting a number.**

---

## 6 · What 4B may assume

| # | Item | Status for 4B |
|---|---|---|
| B1 | `Ω_n(u)` from the corrected DP, any `g` | **Usable.** Sum rule exact, endpoints exact, staircase removed. |
| B2 | `A_g`, `D_J`, `S_J`, `Z_J_state`, `Z_0`, `f_acc` | **Usable** — none depends on the saddle. |
| B3 | Saddle `u_*`, `Φ_J(u_*)`, `Φ''` at the saddle, Hessians built on them | **NOT AVAILABLE.** No sector has one. 4B must not import `u_*` from the frozen bundle. |
| B4 | `D_eff > 2` as a **saddle** criterion | **Retired.** At the saddle it reduces to `u_* > 0`; evaluated anywhere else it is an envelope. This does **not** say `D_eff > 2` is false — §5b records that it is achievable for `n ≥ 2` (envelope 2.15–3.18). It says `D_eff > 2` and "a saddle exists" are different claims, and only the first holds here. |
| B5 | The 840 nK marker as a transition | **Unsupported by 4A.** 4B's own gate already forbids shaping `\|M_hp\|²` to it; that prohibition now has no counterweight. |

**4B's gate 1 is not satisfied.** The frozen 4A bundle contains saddle-derived quantities
that the corrections remove. 4B may proceed on B1/B2 only, and must raise rather than
silently substitute if `load_4a_bundle()` returns saddle fields.

---

## 7 · Free parameters

Two, and only two: `ḡ_h`, `ḡ_p`, per §4. Both in `[0, 1]` unless a value outside is
argued for explicitly. No off-diagonal parameters. No parameter shared across
temperatures without a stated reason. `g_I = 1 − e^{−D_I}` supplies the IHD-side
prediction for these and is **compared against**, never used to initialise them.

---

## 8 · Decision rules

| # | Test | Threshold |
|---|---|---|
| **S1** | Saddle existence, per sector | `max_u dlnΩ/du ≥ 1` on the supported window, edges trimmed. Report `max_u dlnΩ/du` whether or not it passes. An envelope `D_eff` may not stand in for it. |
| **S2** | If a saddle exists | Report `u_*`, `α(u_*)`, `D_eff(u_*)`, **and** `\|D_eff(u_*) − 2(1+u_*)\|` as a numerical self-check. An error above `1e-3` means the grid is under-resolved. |
| **S3** | Sum rule | `\|Σ_E A_1(E)/Σ_j occ_j − 1\| < 1e-12` on every run, printed. |
| **S4** | Endpoints | `g=1` against `C(N,m)` and `g=0` against `C(N+m−1,m)`, rel. error `< 1e-12`. |
| **S5** | Thin support | Any sector with fewer than 20 positive `Ω` points is reported as thin, never as NaN. |
| **S6** | `g`-sensitivity | Report every observable at `g ∈ {0, 0.5, 0.75, 1}`. If an observable moves by less than its own uncertainty across that range, it does not constrain `g` and may not be quoted as evidence for a `g` value. |
| **S8** | DOS growth rate | Report `c = d ln g/d(ε/k_B T)` on whatever spectrum is in use, alongside `max_u dlnΩ/du`. §5b makes `c` the quantity that decides saddle existence; it must be measured, not assumed. |
| **S9** | Detailed balance | `\|Ω_J(−u)/Ω_J(u) − e^{−u}\|` reported at every sector. §5c makes this exact; a residual above grid error is a construction bug, not physics. Equivalently, check `Ω̂ = e^{−u/2}Ω_J` is even. |
| **S10** | Mellin domain | If `ζ_J(s)` is used, print the measured `α₀` and `α_∞` and state whether the strip `α_∞+1 < Re s < α₀+1` is non-empty. On the current spectrum it is empty (§5d.4); any continuation or regulator must be named. |
| **S11** | Generating functions | Any per-orbital `𝒢_g(x)` must have its degree set to the Haldane domain `m < 1 + 1/g` and its coefficients asserted non-negative. Negative coefficients mean the cutoff was omitted (§5d.5). |
| **S12** | Availability factor | Any kinetic or response calculation must use `a_g(n) = (1−gn)^g(1+(1−g)n)^{1−g}` and assert `1 − g n > 0` at every evaluation point. Substituting `1−n` or `1+n` for `0 < g < 1` breaks `C_J[f_eq] = 0`. |
| **S13** | H-theorem | If `g` is a functional of the occupations, `S_acc` must be the integral form `s̃(n) = ∫₀ⁿ ln[a_{g(m)}(m)/m] dm`, not `s_g(n)` with `g(n)` substituted. Print `Ṡ` for N- and E-conserving perturbations of the stationary state in both signs; a first-order (linear) dependence on the perturbation is the §5e.4 anomaly and is a fail. |
| **S16** | `ρ` in `D_I` | State which `ρ` enters `D = −ln Tr(ρE_acc)`. It must be a fixed reference state for §5h's route (c) to hold. If it is the evolving state, §5g.3's coupled case applies and no `Ṡ` may be quoted. |
| **S18** | Kernel rank | Any `g(ε)` inferred from `α_T` must state the basis it was expanded in and the rank retained, justified against the kernel's singular spectrum (§5i.3). A `g(ε)` plotted as a continuous curve from eight `α_T` values is over-claimed. |
| **S19** | Fixed point | If `g` is obtained from `g = 1 − Tr[ρ_eq(g)E_acc]`, report the solved value and the residual. A `g` fitted freely instead must say so, and R3 must then note that IHD's own claim is the tighter, zero-parameter one (§5i.2). |
| **S17** | `g(ε)` vs `α_T` | Wherever a fitted `α_T` is compared against `g_I = 1 − e^{−D_I}`, state that `α_T` is a spectrum average `∫g(ε)w_T(ε)dε` and that its `T`-dependence has a contribution from `w_T` sliding across a fixed `g(ε)` (§5h.4). A nonzero `s = d log α/d log T` is not by itself evidence of state-dependent statistics. |
| **S15** | Entropy existence | Before any `Ṡ_acc` is reported, state whether `g` is external (`g(ε)`), diagonal (`g(n_i)`), or coupled (`g({n_j})`). For the coupled case, compute `max_ij \|curl_ij\|` and a closed-loop integral of `ω` inside the N,E-conserving manifold. A nonzero loop means no entropy functional exists and no `Ṡ` may be quoted (§5g.3). |
| **S14** | Matrix-element growth rate | Report `c′ = d ln\|M\|²/d[(ε_h+ε_p)/2k_BT]` alongside the DOS rate `c` of S8. §5e.1 makes `c′` — not `\|M\|²` symmetry, which is automatic — the quantity that decides whether the probe can move the saddle. Threshold `c′ ≥ 2`. Assert the coupling is Hermitian; do not "test" the symmetry, it follows. |
| **S7** | Diagonality (extends J0) | Raise if any code path couples the `A` and `B` recursions. |

## 9 · Falsifiers

0. **G0, from §5b.** A saddle reappearing anywhere in 4B without the single-particle DOS
   satisfying `c ≥ 1` contradicts a closed-form bound and is an implementation error. Any
   claimed saddle must be accompanied by the measured DOS growth rate `c` on its own
   spectrum. A saddle whose `u_*` is linear in the pair number is the convolution artifact
   of §5b step 5.
1. **G1.** A saddle reappearing under a change that also breaks the S3 sum rule is an
   artifact, not a discovery. C1 is the precedent.
2. **G2.** `D_eff` computed anywhere from `nanmax(α)`. Automatic fail; C2.
3. **G3.** If `Z_J_state` closes thermodynamically only when a saddle is assumed, then the
   partition object is not defined on this spectrum and 4B reports that, not a promotion.
4. **G4, quantified in rev 5.** A dynamic weight *can* restore the saddle, but only by
   growing at `c′ ≥ 2` — a factor `e² = 7.39` per `k_B T` of mean pair energy (§5e.1).
   Below that threshold `sup_u dlnΩ̃/du` stays pinned near 1/2 and no `\|M_hp\|²` helps.
   So this is a measurable number, not a warning: report `c′`. If the saddle appears with
   `c′ ≥ 2`, it is a property of the probe, per the original wording —
   If `\|M_hp\|²` or any dynamic weight is what restores the saddle, the saddle is a
   property of the probe, not of the state count — a response object, not a thermodynamic
   one. This is 4B's §3 concern, now the primary risk.
5. **G5.** If no observable in 4B separates `g = 0` from `g = 1` beyond uncertainty, 4B
   reports that Dataset 001 does not constrain the exclusion parameter through this
   channel. Registered here as acceptable and publishable.
6. **G6.** Any claim that a `ζ`-function property (its pole, its functional equation, its
   zeros) explains a Jewel result must first show that the property is not a restatement
   of `Ω ~ E⁰` or of Mellin convergence. §5d.3 is the precedent: three different-looking
   statements of one marginal logarithmic integral. A correspondence that would hold for
   *any* state count is not evidence about *this* one.
7. **G7.** A functional equation for `ζ_J(s)` may not be assumed from the `u → −u` symmetry
   of §5c. That symmetry is `Ω̂` even, which is a KMS condition, not modular structure. The
   test is whether the accessible heat-kernel trace `K_J(t) = Tr[P_acc e^{−tH}]` satisfies
   something like `K_J(t) = t^{−p} K_J(c/t)`; absent that, there is no functional equation
   and the Mellin transform remains a transform.
8. **G8.** If `Ṡ_acc < 0` is found for any N- and E-conserving perturbation under the
   integral entropy `s̃` of §5e.5, the failure is in the collision operator or in `a_g`,
   not in the entropy — `s̃` is constructed to make the classical argument go through.
   Under the substituted entropy `s_{g(n)}(n)` the same finding is *expected* (223 of 600
   directions) and is **not** a discovery about IHD; it is §5e.4.
9. **G9.** Any second-law claim for IHD that does not state which entropy functional it
   uses — `s̃`, or `s_g` with `g(n)` substituted — is unfalsifiable, because the two differ
   by exactly the term that decides monotonicity.
10. **G10, rev 6.** If `D_I` is a functional of the occupations, then unless
    `Φ(n_i,g_i)·g'(y_i)` is demonstrated uniform across coupled states (§5g.3), IHD has
    **no accessibility entropy in this sector** — not a wrong one, none — and every
    downstream claim about `S_acc`, `Ṡ_acc`, or a Jewel second law is void. Writing down
    `s̃` anyway does not rescue it: `s̃` presumes exactness, and the closed-loop integral
    is the test. This falsifier fires on the *structure* of `D_I`, before any number is
    computed.

## 10 · Integrity

Pre-correction sources retained unmodified in
`review/pre_correction_backup_20260906/`: `multipair_counting.py`,
`spectral_saddle.py`, `jwl04a_exclusion_n2.py`, `jwl04a_deff_and_factorials.py`.

Corrections pinned by `tests/test_exclusion_and_saddle.py` — 60 passed, 3 skipped
(saturated bins). The legacy cap and the boundary artifact each have a test that fails if
they return.

Neither revision is yet hashed into the sequence lock. To freeze:

```bash
shasum -a 256 JWL_04B_SPECIFICATION_rev1.md > JWL_04B_SPECIFICATION_rev1.sha256
shasum -a 256 JWL_04B_SPECIFICATION_rev2.md > JWL_04B_SPECIFICATION_rev2.sha256
```

Rev 1 is retained unmodified. Superseded revisions are retained, never edited.

**Corrections to my own working, recorded because they were made in this pass.** Two
intermediate claims failed their checks and are not in the result above: a first cap fix
that admitted `m = ceil(N)` and shifted the frozen 4A sums by 0.8% (replaced); and a
`u_* ~ 2n−1` scaling for the convolution artifact, which the data gives as
`0.8653 n − 0.9865` (slope 0.865, not 2). A `u → 0` limit printed as 828.4 from a float
probe was catastrophic cancellation, not a limit; §5b step 2 is the 40-digit version.

## 11 · Cost ledger

| Object | Wall clock | Note |
|---|---|---|
| Corrected exclusion sectors, 3 T × 5 variants × 3 n | 26.5 s | `momentum_points=8001`, 1040 bins, `Δu = 0.0125` |
| Saddle `n`-sweep, 3 T × 4 g × 7 n = 84 sectors | 27.0 s | dominated by `build_yang_yang_state`, not the DP |
| Total DOS `Σ_n Ω_n`, n ≤ 18 | 9.2 s | the sum is dominated by `n = n_max` at every `u`; no envelope effect |
| Fine-grid probe, `de/T = 0.0025` (10× 4A) | 12 s | 10400 bins; moved `max dlnΩ/du` from 0.4919 to 0.4976, converging on 1/2 |
| Structural bound, §5b | 8 s | closed form plus quadrature; independent of any dataset |
| Test suite | 0.17 s | 60 tests |

Accuracy gained per unit compute: the C1 fix costs nothing measurable — the corrected cap
admits *more* terms per bin but removes the `floor` rejection — and moves `A_1` from 15–38%
of the inventory to 100.0%. The `n`-sweep to 7 costs 27 s and converts "no saddle at n ≤ 3"
into "no saddle at any `n`, saturating at 0.477", which is the difference between an
incomplete check and a closed one.
