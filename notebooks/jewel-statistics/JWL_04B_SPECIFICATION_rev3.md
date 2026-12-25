# JWL_04B specification — rev 3

**Written 6 Sep 2026, before `JWL_04B` is executed.** Supersedes rev 2 and rev 1, both
retained unmodified. `JWL_04B` is a scaffold: 13 cells, 0 executed,
`EXECUTION_STATUS = "scaffold_only_not_executed"`.

Rev 2 added §5b: the absence of the saddle is a **bound on the state count**, in closed
form. Rev 3 adds §5c (the exact symmetry of `Ω_J`, which is where the bound comes from)
and §5d (the generating-function / Mellin layer, and what it can and cannot deliver).
Everything else is rev 1 unchanged.

This document does two things. §1–§5d record five corrections to the 4A counting layer,
each independently verified, plus the structural results that survive them. §6–§11 are the
frozen specification 4B is built against.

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

## 6 · What 4B may assume

| # | Item | Status for 4B |
|---|---|---|
| B1 | `Ω_n(u)` from the corrected DP, any `g` | **Usable.** Sum rule exact, endpoints exact, staircase removed. |
| B2 | `A_g`, `D_J`, `S_J`, `Z_J_state`, `Z_0`, `f_acc` | **Usable** — none depends on the saddle. |
| B3 | Saddle `u_*`, `Φ_J(u_*)`, `Φ''` at the saddle, Hessians built on them | **NOT AVAILABLE.** No sector has one. 4B must not import `u_*` from the frozen bundle. |
| B4 | `D_eff > 2` as a criterion | **Retired.** At the saddle it is `u_* > 0`; off the saddle it is an envelope. |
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
4. **G4.** If `\|M_hp\|²` or any dynamic weight is what restores the saddle, the saddle is a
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
