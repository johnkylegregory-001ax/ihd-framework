# JWL_04B specification — rev 1

**Written 6 Sep 2026, before `JWL_04B` is executed.** `JWL_04B` is a scaffold: 13 cells,
0 executed, `EXECUTION_STATUS = "scaffold_only_not_executed"`.

This document does two things. §1–§4 record five corrections to the 4A counting layer,
each independently verified, and the result that survives them. §5–§9 are the frozen
specification 4B is built against.

**Headline: the 4A saddle does not survive the corrections.** Across 84 sectors — three
temperatures, four exclusion parameters, seven pair numbers — `d lnΩ/du` never reaches 1.
Its maximum over everything is **0.4919**. 4B's own gate ("4B does not begin until 4A has
frozen its dressed state-accessibility bundle") is therefore not yet satisfied, and §7
registers what 4B may assume in the meantime.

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
| **S7** | Diagonality (extends J0) | Raise if any code path couples the `A` and `B` recursions. |

## 9 · Falsifiers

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

## 10 · Integrity

Pre-correction sources retained unmodified in
`review/pre_correction_backup_20260906/`: `multipair_counting.py`,
`spectral_saddle.py`, `jwl04a_exclusion_n2.py`, `jwl04a_deff_and_factorials.py`.

Corrections pinned by `tests/test_exclusion_and_saddle.py` — 60 passed, 3 skipped
(saturated bins). The legacy cap and the boundary artifact each have a test that fails if
they return.

This document is not yet hashed into the sequence lock. To freeze:

```bash
shasum -a 256 JWL_04B_SPECIFICATION_rev1.md > JWL_04B_SPECIFICATION_rev1.sha256
```

Superseded revisions are retained, never edited.

## 11 · Cost ledger

| Object | Wall clock | Note |
|---|---|---|
| Corrected exclusion sectors, 3 T × 5 variants × 3 n | 26.5 s | `momentum_points=8001`, 1040 bins, `Δu = 0.0125` |
| Saddle `n`-sweep, 3 T × 4 g × 7 n = 84 sectors | 27.0 s | dominated by `build_yang_yang_state`, not the DP |
| Test suite | 0.17 s | 60 tests |

Accuracy gained per unit compute: the C1 fix costs nothing measurable — the corrected cap
admits *more* terms per bin but removes the `floor` rejection — and moves `A_1` from 15–38%
of the inventory to 100.0%. The `n`-sweep to 7 costs 27 s and converts "no saddle at n ≤ 3"
into "no saddle at any `n`, saturating at 0.477", which is the difference between an
incomplete check and a closed one.
