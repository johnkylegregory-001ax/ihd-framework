# JWL_04B — correction: the frozen 4A candidate object restored

**13 Sep 2026, superseding §1/§5/§6 of `jwl-04b-rebuild-report-2026-09-13.md`.**
Notebook 31 cells, 15/15 executed, 0 errors. Test suite 194 passed / 4 skipped.

---

## What was wrong in the previous pass

I built a parallel object instead of consuming the frozen one. My `build_partition`
formed `Z = Σ_n ∫du Ω_n(u) A(u) e^{−u}` over the **multi-pair DP**, which is a
generic accessible state-count partition function of my own construction. The
frozen 4A object is the **single-pair WAPSI over the dressed cloud**:

```
Z_J = ∫dΓ e^{−S_J},  S_J = βH + D_J,  D_J = −ln A_g,  A_g = 1 − e^{−k_BT/ΔE}
Z_0 = ∫dΓ e^{−βH},   f_acc = Z_J/Z_0
```

implemented in `dressed_accessibility.accessibility_summary` and frozen in
`outputs/tables/JWL_04A_accessibility_summary.csv`. The numbers differ by a lot —
my `f_acc` was 0.579 / 0.598 / 0.694 at 260 / 840 / 3911 nK against the frozen
0.733 / 0.754 / 0.787 — so nothing downstream of it was a test of 4A's object.

I also skipped the entire left-hand side of the chain. `S_acc`, `Φ_J`, `E_s` and
`P_J(E)` appear nowhere in the previous notebook; I went straight from a state
count to generic thermodynamic derivatives.

**And one substantive result was wrong because of it.** I reported that the
accessible partition object "does not close thermodynamically — G3 fires", from a
U-gap of ~7.7. That gap was an artifact of (a) my invented object and (b)
differentiating along a path where `N_1D` also varied. On the frozen object with
the accessibility-energy correction computed properly, **the identity closes**.

---

## New module: `src/wapsi.py`

Consumes the frozen object; defines nothing new. `reproduce_frozen_4a()` checks
this module against the frozen CSV rather than against itself:

| T (nK) | f_acc frozen | cloud rebuild | abs err |
|---|---|---|---|
| 260 | 0.732576 | 0.732576 | 1.1e-16 |
| 525 | 0.758076 | 0.758076 | 1.1e-16 |
| 840 | 0.754017 | 0.753852 | 1.6e-04 |
| 1330 | 0.745118 | 0.752978 | 7.9e-03 |
| 1680 | 0.771645 | 0.771645 | 1.6e-09 |
| 2607 | 0.774246 | 0.778645 | 4.4e-03 |
| 3102 | 0.782262 | 0.782262 | 0.0 |
| 3911 | 0.786877 | 0.786781 | 9.6e-05 |

Where it differs, `valid_pairs` differs by one to four. Pairs with `ΔE ≈ 0` sit on
the `dE > 0` test, and my FFT kernel change moved `ε(k)` at the 1e-13 level, which
is enough to flip them. **Those are the most heavily weighted pairs in the sum** —
which is the first finding.

---

## Finding 1 · The frozen phase-space sum is not converged

At 840 nK, as the cloud grid refines:

| points | valid pairs | f_acc | top pair's share of Z_J | pairs carrying 50% | 99% |
|---|---|---|---|---|---|
| 100 | 4931 | 0.6964 | 42.4% | 2 | 13 |
| 150 | 11164 | 0.7312 | 12.1% | 4 | 24 |
| **200 (frozen)** | 19878 | **0.7540** | 7.0% | 9 | 61 |
| 300 | 44790 | 0.7762 | 3.2% | 20 | 141 |
| 400 | 79756 | 0.7849 | 1.7% | 36 | 253 |
| 600 | 179593 | 0.7867 | 0.8% | 80 | 567 |

**Nine pairs out of 19,878 carry half of `Z_J`** at the frozen grid. The reason is
physical, not a coding fault: `P_J(E)` peaks at the `u → 0` boundary, where
`A_g → 1` and `e^{−βH} → 1` while every other pair is suppressed. A uniform-in-`k`
cloud under-resolves exactly that region.

The energy-space form, built on the exact 1-D quadrature `spectral_density`
already provides, gives `f_acc = 0.800939`, stable to 1e-6 under refinement of
`k_points`, `lambda_cut` and `u_max`. The cloud sum is converging toward it. **The
frozen 200-point value is therefore about 6% low.**

---

## Finding 2 · The representations, and the saddle that does not exist

| | 260 nK | 840 nK | 3911 nK |
|---|---|---|---|
| `f_acc` phase space (frozen cloud) | 0.732576 | 0.753852 | 0.786781 |
| `f_acc` energy space (quadrature) | 0.780834 | 0.800939 | 0.809482 |
| `Z_J` spectral vs energy residual | 2.9e-03 | 3.1e-03 | 3.4e-03 |
| `D_eff = −ln f_acc` | 0.24261 | 0.22197 | 0.21136 |
| min `dΦ_J/du` | 1.03736 | 1.03718 | 1.03708 |
| sign changes in `dΦ_J/du` | 0 | 0 | 0 |
| saddle representation available | **no** | **no** | **no** |

Energy and spectral forms agree to ~3e-3 (midpoint-rule error, and it falls with
level count once the binning is mass-conserving — an earlier version of mine lost
mass at fine spacing and the residual grew instead).

`Φ_J` is monotone at every temperature, so `E_s` is the `u → 0` **boundary**
minimum and there is nothing to expand a Gaussian about. This is rev 8 §5b/§5c
arriving in the partition object: `dΦ_J/du = 1 − dlnΩ_J/du ≥ 1/2 > 0`.

---

## Finding 3 · `P_J(E)` — what the crossover is, and is not

| T (nK) | mean u | median | mode | var | interior modes |
|---|---|---|---|---|---|
| 260 | 0.5329 | 0.3353 | boundary | 0.3859 | 0 |
| 840 | 0.4976 | 0.3076 | boundary | 0.3335 | 0 |
| 3911 | 0.4792 | 0.2931 | boundary | 0.3133 | 0 |

Single-peaked at the boundary at every temperature; **no interior mode appears and
none moves**. Against the five candidate readings you listed:

- *motion of a single dominant saddle* — **no**, there is no interior saddle to move;
- *competition between two saddles* — **no**, zero interior modes at every T;
- *phonon/roton redistribution* — **not applicable**, no such sectors in this model;
- *restructuring of the accessible DOS* — **this one**, and it is slow: mean `u`
  falls 0.533 → 0.479 and `f_acc` rises 0.781 → 0.805 across a 15× temperature range;
- *a sharper statistical feature* — **no**, nothing in `P_J` is sharp.

---

## Finding 4 · The accessibility-energy correction closes

With `A_g = 1 − e^{−D}`, `D = 1/(βΔE)`:

```
∂_β D        = −D/β
∂_β ln A_g   = −(D/β) e^{−D}/(1 − e^{−D})
U_derivative = ⟨H⟩_J − ⟨∂_β ln A_g⟩_J,   correction strictly positive
```

Tested with the measure frozen at 840 nK so only `β` moves:

| T (nK) | ⟨H⟩_J | −⟨∂_β ln A_g⟩ | predicted | −∂_β ln Z_J | residual |
|---|---|---|---|---|---|
| 720 | 361.693 | 169.256 | 530.949 | 531.032 | 4.9e-04 |
| 840 | 417.948 | 195.627 | 613.575 | 613.646 | 3.6e-04 |
| 960 | 473.595 | 221.724 | 695.319 | 695.381 | 2.8e-04 |
| 1080 | 528.691 | 247.567 | 776.258 | 776.313 | 2.2e-04 |

and the residual falls as `dT²` — 1.8e-2, 4.0e-3, 9.9e-4, 3.6e-4 at
`dT = 100, 50, 25, 15` nK. **Gate item 2 passes**, and this is the result that
overturns my earlier G3 claim.

The accessibility term is large — 47% of `⟨H⟩_J` — so assuming the standard
canonical identity would have been a 32% error in `U_J`. It had to be tested.

---

## Finding 5 · The free-measure path is not measurable at this precision

With `Ω_0` also moving with `T`, `lnZ_J` shifts only 0.254 over 400→2000 nK while
the build jitters at ~1.2e-2: the **second difference of `lnZ` exceeds its first**
(ratio 3.10). `T² dlnZ/dT` is then a small difference of large numbers, and the
free-measure `U_derivative` comes out non-monotone (97 to 200 nK) while `⟨H⟩_J`
rises smoothly (288 → 896 nK).

So `S_J = −∂F_J/∂T` on the free-measure path is **not measurable here**, and gate
item 1 is PASS where decidable (frozen measure) and UNDECIDED where not. Suspected
source: the LDA chemical-potential interpolation table
(`lieb_liniger.UniformThermodynamics`, `mu_points=110`) is piecewise, so `μ(T)`
carries small steps. **Not confirmed** — the refinement test timed out and is left
as the next upstream check. Note also that absolute `S_J` is negative (≈ −5.4)
because a classical continuous phase space carries the usual additive constant; only
entropy *differences* are meaningful without an `ħ`.

---

## Promotion gate

| # | Item | Verdict |
|---|---|---|
| 1 | thermodynamic identities close | **UNDECIDED** — closes on the frozen-measure path; free-measure path ill-conditioned |
| 2 | explicit `T`-dependence of `A_g` handled | **PASS** — residual → 0 as `dT²` |
| 3 | Bose/Fermi endpoints recovered | **N/A** — `A_g` carries no `g`; it *is* the accessibility field. The endpoints live in the state count, which reproduces `C(N,m)` and `C(N+m−1,m)` to 7.2e-15 / 6.5e-14. Endpoint behaviour of the WAPSI itself is undefined until `g` enters `Ω_J`, which is a 4C coupling |
| 4 | four representations agree | **FAIL** — spectral/energy agree to 3e-3; the frozen phase-space `f_acc` is 5.9% below converged; the saddle representation does not exist |

**`Z_J` is NOT promoted.** It remains the Weighted Accessibility Phase Space
Integral / candidate Jewel partition object — which is what 4A registered it as.

---

## Outputs

`src/wapsi.py`, `scripts/jwl04b_wapsi.py`, and
`outputs/tables/JWL_04B_wapsi_{frozen_check, cloud_convergence, representations,
chain, frozen_measure, thermodynamics}.csv` plus `outputs/logs/JWL_04B_wapsi.json`.
Notebook §§5–8 replaced: the frozen object, its representations and the chain, the
closure tests, the gate. The multi-pair `Z = Σ_n Z_n` work from the previous pass
is still in the tree but is the pair-number **state count**, not `Z_J`, and is no
longer presented as a partition function.

## Still open

- The upstream `μ(T)` jitter — the one thing blocking gate item 1.
- The frozen 4A `accessibility_summary` table should be re-run at 400–600 cloud points, or replaced by the energy-space quadrature, since its `f_acc` is ~6% low.
- `g` does not yet enter `Ω_J`, so gate item 3 cannot be evaluated in 4B at all.
- Mathematica M04B emitter patch from the first review, still outstanding.
