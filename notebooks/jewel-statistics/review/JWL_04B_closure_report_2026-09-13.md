# Notebook 4B Closure Report

**Jewel Statistics · Dataset 001 · 6Li₂ Lieb–Liniger**

> Does the frozen 4A candidate object behave as a legitimate thermodynamic
> partition function? Four gates, one passes.

| | |
|---|---|
| Run | 13 Sep 2026 |
| Specification | `JWL_04B_SPECIFICATION_rev8.md` |
| Notebook | 15/15 cells, 0 errors |
| Test suite | 194 passed, 4 skipped |
| Validation | 26/29, 0 unexpected failures |
| Sealed files read | none |

Figures referenced below live in `../Jewel_Statistics/outputs/figures/`.
Every number is read from `../Jewel_Statistics/outputs/logs/JWL_04B_{wapsi, chain,
dynamics, validation, dp_convergence}.json` and the tables beside them.

---

## Promotion gate

`Z_J` becomes *the Jewel Partition Function* only if all four hold. Otherwise it
stays the Weighted Accessibility Phase Space Integral — the candidate object 4A
registered.

| # | Gate | Verdict |
|---|---|---|
| 1 | Thermodynamic identities close | **UNDECIDED** |
| 2 | Explicit *T*-dependence of `A_g` handled | **PASS** |
| 3 | Bose and Fermi endpoints recovered | **N/A** |
| 4 | Four representations agree | **FAIL** |

1. **Undecided.** Closes on the frozen-measure path. On the free-measure path
   `lnZ_J` moves 0.254 across 400–2000 nK while the build jitters at 1.2e-2, so
   the second difference of `lnZ` exceeds its first and `−∂F_J/∂T` is not
   measurable. A resolution limit upstream, not a property of the object.
2. **Pass.** Measure frozen, only β moves: `−∂_β lnZ_J` equals
   `⟨H⟩_J − ⟨∂_β ln A_g⟩_J` with residual falling as `dT²` — 1.8e-2, 4.0e-3,
   9.9e-4, 3.6e-4 at `dT` = 100, 50, 25, 15 nK.
3. **Not applicable.** `A_g` carries no `g` — it *is* the accessibility field.
   The endpoints live in the state count, which reproduces `C(N,m)` and
   `C(N+m−1,m)` to 7.2e-15 and 6.5e-14. Endpoint behaviour of the WAPSI itself is
   undefined until `g` enters `Ω_J`, which is a 4C coupling.
4. **Fail.** Spectral and energy-space agree to 2.5–3.4e-3. The frozen
   phase-space `f_acc` sits 2.8–6.6 % below the converged value because the
   200-point cloud is not converged. The saddle representation does not exist.

> **`Z_J` is not promoted.** It remains the Weighted Accessibility Phase Space
> Integral / candidate Jewel partition object.

---

## 0 · What 4B is validating

4B does not define a partition function. It consumes the one 4A froze,
implemented in `dressed_accessibility.accessibility_summary` and frozen in
`outputs/tables/JWL_04A_accessibility_summary.csv`.

```
Z_J   = ∫ dΓ e^(−S_J),    S_J = βH(Γ) + D_J(Γ),    D_J = −ln A_g
A_g   = 1 − e^(−k_B T/ΔE) = 1 − e^(−1/u),    u = β ΔE
Z_0   = ∫ dΓ e^(−βH),    f_acc = Z_J / Z_0,    D_eff = −ln f_acc
```

The closure chain runs `Ω_J → S_acc → Φ_J → E_s → P_J(E) → Z_J → U_J → S_J → C_J`,
and the sections below follow it in that order.

**Two distinct actions, because the symbols collide.**
`action_curve(u) = u − ln(1 − e^(−1/u))` is `S_J` for a *single* Γ — the
integrand's exponent. `Φ_J(u) = u − ln Ω_J(u)` in §6 is the exponent of the
*energy*-space integral after the density of states has been folded in. Neither is
a typo for the other.

### Scope boundary, declared

Dataset 001 is a 1D Lieb–Liniger gas of 6Li₂ dimers. It has no phonon–roton
branch — `src/dressed_accessibility.py` states this by contract, and there is no
roton minimum in the model — and no Shear Compression Integral is defined anywhere
in the repository (`SCI` has zero word-boundary occurrences). Neither is
approximated here; both are registered in `jewel_partition.OPEN_GATES` with the
missing dependency named, and both belong to the He-II / JEWEL program.

---

## 1 · Dispersion, filling, state density

Everything downstream is a functional of the three finite-*T* Yang–Yang solutions:
the dressed energy `ε(k)`, the filling `θ(k)`, and the total state density `ρ_t(k)`.

![dispersion](../../../figures/jewel-statistics/notebooks/JWL_04B_dispersion.png)

The TBA kernel `K(k−k′) = 2/(1 + (k−k′)²)` is symmetric Toeplitz on a uniform
grid, so it is now applied by FFT and the state-density equation solved
matrix-free. The dense `np.linalg.solve` it replaced was O(M²) memory and O(M³)
time and was OOM-killed at M = 16001.

| Check | M = 1201 | M = 2001 | M = 4001 | Tolerance |
|---|---|---|---|---|
| matvec vs dense | 2.9e-14 | 1.3e-14 | 9.0e-14 | 1e-11 |
| state density vs dense | 7.9e-14 | 3.4e-14 | 1.5e-13 | 1e-10 |
| wall clock, dense | 0.435 s | — | 13.38 s | — |
| wall clock, FFT | 0.004 s | — | 0.007 s | — |

M = 64001 now runs in 0.135 s with flat memory. Joint refinement of the momentum
and energy grids (§11) was not merely undone before this change — it was
unreachable.

---

## 2 · Generalized exclusion

```
Δd_i = −Σ_j g_ij ΔN_j

W_g(N,m) = Γ[N + (m−1)(1−g) + 1] / ( m! Γ[N − g(m−1)] )

  g = 1 → C(N, m)          Fermi
  g = 0 → C(N+m−1, m)      Bose
```

The domain `N − g(m−1) > 0` is the saturation ceiling `n < 1/g` — the same
constraint that appears as acceptance criterion J3, as the degree of the
per-orbital generating polynomial, and as the domain of the availability factor
`a_g`.

![FES kernels](../../../figures/jewel-statistics/notebooks/JWL_04B_fes_kernels.png)

---

## 3 · Product kernels — the DP against its own definition

```
Z_N = Σ_{α}_N W_N({α}) Π_{j=1..N} K_{α_j}

A_n(E) = Σ over {m_j} with Σ m_j = n, Σ m_j ε_j = E  of  Π_j W_g(N_j, m_j)
```

The dynamic program evaluates this exactly. It is now checked against the explicit
sum over occupation vectors, so it is tied to the statistical mechanics it claims
to implement rather than only to itself.

| Check | Max relative error | Tolerance |
|---|---|---|
| product kernel, g = 0 (Bose) | 1.8e-16 | 1e-12 |
| product kernel, g = 0.5 | 1.7e-16 | 1e-12 |
| product kernel, g = 1 (Fermi) | 1.1e-16 | 1e-12 |
| one-particle sum rule, 840 nK | 0.0 | 1e-12 |
| Fermi endpoint W₁ = C(N,m) | 7.2e-15 | 1e-12 |
| Bose endpoint W₀ = C(N+m−1,m) | 6.5e-14 | 1e-12 |

![product kernel](../../../figures/jewel-statistics/notebooks/JWL_04B_product_kernel.png)

---

## 4 · Weighted accessible phase space

```
Σ_α w_α χ_acc(α)   ↔   ∫ dΓ w(Γ) A(Γ),    A(u) = 1 − e^(−1/u)
```

Accessibility is a weighted measure, not a count of states below a cutoff. The
discrete sum and the continuum integral are computed over the *same* `u` window —
an unrestricted discrete sum is dominated by band-edge pairs the grid never sees,
and the two accessible fractions then disagree by factors of 2.5–8.8, which is a
windowing artefact.

| T (nK) | Discrete | Continuum | Relative difference |
|---|---|---|---|
| 260 | 0.189509 | 0.189677 | 8.8e-04 |
| 840 | 0.222953 | 0.222892 | 2.7e-04 |
| 3911 | 0.243523 | 0.243571 | 2.0e-04 |

The window holds 7.7 / 13.3 / 24.9 % of the total pair measure at 260 / 840 /
3911 nK; the excluded remainder is band-edge pairs at u ~ 10⁴.

![accessible phase space](../../../figures/jewel-statistics/notebooks/JWL_04B_accessible_phase_space.png)

---

## 5 · Finding 1 — the frozen phase-space sum is not converged

The cloud rebuild reproduces the frozen 4A table exactly at four of eight
temperatures and to ~1e-3 at the rest, where the valid-pair count differs by one
to four. Pairs with `ΔE ≈ 0` sit on the `dE > 0` test, and a 1e-13 shift in `ε(k)`
from the kernel change is enough to flip them. Those are the most heavily weighted
pairs in the sum — which is the finding.

| Cloud points | Valid pairs | f_acc | Top pair's share of Z_J | Pairs for 50 % | Pairs for 99 % |
|---|---|---|---|---|---|
| 100 | 4 931 | 0.696417 | 42.4 % | 2 | 13 |
| 150 | 11 163 | 0.704969 | 11.8 % | 5 | 35 |
| **200 (frozen)** | 19 879 | **0.753852** | 7.0 % | **9** | 60 |
| 300 | 44 790 | 0.778208 | 3.2 % | 21 | 139 |
| 400 | 79 759 | 0.781970 | 1.7 % | 38 | 251 |
| 600 | 179 597 | 0.789185 | 0.8 % | 87 | 574 |

![cloud convergence](../../../figures/jewel-statistics/notebooks/JWL_04B_wapsi_cloud_convergence.png)

**Nine pairs out of 19 878 carry half of Z_J** at the frozen grid. The reason is
physical rather than a coding fault: `P_J(E)` peaks at the `u → 0` boundary, where
`A_g → 1` and `e^(−βH) → 1` while every other pair is suppressed, and a
uniform-in-`k` cloud under-resolves exactly that region. The energy-space
quadrature gives `f_acc = 0.800939`, stable to 1e-6 under refinement of
`k_points`, `lambda_cut` and `u_max`. **The frozen 200-point value is about 6 %
low.**

---

## 6 · Finding 2 — three representations, and a saddle that is not there

```
Z_J = ∫ dΓ A_g e^(−βH) = ∫ dE Ω_J(E,g) e^(−βE) = Σ_n a_n(g) e^(−βE_n)
```

These are exact rearrangements: `A_g` depends on Γ only through `ΔE`, so the
accessibility folds into the density of states. Absolute `Z` differs between the
cloud and quadrature measures by a fixed normalisation, so the representations are
compared through `f_acc`.

| T (nK) | f_acc phase space | f_acc energy space | Z_J energy | Z_J spectral | Spectral vs energy | D_eff | min dΦ_J/du | Sign changes | Saddle |
|---|---|---|---|---|---|---|---|---|---|
| 260 | 0.732576 | 0.784575 | 2.168e-03 | 2.173e-03 | 2.5e-03 | 0.242613 | 1.037362 | 0 | no |
| 840 | 0.753852 | 0.800939 | 3.854e-03 | 3.866e-03 | 3.1e-03 | 0.221970 | 1.037182 | 0 | no |
| 3911 | 0.786781 | 0.809482 | 6.734e-03 | 6.757e-03 | 3.4e-03 | 0.211361 | 1.037081 | 0 | no |

`Φ_J` is monotone at every temperature, so `E_s` is the `u → 0` boundary minimum
and there is nothing to expand a Gaussian about.

![closure chain](../../../figures/jewel-statistics/notebooks/JWL_04B_wapsi_chain.png)

### Finding 3 — what the crossover is, and is not

`P_J(E)` is single-peaked at the boundary at every temperature, with zero interior
modes. Against the five candidate readings:

- motion of a single dominant saddle — **no**, there is no interior saddle to move;
- competition between two saddles — **no**, zero interior modes at every *T*;
- phonon/roton redistribution — **not applicable**, no such sectors in this model;
- restructuring of the accessible DOS — **this one**;
- a sharper statistical feature — **no**, nothing in `P_J` is sharp.

It is slow: mean `u` falls 0.533 → 0.498 → 0.479 and `f_acc` rises
0.785 → 0.801 → 0.809 across a 15× temperature range.

---

## 7 · Finding 4 — thermodynamic closure and the accessibility-energy correction

```
F_J = −k_B T ln Z_J,   ΔF_J = F_J − F_0 = −k_B T ln f_acc = k_B T D_eff

∂_β D       = −D/β
∂_β ln A_g  = −(D/β) e^(−D) / (1 − e^(−D))

U_derivative = −∂_β ln Z_J = ⟨H⟩_J − ⟨∂_β ln A_g⟩_J      (correction strictly positive)
```

The canonical identity is tested, not assumed. Testing it needs the measure held
fixed so only β moves — otherwise `Ω_0`'s own *T*-dependence enters as a third
term.

| T (nK) | ⟨H⟩_J | −⟨∂_β ln A_g⟩ | Predicted | −∂_β lnZ_J | Residual |
|---|---|---|---|---|---|
| 720 | 361.693 | 169.256 | 530.949 | 531.032 | 4.9e-04 |
| 840 | 417.948 | 195.627 | 613.575 | 613.646 | 3.6e-04 |
| 960 | 473.595 | 221.724 | 695.319 | 695.381 | 2.8e-04 |
| 1080 | 528.691 | 247.567 | 776.258 | 776.313 | 2.2e-04 |

Measure frozen at 840 nK, `dT` = 15 nK. The residual falls as `dT²`: 1.8e-2,
4.0e-3, 9.9e-4, 3.6e-4 at `dT` = 100, 50, 25, 15 nK.

![closure](../../../figures/jewel-statistics/notebooks/JWL_04B_wapsi_closure.png)

**Gate item 2 passes.** The accessibility term is 47 % of `⟨H⟩_J`, so assuming the
standard canonical identity would have been a 32 % error in `U_J`. It had to be
tested, and it closes.

### Finding 5 — the free-measure path is not measurable here

With `Ω_0` also moving with *T*, `lnZ_J` shifts only 0.254 over 400–2000 nK while
the build jitters at ~1.2e-2: the second difference of `lnZ` exceeds its first
(ratio 3.10). `T² dlnZ/dT` is then a small difference of large numbers, and the
free-measure `U_derivative` comes out non-monotone (97 to 200 nK) while `⟨H⟩_J`
rises smoothly (288 → 896 nK). Suspected source: the LDA chemical-potential
interpolation table (`lieb_liniger.UniformThermodynamics`, `mu_points = 110`) is
piecewise, so `μ(T)` carries small steps. **Not confirmed** — the refinement test
timed out and is left as the next upstream check.

Note also that absolute `S_J` is negative (≈ −5.4) because a classical continuous
phase space carries the usual additive constant; only entropy differences are
meaningful without an ℏ.

---

## 8 · Finding 6 — the `E_acc` fixed point, and two depths under one symbol

```
E_acc → f = Tr(ρ E_acc) → D_I = −ln f → g_I = 1 − e^(−D_I),    0 ⪯ E_acc ⪯ 1

E_acc(u) = e^(−1/u) ∈ (0,1)  by construction — no clipping
g = 1 − Tr[ρ_eq(g) E_acc],    ρ_eq(u) ∝ Ω_J(u;g) e^(−u)
```

Zero free parameters: `E_acc` is fixed by the corpus definition and the 4A
accessibility field, nothing is fitted, and the `[0,1]` range comes free rather
than by clipping — consequence 1 of rev 8 §5i.2.

| T (nK) | g* (fixed point) | Residual | D_I | Gate-4 g_⊥ | Δ |
|---|---|---|---|---|---|
| 260 | 0.578975 | −3.4e-07 | 0.86506 | 0.54136 | +0.0376 |
| 525 | 0.586043 | +3.6e-07 | 0.88199 | 0.79278 | −0.2067 |
| 840 | 0.591061 | −4.9e-07 | 0.89419 | 0.91941 | −0.3283 |
| 1330 | 0.603061 | −3.6e-07 | 0.92397 | 0.98145 | −0.3784 |
| 1680 | 0.636161 | +1.3e-07 | 1.01105 | 0.99351 | −0.3573 |
| 2607 | 0.649109 | +5.4e-07 | 1.04728 | 0.99960 | −0.3505 |
| 3102 | 0.626212 | +7.9e-09 | 0.98407 | 0.99991 | −0.3737 |
| 3911 | 0.663260 | −8.6e-08 | 1.08844 | 0.99999 | −0.3367 |

Every root bracketed, residuals ≤ 5.4e-7 — this is not a solver artefact.

![fixed point](../../../figures/jewel-statistics/notebooks/JWL_04B_fixed_point.png)

**A definitional question for the framework.** All eight Gate-4 rows satisfy
`g_⊥ = 1 − e^(−D_⊥)` to ≤ 5.4e-6, so that table is the accessibility law restated
rather than an independent measurement. And the two use different `ΔE`:
`D_⊥ = k_BT/ℏω_⊥` is trap geometry, while `D_I = k_BT/ΔE` here is built from the
particle–hole excitation energy of the gas. **The corpus carries two inequivalent
depths under one symbol**, and `g` depends on which is meant. That wants settling
before either number is quoted as an IHD prediction.

---

## 9 · Finding 7 — transition dynamics and the `c′` threshold

For any Hermitian coupling, `|M_ph|² = |M_hp|²` identically — microreversibility
is a theorem, so it is asserted, not tested (rule S14). What is measured is the
growth rate `c′ = dln|M|²/d[(ε_h+ε_p)/2k_BT]`.

The KMS check is no longer circular: `Ω_fwd` carries `θ_h(1−θ_p)` and `Ω_rev`
carries `θ_p(1−θ_h)`, integrated independently over the same pair set, so
`Ω_rev/Ω_fwd = e^(−u)` is a test the code can fail. It holds to **1.7e-4** at
840 nK.

![c prime threshold](../../../figures/jewel-statistics/notebooks/JWL_04B_c_prime_threshold.png)

**Rev 8 §5e.1 confirmed on the real spectrum.** The flat-DOS derivation puts the
threshold at `c′ = 2`. Measured on the real Lieb–Liniger spectrum it is
**2.0176 / 2.0180 / 2.0186** at 260 / 840 / 3911 nK — just above 2 at all three,
which is the right direction, since the 1D DOS falls as `E^(−1/2)` and works
against the coupling.

### Kinematics against dynamics — two numbers, never one

| T (nK) | Kinematic margin (sup dlnΩ/du − 1) | Dynamic margin (c′ − 2) | ⟨ΔE⟩ (nK) | rms ΔE (nK) |
|---|---|---|---|---|
| 260 | −1.0313 | −2.00 | 200.6 | 298.5 |
| 840 | −1.0310 | −2.00 | 602.9 | 912.5 |
| 3911 | −1.0306 | −2.00 | 2 699.3 | 4 125.6 |

The dynamic margin shown is for the null (flat) probe `c′ = 0`; a real probe needs
its own `c′` measured against the threshold above. The kinematic margin is
negative at every temperature and is a property of the state count, not the probe:
no coupling strength changes it, because `|M|²` multiplies the count rather than
steepening the admissibility factor. If a saddle appears only once `c′ ≥ 2.02`, it
belongs to the probe — falsifier G4 — and is a response object, not a
thermodynamic one.

---

## 10 · Pair-number decomposition — the state count, which is not `Z_J`

Kept separate from the candidate object and labelled as such.
`Z = Z_0 + Σ_n Z_n` over the pair-number sectors terminates *by exhaustion, not
decay*: the last admissible sector `n = N_1D` still carries most of the total,
because near the Fermi edge a pair costs almost nothing and the count is limited
by particle number rather than energetics.

| T (nK) | Hard cap n ≤ N_1D | Z_0 | f_acc | Top sector's share | max dlnΩ/du | Any saddle |
|---|---|---|---|---|---|---|
| 260 | 13 | 2.500e+15 | 0.57880 | 66.2 % | 0.4911 | no |
| 840 | 18 | 3.607e+28 | 0.59816 | 83.5 % | 0.4769 | no |
| 3911 | 30 | 3.364e+60 | 0.69403 | 89.3 % | 0.4753 | no |

![sectors](../../../figures/jewel-statistics/notebooks/JWL_04B_sectors.png)

---

## 11 · Finding 8 — convergence, where every single axis lies

`ε_D = |max_u dlnΩ/du(L) − (L−1)|` is derivative-sensitive, so a discretisation
that has stalled can look *more* converged the harder it is differentiated. Four
ladders at 840 nK, n = 4 pairs.

| Ladder | Final value | Final ε_D | Richardson limit | Gap to ½ |
|---|---|---|---|---|
| Momentum only, 2001 → 16001 | 0.473491 | 1.6e-05 | 0.473507 | 0.0265 |
| Bins only, 520 → 4160 | 0.484320 | 4.7e-03 | 0.489047 | 0.0110 |
| `du` only, 0.025 → 0.0031 | 0.479815 | 1.8e-03 | 0.481596 | 0.0184 |
| **Joint, all three together** | **0.492224** | 7.3e-03 | **0.499554** | **0.0004** |

The sum rule holds to ≤ 2.2e-16 at every level of every ladder, so no level is
contaminated.

![convergence](../../../figures/jewel-statistics/notebooks/JWL_04B_convergence.png)

**The momentum axis is the worst offender because it looks best.** It reaches
`ε_D` = 1.6e-5, two orders below the others, and thereby certifies a value 0.027
away from the analytic bound. Only refining momentum, bins and `du` together
extrapolates to 0.4996 — within 0.0004 of the exactly-derived `1/2` of rev 8
§5b/§5c. This supports refining jointly, but corrects the stated reason: the TBA
momentum grid was never the binding axis. It is already converged at 2001 points,
and refining it to 16001 moves the answer by 3.6e-4.

---

## 12 · Validation — 29 checks, three expected failures

Explicit checks that report their measured value, threshold and units — not bare
asserts, which state a boolean and destroy the number that decided it. Three
failures are *the findings*, and are registered as expected so a genuine
regression would still stand out.

| Check | Value | | Threshold | Status |
|---|---|---|---|---|
| kernel.matvec_vs_dense | 1.26e-14 | ≤ | 1e-11 | PASS |
| kernel.state_density_vs_dense | 3.43e-14 | ≤ | 1e-10 | PASS |
| counting.one_particle_sum_rule | 0.0 | ≤ | 1e-12 | PASS |
| counting.product_kernel_g0 / g0.5 / g1 | ≤1.8e-16 | ≤ | 1e-12 | PASS |
| counting.fermi_endpoint | 7.20e-15 | ≤ | 1e-12 | PASS |
| counting.bose_endpoint | 6.52e-14 | ≤ | 1e-12 | PASS |
| counting.nonnegative_weights | 0.0 | ≤ | 0 | PASS |
| occupation.domain_g0.25 … g1 | 1.0e-03 | ≥ | 0 | PASS |
| occupation.a_g_real | 0.0 | ≤ | 0 | PASS |
| partition.sector_reconstruction | 0.0 | ≤ | 1e-12 | PASS |
| partition.jewel_closure | 1.22e-16 | ≤ | 1e-12 | PASS |
| partition.f_in_unit_interval | 0.401838 | ≤ | 1 | PASS |
| partition.finite_Z | 0.0 | ≤ | 0 | PASS |
| partition.nonnegative_omega | 0.0 | ≤ | 0 | PASS |
| partition.top_sector_share | 0.834554 | ≤ | 1 | PASS |
| thermo.all_finite | 0.0 | ≤ | 0 | PASS |
| thermo.U_identity_gap | 7.6938 | ≤ | 0.5 | **EXPECTED FAIL** |
| thermo.entropy_nonnegative | 34.5118 | ≥ | 0 | PASS |
| transition.kms_detailed_balance | 1.68e-04 | ≤ | 5e-2 | PASS |
| transition.delta_E2_finite | 0.0 | ≤ | 0 | PASS |
| diagnostic.kinematic_margin | −1.0310 | ≥ | 0 | **EXPECTED FAIL** |
| diagnostic.dynamic_margin | −2.0000 | ≥ | 0 | **EXPECTED FAIL** |
| grid.refinement_stability | 1.49e-02 | ≤ | 2e-2 | PASS |
| grid.momentum_stability | 3.36e-05 | ≤ | 1e-3 | PASS |

`thermo.U_identity_gap` is measured on the free-measure path of the pair-number
object and is superseded by §7: on the frozen 4A object with the
accessibility-energy correction, the identity closes. It is retained as a standing
regression marker for that path.

---

## 13 · Still unresolved

| Tag | Item |
|---|---|
| **Blocks gate 1** | **Upstream μ(T) jitter.** Suspected in `lieb_liniger.UniformThermodynamics` (`mu_points = 110`, piecewise). Confirm by refining the table and re-measuring the second difference of `lnZ_J`. The one thing standing between gate item 1 and a verdict. |
| **Affects 4A** | **The frozen accessibility table is ~6 % low.** Re-run `JWL_04A_accessibility_summary` at 400–600 cloud points, or replace the phase-space sum with the energy-space quadrature. |
| 4C | **`g` does not enter `Ω_J`.** Until it does, gate item 3 cannot be evaluated in 4B at all. |
| Rev 9 | **KMS under weighting needs its cutoff named.** Rev 8 §5e.1 verified it to 1.6e-14 on a finite discrete ladder, where no tail exists. On the continuum band the weighted `Ω̃` has no convergent tail — the coupling grows as `exp(c′ξ/2)` while `(1−θ) → 1` — so `xi_cut` is part of the definition. Its residual is 6.2e-3 / 1.4e-2 / 2.2e-2 for cut = 20 / 40 / 60, flat under k-grid refinement. |
| He-II | **Phonon/roton populations and SCI.** No dispersion with a roton minimum and no SCI definition exist in this repository. Registered as open gates with the dependency named. |
| M04B | **Mathematica emitter patch outstanding.** The tautological `cPrimeEqualsTwoC`, the hardcoded A3 thresholds, and the literal `python_value` fields. More valuable now that `find_saddle_threshold` produces real Python numbers for the record to compare against. |
| Housekeeping | **The repository is not under version control**, and the rebuilt notebook is not hashed into the sequence lock. The only copy of the pre-change notebook is `review/JWL_04B_preview_backup_20260913.ipynb`. |

---

## 14 · Manifest

All paths relative to `~/Documents/IHD Programs and Builds/Jewel_Statistics/`.

**New modules** — `src/wapsi.py`, `src/jewel_partition.py`,
`src/transition_dynamics.py`, `src/validation_4b.py`, `src/toeplitz_kernel.py`,
`src/jwl04b_common.py`

**Modified** — `src/lieb_liniger.py`, `src/dressed_accessibility.py`,
`src/spectral_saddle.py`, `scripts/execute_notebooks.py`

**Scripts** — `scripts/jwl04b_wapsi.py`, `scripts/jwl04b_chain.py`,
`scripts/jwl04b_dynamics.py`, `scripts/jwl04b_dp_convergence.py`,
`scripts/jwl04b_validate.py`

**Outputs** — `outputs/tables/` (14 CSV), `outputs/logs/` (5 JSON),
`outputs/figures/` (12 PNG), `outputs/figures/superseded_synthetic_20260913/`
(23 PNG)

**Notebook** — `notebooks/JWL_04B_Dynamics_and_Thermodynamic_Closure.ipynb`,
backup at `review/JWL_04B_preview_backup_20260913.ipynb`

**Written reviews** — `review/REVIEW_2026-09-13_JWL_04B_{notebook_audit, rebuild,
wapsi_correction}.md`

---

`outputs/_blinded_until_JWL05/` was not read, listed or touched at any point in
this work.
