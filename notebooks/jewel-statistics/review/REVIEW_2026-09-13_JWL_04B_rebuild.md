# JWL_04B rebuild — report

**13 Sep 2026.** Notebook 4B rebuilt against the real modules and rerun. Test suite
194 passed / 4 skipped, identical to the pre-change baseline. Notebook executes
13/13 code cells, 0 errors. Validation 26/29, with the three failures being
findings rather than faults.

---

## 0 · Three premises that the inspection did not support

Stated up front because they shaped the brief.

**0a · The legacy modules were never deleted.** `multipair_counting.py` (351 lines),
`spectral_saddle.py` (525), `sector_partition`, `saddle_exponent`,
`_choose_n_spectrum`, `legacy_floor_cap` and `edge_trim` are all present in `src/`
and in their corrected form — rev 8 §10 pins them with tests. The zero-hit audit was
a property of the *notebook*, which imported nothing: `import src` / `from src` /
`sys.path` all had zero occurrences in its code cells, so it could not have reached
them. The architecture was intact; only the notebook was disconnected. Nothing was
restored, because nothing was missing — the modules were wired in.

**0b · The TBA momentum grid was not the convergence floor.** Refining it alone from
2001 to 16001 points moves `max_u dlnΩ/du` by 3.6e-4 and drives `ε_D` down to
1.6e-5. It is the *least* important of the three axes. The binding axes are the
energy bins and the `u` step (§5 below). The instruction to refine jointly is right,
and the measurement now shows why — but not for the stated reason.

**0c · Phonon/roton populations and the SCI cannot be built from this repository.**
Word-boundary `SCI` has **zero** occurrences anywhere in the tree. `phonon` and
`roton` appear only as explicit exclusions — `src/dressed_accessibility.py:22-24`:
*"NOT implemented here, by contract: matrix elements, Fermi-golden-rule rates,
density-response weights, and any phonon-roton branch. This is a 6Li2 … continuum,
and no roton minimum exists in the model"* — and `JWL_M04B` §1 forbids introducing
one. Per your decision these were left as declared open gates here and belong to the
He-II / JEWEL program. Requirements 5 and 7 are therefore **not** delivered in 4B,
by design, with the dependency named in `jewel_partition.OPEN_GATES`.

---

## 1 · Physics components restored

| Link in the chain | Where it now lives | Status |
|---|---|---|
| Microscopic dispersion | `build_yang_yang_state` (FFT kernel) | wired in, §1 of the notebook |
| FES state counting, `Δd_i = −Σ_j g_ij ΔN_j` | `jewel_partition.exclusion_shift`, `available_states`, `per_bin_kernel` | **new** |
| Per-bin Haldane kernel `W_g(N,m)` | delegates to `multipair_counting._bin_weight` | wired in |
| Product-kernel sum `Z_N = Σ W_N Π K` | `product_kernel_coefficients`; checked against `brute_force_product_kernel` | **new check** |
| Weighted accessible phase space | `weighted_accessible_phase_space` — discrete sum *and* continuum integral | **new** |
| Physical sector partition `Z = Z₀ + Σ_n Z_n` | `build_partition`, `PartitionBuild.sectors` | **new** |
| Thermodynamics `F, U, S, C_V` | `thermodynamic_curve` | **new** |
| `E_acc` and the `g` fixed point | `accessibility_operator`, `equilibrium_trace`, `solve_g_fixed_point` | **new** |
| Jewel channel partition | `jewel_channels` | **new** |
| `ΔE²`, `\|⟨f\|V\|i⟩\|²`, transition intensity | `transition_dynamics` | **new** |
| Kinematic vs dynamic diagnosis | `kinematic_diagnostic`, `dynamic_diagnostic`, `classify_failure` | **new**, two numbers, never combined |
| DP convergence gate | `scripts/jwl04b_dp_convergence.py` | **new**, four ladders |
| Validation | `validation_4b` — 29 checks returning values, not asserts | **new** |

### The `E_acc` operator — how it was fixed without inventing anything

The corpus chain is `E_acc → f = Tr(ρE_acc) → D_I = −ln f → g_I = 1 − e^{−D_I}` with
axiom (1) `0 ⪯ E_acc ⪯ 1`. 4A's accessibility field is `A_g = 1 − e^{−k_BT/ΔE}`, and
since `u ≡ ΔE/k_BT` the depth is `D = 1/u`. Therefore

```
E_acc(u) = e^{−1/u} ∈ (0,1)          automatically, no clipping
g = 1 − Tr[ρ_eq(g) E_acc],  ρ_eq(u) ∝ Ω_J(u;g) e^{−u}
```

This is the §5i.2 fixed point with **zero free parameters** — no slope, width or
shape chosen anywhere — and it delivers the `[0,1]` range constraint for free, which
is exactly consequence 1 of §5i.2. It replaces the previous notebook's
`E_acc = 1 − e^{−0.45x}`, whose undeclared `0.45` moved the root from 0.38 to 0.81.

---

## 2 · New and modified source modules

**New**

- `src/toeplitz_kernel.py` — FFT-Toeplitz TBA kernel, matrix-free state-density solve, `verify_against_dense`
- `src/jewel_partition.py` — FES counting → phase space → `Z` → thermodynamics → `E_acc` fixed point → channels; `OPEN_GATES`
- `src/transition_dynamics.py` — Hermitian couplings, weighted excitation spectrum, KMS, the two diagnostics, `find_saddle_threshold`
- `src/validation_4b.py` — 29 reporting checks
- `src/jwl04b_common.py` — one definition of `n1d_for(T)` and the temperature grids (previously copy-pasted into each script)

**Modified**

- `src/lieb_liniger.py` — `dressed_energy` applies `K` by FFT instead of materialising an M×M array. One line plus an import; identical results.
- `src/dressed_accessibility.py` — `solve_state_density` gains `method="fft"` (default) / `"dense"` (the original, kept as reference).
- `src/spectral_saddle.py` — `spectral_density` gains `c_prime` (Hermitian `|M|²` weight, which factorises over the two legs), `xi_cut`, `momentum_points`, and returns `omega_rev`, the reverse process. All default to reproducing the previous behaviour exactly.
- `scripts/execute_notebooks.py` — fixed a pre-existing crash: a log file whose JSON is a list made `.get` raise *after* a successful run, so a clean execution reported as a failure.

**New scripts** — `jwl04b_chain.py`, `jwl04b_dynamics.py`, `jwl04b_dp_convergence.py`,
`jwl04b_validate.py`. They write to `outputs/tables` and `outputs/logs`; the notebook
reads the caches, so it executes in 9 s and deterministically.

### The kernel change, and why it was a precondition

`K(k−k′) = 2/(1 + (k−k′)²)` is symmetric Toeplitz on a uniform grid. Both TBA solves
were building it densely and `solve_state_density` was factorising it — O(M²) memory,
O(M³) time. Measured: M=1201 → 0.435 s, M=4001 → 13.4 s, **M=16001 → OOM kill**.
Matrix-free by FFT:

```
matvec        M=1201  rel err 2.9e-14      state density  M=1201  7.9e-14   dense 0.435 s → fft 0.004 s
              M=4001          9.0e-14                     M=4001  1.5e-13   dense 13.38 s → fft 0.007 s
fft only      M=8001 0.013 s   M=16001 0.029 s   M=32001 0.057 s   M=64001 0.135 s   (49 iterations each)
```

Joint refinement was not merely undone before this — it was unreachable.

---

## 3 · Notebook sections added or replaced

The whole notebook was replaced. The previous one (36 cells, `status:
executed_light_visual_preview`) built every curve from
`Ω̂ = amp·(1+u²)^α`, `α = 0.05 + 0.12(1−g) + 0.025 log₁₀(T/260+1)`, touching no module,
no spectrum and no frozen 4A array. It is preserved at
`review/JWL_04B_preview_backup_20260913.ipynb`, and its 22 figures moved to
`outputs/figures/superseded_synthetic_20260913/` with a README naming the three that
are actively misleading (KMS zero by algebra; curvature `+2α` where the truth is the
universal `−1/12`; slope bound `½+α` instead of `½`).

New structure — 28 cells, 13 code:

| § | Content |
|---|---|
| 0 | Scope, what was replaced and why, sealed-material statement |
| 1 | Microscopic dispersion; kernel verification numbers |
| 2 | FES: Haldane relation, `W_g(N,m)` against both endpoints, `a_g`, `χ_g`, ceilings |
| 3 | Product-kernel sum vs the explicit sum; one-particle sum rule; `A_n(E)` |
| 4 | Weighted accessible phase space, discrete and continuum |
| 5 | Sector decomposition, sector shares, saddle criterion per sector |
| 6 | `F, U, S, C_V`; the G3 promotion gate |
| 7 | `E_acc` fixed point, Jewel channels, and the two-depths finding |
| 8 | Microreversibility, KMS on the real spectrum, the `c′` threshold |
| 9 | Kinematic vs dynamic margins, kept apart |
| 10 | DP convergence, four ladders, Richardson |
| 11 | Validation table |
| 12 | Open gates and handoff |

Machine-readable outputs: `JWL_04B_{sectors, thermodynamics, phase_space,
fixed_point_map, dp_convergence, transition_kms, transition_threshold}.csv` and four
JSON logs.

---

## 4 · Numerical validation

29 explicit checks. 26 pass; 3 fail and the failures are the findings.

```
kernel.matvec_vs_dense                 1.26e-14 <= 1e-11
kernel.state_density_vs_dense          3.43e-14 <= 1e-10
counting.one_particle_sum_rule         0.00e+00 <= 1e-12     ← exact
counting.product_kernel_g0             1.81e-16 <= 1e-12     ← DP vs explicit sum
counting.product_kernel_g0.5           1.73e-16 <= 1e-12
counting.product_kernel_g1             1.14e-16 <= 1e-12
counting.fermi_endpoint                7.20e-15 <= 1e-12
counting.bose_endpoint                 6.52e-14 <= 1e-12
occupation.domain_g{0.25,0.5,0.75,1}   1.00e-03 >= 0
occupation.a_g_real                    0.00e+00 <= 0
partition.sector_reconstruction        0.00e+00 <= 1e-12
partition.jewel_closure                1.22e-16 <= 1e-12
partition.f_in_unit_interval           4.02e-01 <= 1
partition.nonnegative_omega            0.00e+00 <= 0
partition.top_sector_share             8.35e-01 <= 1          (reported, not required small)
thermo.all_finite                      pass
thermo.entropy_nonnegative             3.45e+01 >= 0
transition.kms_detailed_balance        1.68e-04 <= 5e-2       ← genuine, failable
transition.delta_E2_finite             pass
grid.refinement_stability              1.49e-02 <= 2e-2
grid.momentum_stability                3.37e-05 <= 1e-3

FAIL*  thermo.U_identity_gap           7.69e+00 <= 0.5
FAIL*  diagnostic.kinematic_margin    -1.03e+00 >= 0
FAIL*  diagnostic.dynamic_margin      -2.00e+00 >= 0
```

**The DP is now tied to its own definition.** `brute_force_product_kernel` sums
`Π_j W_g(N_j, m_j)` over occupation vectors explicitly and agrees with
`_choose_n_spectrum` to 1.8e-16 at `g = 0, 0.5, 1`. That is the check that stops the
dynamic program being an isolated numerical routine.

**The KMS check is no longer circular.** The previous notebook defined
`Ω(u) = e^{u/2}Ω̂(|u|)`, making `Ω(−u)/Ω(u) = e^{−u}` an algebraic identity — measured
4.4e-16 across every `T, g, u`, and incapable of failing. `spectral_density` now
returns `omega_rev`, the reverse process `θ_p(1−θ_h)`, integrated independently by the
same quadrature. Their ratio is `e^{−u}` to **1.7e-4** at 840 nK, and it can fail.

### Reproduction of the frozen rev 8 numbers

The rebuild reproduces the sector table it was supposed to:

| n | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| rev 8 §5 (840 nK, g=1) | −0.021 | +0.105 | +0.440 | +0.471 | +0.476 |
| this rebuild | −0.0156 | +0.1056 | +0.4392 | +0.4703 | +0.4756 |

and `occ_total = 18.9280`, `emp_total = 482.83` against rev 8 §4's 18.9 and 482.8.

---

## 5 · Convergence

`ε_D = |max_u dlnΩ/du(L) − (L−1)|`, at 840 nK, n = 4 pairs.

| ladder | final value | final `ε_D` | Richardson limit | gap to ½ |
|---|---|---|---|---|
| momentum only (2001→16001) | 0.473491 | **1.6e-05** | 0.473507 | **0.0265** |
| bins only (520→4160) | 0.484320 | 4.7e-03 | 0.489047 | 0.0110 |
| `du` only (0.025→0.0031) | 0.479815 | 1.8e-03 | 0.481596 | 0.0184 |
| **joint (all three)** | 0.492224 | 7.3e-03 | **0.499554** | **0.0004** |

**Every single-axis ladder converges confidently to a different, wrong limit.** The
momentum axis is the worst offender precisely because it looks best: `ε_D` = 1.6e-5,
two orders below the others, certifying a value 0.027 away from the analytic bound.
Only joint refinement extrapolates to 0.4996 — within 0.0004 of the exactly-derived
`1/2` of rev 8 §5b/§5c. To my knowledge that is the first numerical confirmation of
that bound on the real DP rather than in closed form.

The sum rule holds to ≤2.2e-16 at every level of every ladder, so no level is
contaminated by the C1-class failure.

---

## 6 · Physics results this rerun establishes

1. **No saddle anywhere.** `sup_u dlnΩ_n/du` saturates near 0.49 and never reaches 1,
   at every temperature and every pair sector to the hard cap. Consistent with rev 8,
   now on the rebuilt chain.

2. **`Z` terminates by exhaustion, not decay.** The last admissible sector `n = N₁D`
   carries 66 % (260 nK), 83 % (840 nK), 89 % (3911 nK) of `Z`. Near the Fermi edge a
   pair costs almost nothing, so the state count is limited by particle number, not
   by energetics.

3. **`Z_J` does not close thermodynamically — falsifier G3 fires.** On a fixed-N path,
   `U_thermo = −∂lnZ/∂β` and `U_direct = ⟨E⟩` differ by a factor of ~8.7 (worst
   `|gap|/|U| = 7.69`). `Ω_J(u;T)` is itself T-dependent: at fixed N the occupied
   inventory is fixed but the *empty* inventory grows with T, so `lnZ` rises faster
   than a fixed-spectrum partition function. `U_direct` is the meaningful internal
   energy; `U_thermo` is not. Per G3 this is reported, not promoted.
   `C_V/k_B = 0.9897–0.9942` across the grid, which is the sensible number.

4. **The `c′` threshold, measured on the real spectrum for the first time.**
   Rev 8 §5e.1 derives `c′ = 2` on a *flat* DOS. On the real Lieb–Liniger spectrum:

   | T (nK) | 260 | 840 | 3911 |
   |---|---|---|---|
   | `c′` threshold | 2.0176 | 2.0180 | 2.0186 |

   Slightly above 2 at all three, which is the right direction — the 1D DOS falls as
   `E^{−1/2}` and works against the coupling.

5. **A definitional conflict in the corpus, surfaced by the fixed point.** IHD's own
   zero-parameter prediction and the Gate-4 anchor table disagree and diverge with
   temperature:

   | T (nK) | 260 | 525 | 840 | 1330 | 1680 | 2607 | 3102 | 3911 |
   |---|---|---|---|---|---|---|---|---|
   | `g*` (fixed point) | 0.5790 | 0.5860 | 0.5911 | 0.6031 | 0.6362 | 0.6491 | 0.6262 | 0.6633 |
   | `g_⊥` (Gate 4) | 0.5414 | 0.7928 | 0.9194 | 0.9815 | 0.9935 | 0.9996 | 0.9999 | 1.0000 |
   | Δ | +0.038 | −0.207 | −0.328 | −0.378 | −0.357 | −0.351 | −0.374 | −0.337 |

   All residuals are ≤5.4e-7 and every root is bracketed, so this is not a solver
   artifact. Two contributing facts: **all eight** Gate-4 rows are `1 − e^{−D_⊥}` to
   ≤5.4e-6, so that table is the accessibility law restated rather than an independent
   measurement; and the two use different `ΔE` — `D_⊥ = k_BT/ħω_⊥` is trap geometry,
   `D_I = k_BT/ΔE` here is the particle–hole excitation energy. **The corpus carries
   two inequivalent depths under one symbol.** That is a definitional question for the
   framework, not a discrepancy to tune away, and it should be settled before either
   number is quoted as an IHD prediction.

6. **Diagnosis.** Kinematic margin `−1.031` at all three temperatures: the state space
   cannot support the saddle, and no coupling strength changes that, because `|M|²`
   multiplies the count rather than steepening the admissibility factor. Dynamic
   margin for the null probe is `−2.00` by construction; the meaningful statement is
   result 4 — a real probe needs its own `c′` measured, and if the saddle appears only
   above 2.018 it belongs to the probe (G4), not to the state count.

---

## 7 · Remaining unresolved

**Open gates — dependency named, nothing manufactured**

- `phonon_roton_populations` — needs a dispersion with a roton minimum. Not present in a 1D Lieb–Liniger continuum. → He-II / JEWEL.
- `shear_compression_integral` — no definition, no inputs, no reference implementation anywhere in this repository. → He-II / JEWEL.
- `coherent_decohered_split` — the corpus axiomatises an *exact state/effect split* `(E_acc, 1−E_acc)`, giving accessible vs inaccessible. A third "decohered" channel needs a decoherence map no document here defines. `jewel_channels` returns the two-way split only.

**Numerical, declared**

- **The weighted `Ω̃` has no convergent tail.** For `c′ > 0` the coupling grows as `exp(c′ξ/2)` while `(1−θ) → 1`, so `xi_cut` is part of the *definition*, not a numerical convenience. Its KMS residual is 6.2e-3 / 1.4e-2 / 2.2e-2 for `xi_cut = 20 / 40 / 60`, and flat under k-grid refinement — a cutoff property. Rev 8 §5e.1 verified KMS-under-weighting to 1.6e-14 on a *finite discrete ladder*, where no tail exists; on the continuum band the statement needs the cutoff named. **This is a refinement to a rev 8 claim and should be carried into the next revision.**
- `c′` recovered by back-fitting `ln[Ω̃/Ω̃₀]` is distorted once the cutoff dominates (R² recorded in metadata). `c_prime_requested` is exact by construction and `find_saddle_threshold` is the S14 number; the back-fit is a sanity check only.
- The accessible-phase-space `u` window `[0.02, 26]` holds 7.7 % / 13.3 % / 24.9 % of the total pair measure at 260 / 840 / 3911 nK. The discrete and continuum forms agree to 2–9e-4 *within* it. The excluded remainder is band-edge pairs at `u ~ 10⁴`; whether they matter for any downstream claim has not been tested.
- `partition.top_sector_share` is 0.83, so `Z` is dominated by its last term. The sum is complete (the cap is physical), but any quantity sensitive to the *tail* of the pair-number distribution inherits that.

**Not done**

- No Mathematica-side work this pass. The `M04B` emitter patch from the earlier review (the tautological `cPrimeEqualsTwoC`, the hardcoded A3 thresholds, the literal `python_value` fields) is still outstanding and is now more valuable, since `find_saddle_threshold` gives real Python numbers for the record to compare against.
- The rebuilt notebook is not hashed into the sequence lock.
