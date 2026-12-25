# JWL_M04B — what the Mathematica companion should contain

**Brief for the Codex build, 6 Sep 2026.** Written against `JWL_04B_SPECIFICATION_rev8.md`
(frozen, `JWL_04B_SPECIFICATION_rev8.sha256`). `JWL_M04B_Dynamics_and_Thermodynamic_Closure.nb`
is currently an empty stub — 2222 chars, zero input cells — so this is a clean slate.

## The principle

SOP S4 requires the two implementations to run the **same frozen equations**, and the
acceptance criteria require disagreements to be resolved before advancing. That does *not*
mean Mathematica should recompute what Python already computes. Python owns the numerics.
Mathematica's job is the three things Python cannot do:

1. **prove** what Python could only sample,
2. **settle** the symbolic questions left open in rev 8, and
3. **emit numbers a diff test can compare** — which the current record format cannot.

---

## Part A · Prove what Python only sampled

Four results in rev 8 rest on numerical evidence. Each is a one-liner in Mathematica and
each closes a real gap.

### A1 · The admissibility integral — closed form

```
Integrate[1/((E^x + 1) (E^(-(x + u)) + 1)), {x, -Infinity, Infinity},
          Assumptions -> u > 0]        (* expect  u/(1 - E^-u) *)
```

Python verified this by quadrature at four values of `u`, to `4e-16`. A closed form makes
it a theorem.

### A2 · Monotonicity of the bound — **the most load-bearing unproven claim in the spec**

```
f[u_] := 1/u - 1/(E^u - 1)
Series[f[u], {u, 0, 5}]                      (* expect 1/2 - u/12 + u^3/720 - ... *)
Reduce[D[f[u], u] < 0 && u > 0, u]           (* PROVE monotone decreasing *)
Limit[f[u], u -> 0]                          (* expect exactly 1/2 *)
```

§5b's entire bound is `sup_u dlnΩ/du = f(0⁺) = 1/2`, and that identification **requires**
monotonicity. Python established it from a 40-digit sweep over 2000 points, which is
evidence, not proof. If `Reduce` cannot close it, say so explicitly and record the failure
— an unproved monotonicity claim must not be carried as proved.

### A3 · The Hagedorn threshold — derive `max(1/2, c)`, don't tabulate it

For `g(ε) = exp(c ε/k_BT)`, Python tabulated five values of `c` and read the threshold off
as `c = 1` (and `c' = 2` for `|M|²`). Mathematica should derive

```
sup_u  d/du log[ Integrate[ E^(c(2x+u)) /((E^x+1)(E^(-(x+u))+1)), {x,-Inf,Inf} ] ]  ==  Max[1/2, c]
```

and confirm the threshold is exactly `c = 1`. Record whether `c' = 2 c` holds identically.

### A4 · The availability factor and the entropy — symbolic identities

```
ag[n_, g_] := (1 - g n)^g (1 + (1 - g) n)^(1 - g)
sg[n_, g_] := (1+(1-g)n) Log[1+(1-g)n] - n Log[n] - (1-g n) Log[1-g n]

FullSimplify[D[sg[n, g], n] - Log[ag[n, g]/n], 0 < n < 1/g && 0 < g < 1]   (* expect 0 *)
```

and the Wu equivalence by elimination — show `n/ag[n,g] == 1/ξ` is equivalent to
`w^g (1+w)^(1-g) == ξ` with `n == 1/(w+g)`, symbolically rather than by root-finding.

Also worth having symbolically, since Python only showed it converging as `1/G`:

```
(* d lnW_g/dN -> Log[ag[n,g]/n] via Stirling, at fixed n = N/G, G -> Infinity *)
```

---

## Part B · Settle what rev 8 left open

These are genuinely unresolved. They are the highest-value items in this brief.

### B1 · Does `𝒢_g(x)` have a closed form?

The per-orbital generating function is

```
G[x_, g_] := Sum[Binomial[(m-1)(1-g) + 1, m] x^m, {m, 0, Infinity}]
```

Rev 8 §5d.5 established that the *physical* object is a **polynomial** of degree
`Ceiling[1 + 1/g] - 1` (coefficients beyond the Haldane domain go negative), and that it
terminates by itself only when `1/g` is an integer. What was **not** settled is whether the
untruncated series has a closed form.

Conjecture to test, and it was checked only at the two endpoints: the generalized binomial
series of *Concrete Mathematics* §5.4 — with `t = 1 - g` and `B` defined by `B == 1 + x B^t`,

```
G[x, g]  ==?  B^(2 - t) / (t - (t - 1) B)
```

Verified `g=1 → 1+x` and `g=0 → 1/(1-x)`; never checked for `0 < g < 1`. This is the
Fuss–Catalan / Lambert family, so if it holds it connects directly to the Path B Lambert-W
result and to the acceptance-criteria finding that the exact `W` solution does not exist.

### B2 · G7 — the heat-kernel functional equation. **Nobody has run this.**

Rev 8 registers it as the actual discriminator for whether `ζ_J(s)` has a functional
equation, and it has never been evaluated.

```
KJ[t_] := Tr[ Pacc . MatrixExp[-t H] ]     (* accessible heat-kernel trace *)
(* test:  KJ[t] ==? t^-p KJ[c/t]  for some p, c *)
```

A positive result would be a major finding. A negative one closes the question and stops
the ζ line from being carried further than it earns — which, per §5d.3, is the standing
risk.

### B3 · `ζ_J(s)` continuation — the strip is **empty**

Measured: `α_0 = +0.0054`, `α_∞ = +1.6449`, so the strip `α_∞ + 1 < Re s < α_0 + 1` reads
`2.6449 < Re s < 1.0054` and does not exist. The ordinary Mellin transform is therefore not
defined. Mathematica should either construct an explicit continuation/regulator and **name
it**, or demonstrate that none is available. Do not quote `ζ_J(s)` values without one.

### B4 · The integrability condition, symbolically

Python computed the curl by finite differences and confirmed the condition to `5.6e-17`.
Do it symbolically for general `g({n_j})`:

```
Phi[n_, g_] := D[Log[ag[n, g]], g]
(* show  curl_ij = Phi[n_i,g_i] g'[y_i] w_ij - Phi[n_j,g_j] g'[y_j] w_ji
   and hence exactness <=> Phi[n_i,g_i] g'[y_i] uniform over coupled pairs *)
```

Under rev 8's route (c) this is moot for IHD's own case — but it is the general statement
and it belongs in the record, because it is what makes route (c) *load-bearing* rather than
convenient.

---

## Part C · What M04B should NOT do

Do not re-implement, in Mathematica:

- the orbital-inventory DP (`_choose_n_spectrum`) or the saddle sweeps,
- the H-theorem Monte Carlo over perturbation directions,
- the `α_T` kernel SVD.

These are Python's, they are already verified, and duplicating them buys a second number to
reconcile with no independent leverage. The cost ledger (S3) should reflect that the
Mathematica track is symbolic, not numerical.

---

## Part D · Fix the record contract — this is the part that matters most for S4

`outputs/mathematica/JWL_M04A/JWL_M04A_headless_execution_record.json` records
`evaluation_ok`, `elapsed_seconds`, and downvalue **counts**. It carries **no results**, so
it cannot detect a disagreement between the two implementations — which is exactly what S4
and the acceptance criteria require it to do. `validation_passed: true` there means only
"the cells ran."

M04B's emitter should write results, each paired with the Python value and a tolerance, so
`tests/test_mathematica_records.py` can assert agreement rather than existence:

```json
"cross_check": {
  "admissibility_integral":   {"symbolic": "u/(1-E^-u)", "verified": true},
  "bound_series":             {"coefficients": [0.5, -0.0833333, 0, 0.00138889],
                               "python_value": 0.5, "tolerance": 1e-12},
  "monotonicity_proved":      {"result": true, "method": "Reduce"},
  "hagedorn_threshold_c":     {"mathematica": 1.0, "python": 1.0, "tolerance": 1e-9},
  "matrix_element_threshold": {"mathematica": 2.0, "python": 2.0, "tolerance": 1e-9},
  "a_g_endpoints":            {"g1_residual": 0.0, "g0_residual": 0.0},
  "s_prime_identity":         {"residual": 0.0, "python_residual": 3.1e-10},
  "generating_function":      {"closed_form": "<expr or null>", "endpoints_ok": true},
  "heat_kernel_func_eq":      {"holds": null, "p": null, "c": null},
  "zeta_strip":               {"alpha_0": 0.0054, "alpha_inf": 1.6449, "empty": true,
                               "regulator": "<named or null>"}
}
```

Add M04B to the `RECORDS` dict in `tests/test_mathematica_records.py`, and add an assertion
that every `python_value` field agrees with its Mathematica counterpart within tolerance.
That closes S4 for the first time in this track.

---

## One thing to check while building

The M04A record carries `transition_anchor_g = 0.91941` and `transition_anchor_D = 2.5184`
at 840 nK. Those are **not independent**: `1 - e^{-2.5184} = 0.919412`, matching to
`1.6e-06`, so the pair already satisfies `g_I = 1 - e^{-D_I}` exactly and only one of them
is free.

Under rev 8 §5i.2, with `ρ = ρ_eq` the accessibility law closes on itself,

```
g = 1 - Tr[ ρ_eq(g) · E_acc ]
```

so `g = 0.91941` should be **derived** from that fixed point given `E_acc`, not carried as
an anchor. If M04B can solve the fixed point symbolically and land on 0.91941, that is a
zero-parameter prediction and much stronger than any fit. If it cannot, the notebook should
say plainly that the anchor is currently an input rather than a result — check S19.
