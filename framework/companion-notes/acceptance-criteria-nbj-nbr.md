# Acceptance criteria — NB-J (Jewel statistics) and NB-R (IHD ringdown)

*Written 4 Sep 2026, before the Codex run returns. Pre-registered so the results
are judged, not eyeballed. Every check names a number and a threshold.*

---

## 0 · Standing conditions on both notebooks

| # | Condition | Fail if |
|---|---|---|
| S1 | Units declared in cell 1 and used consistently. NB-R in `M = 1`, `c = G = 1`; NB-J in `x ≡ (ε − μ)/k_BT`, dimensionless. | Any figure axis or printed number without a unit. |
| S2 | The three convergences kept separate and reported separately: **iteration** (root/SCF stabilization), **discretization** (grid, truncation order, CF depth), **method** (does a better scheme move the observable). | Two are collapsed into one "converged" flag. |
| S3 | Cost ledger per computed object: wall-clock, iteration count, peak memory, and **accuracy gained per unit compute**. | Ledger absent, or present but not tied to an accuracy delta. |
| S4 | Python and Mathematica run the **same** frozen equations, parameters and tolerances — coordinated stages, not two independent calculations. | Any parameter that differs between `.ipynb` and `.nb` without a stated reason. |
| S5 | Every claim that survives the **IHD Replacement Test** (swap IHD symbols for any two-channel positive-metric quantum-response system and it stays true) is labelled *scaffolding*, not evidence. | A scaffolding result presented as IHD-specific evidence. |

---

## 1 · NB-R — IHD ringdown

### 1a · The independent benchmark

Computed here from scratch (Leaver/Cook–Zalutskiy solver, no tabulated data),
reproducing the corpus pole `Mω(2,2,0) = 0.37367168 − 0.08896232i` to
**8 decimals**, residual `6.17 × 10⁻⁹`. Schwarzschild, `s = −2`, `m = ℓ`:

| mode | `Mω` | mode | `Mω` | mode | `Mω` |
|---|---|---|---|---|---|
| (2,2,0) | `0.3736716844 − 0.0889623157i` | (3,3,0) | `0.5994432884 − 0.0927030479i` | (4,4,0) | `0.8091783775 − 0.0941639610i` |
| (2,2,1) | `0.3467109969 − 0.2739148753i` | (3,3,1) | `0.5826438030 − 0.2812981134i` | (4,4,1) | `0.7966315320 − 0.2843343494i` |
| (2,2,2) | `0.3010534546 − 0.4782769832i` | (3,3,2) | `0.5516849008 − 0.4790927510i` | (4,4,2) | `0.7727095326 − 0.4799081751i` |

Spectral clock `t_spec = 1 / min(−Im ω_p)`, units of `M`:

```
t_spec(220) = 11.24071459
t_spec(330) = 10.78713184
t_spec(440) = 10.61977416
```

### 1b · Checks

| # | Check | Pass threshold |
|---|---|---|
| **R1** | Benchmark pole reproduced. | `|Mω_NB − 0.37367168 + 0.08896232i| < 10⁻⁸`. Anything looser means the CF depth or the tail seed is under-resolved — say which. |
| **R2** | `t_spec` from the notebook's own dressed response equals `11.24071459 M` in the undressed limit `Σ → 0`. | Rel. error `< 10⁻⁷`. A dressed–undressed gap is the *result*; it must not be an artifact, so R2 fixes the zero. |
| **R3** | `det R_H(ω) = 0` rank-collapse **falsification** test. | Report the zero set on a stated ω-domain. If `det R_H` vanishes **at or near a physical QNM pole** with no independent structural reason, that is a fail of the response construction, not a discovery — flag it. |
| **R4** | HIMI kernel `Σ` built from the **reduced** propagator `e^{t(1−P)iL}` (Mori 1965b eq. 3.6), not the full propagator (his eq. 3.14 says these are different objects). | The notebook must print which propagator it used. This is the condition most easily violated silently — absence of the statement is a fail. |
| **R5** | Passivity `Re R_H(ω) ⪰ 0` — smallest eigenvalue of the Hermitian part swept over the ω grid. | If `λ_min < 0` anywhere, the notebook must say whether that is a kernel error or the Susskind–Thorlacius–Uglum negative-bulk-viscosity regime. "Passivity holds" without the eigenvalue sweep is a fail. Note `|Γ_SE|² ≤ Γ_SS Γ_EE` alone is Cauchy–Schwarz and constrains nothing. |
| **R6** | First perturbative pole-shift formula validated against a **direct re-solve** of the continued fraction under the same perturbation `δ`. | Discrepancy must scale as `O(δ²)`. Fit the residual vs `δ` on a log–log grid; slope `< 1.8` is a fail (means a first-order term is missing). |
| **R7** | 220/330/440 affine clock-closure. | See below — this one has a pre-registered answer. |

### 1c · R7, pre-computed — state the expected result before the run

An affine (one-parameter) relation across the three fundamentals forces the
poles to be **collinear** in the complex ω plane. On the Schwarzschild
benchmark:

```
normalized closure defect  = +9.60 × 10⁻³        (0 = exact closure)
turning angle between chords = +0.5501°
```

So in the ω plane, closure holds **to about 1%, and not better**. Taken on the
clock values themselves it does considerably worse:

```
t_spec:  11.24071459 → 10.78713184 → 10.61977416
first difference  = −0.45358
second difference = +0.28623   =  63% of the first difference
```

**A 63% second difference is not affine behaviour.** If NB-R reports the
220/330/440 closure test as *passing* on `t_spec` in ℓ, the test as implemented
is measuring something other than affinity, and the tolerance it used must be
printed. If it reports closure in the ω plane, the tolerance must be `≥ 10⁻²` —
and a criterion that loose cannot discriminate IHD from GR, which is the point of
the test.

---

## 2 · NB-J — Jewel statistics

### 2a · Scope guard

The corpus's equivalence claim is stated against **Wu 1994**, and what is held is
the preprint, which predates the erratum. Per the Anghel Comment / Wu Reply, Wu's
distribution is **conceded exactly in the diagonal case** (`α̃_ij = 0`, `i ≠ j`)
and disputed only for mutual off-diagonal exclusion.

| # | Check | Pass threshold |
|---|---|---|
| **J0** | The notebook asserts the diagonal channel case explicitly and raises if any off-diagonal coupling is switched on. | A silent off-diagonal run is a fail — it walks straight into the unresolved dispute. |

### 2b · Checks

| # | Check | Pass threshold |
|---|---|---|
| **J1** | Haldane–Wu occupancy solved from `w(ξ)^g [1 + w(ξ)]^{1−g} = ξ`, `n = 1/[w(ξ) + g]`, `ξ = e^{(ε−μ)/k_BT}`. | Residual of the defining equation `< 10⁻¹⁴` at every grid point. |
| **J2** | Analytic limits recovered: `g = 0 → n = 1/(ξ − 1)` (Bose–Einstein); `g = 1 → n = 1/(ξ + 1)` (Fermi–Dirac). | Rel. error `< 10⁻¹²` across `x ∈ [−5, 20]`. These are exact — anything worse is a solver bug, not physics. |
| **J3** | Physical bounds: `0 ≤ n ≤ 1/g` for `g > 0`; `n` strictly decreasing in `ξ`. | Any violation, including at the `n → 1/g` ceiling, is a fail. |
| **J4** | `λ → 0` benchmark (**D15.6-6**). Jewel must reduce to Haldane–Wu at `g = g₀`. | Residual vanishes **linearly** in `λ` — fit slope `1.0 ± 0.05` on a log–log sweep `λ ∈ [10⁻⁶, 10⁻¹]`. A slope of 0 means the limit is imposed, not derived. This benchmark rests on Wu eqs. (10)–(13), which the erratum does **not** touch, so it is not provisional. |
| **J5** | Path B **Lambert-W** occupation law agreed against a direct root-solve of the transcendental. | **Threshold corrected 4 Sep — see §2c.** Not an error floor but an error *order*: residual must scale as `ξ⁻²`, fitted slope `−2.0 ± 0.1`. Branch must be stated (`W₀`), branch point `ξ* = e(1−g)` must be printed, and the law must not be evaluated below it. An unstated branch is a fail. |
| **J6** | Amplitude closure `B = λ g₀(1 − g₀)` and excess kernel `K_g^J = λ g(1−g) n / (1 − g n)`. | `K_g^J` has a pole at `n = 1/g`, exactly the FES saturation ceiling from J3 — the kernel must be evaluated strictly inside, and the notebook must show the distance to the pole at every evaluation point. Silent evaluation near `n = 1/g` is a fail. |
| **J7** | Two independently toggleable residuals from Path B are in fact independent. | Toggle each with the other fixed; cross-term must be `< 10⁻¹⁰` of either. If they are not independent, the Path B result changes. |
| **J8** | The Euler–Mascheroni negative result is preserved. | It is a **clean negative**. If the run produces a `γ`-shaped coincidence, it must be reported as a coincidence at the stated numerical precision, not as a recovered constant. |

### 2c · The Lambert-W law is asymptotic, not exact — added 4 Sep

Derivation, from the occupancy equation itself:

```
g ln w + (1−g) ln(1+w) = ln ξ
w ≫ 1:      ln w + (1−g)/w = ln ξ + O(w⁻²)
u ≡ (1−g)/w:      u − ln u = ln[ξ/(1−g)]
                  w_W = −(1−g) / W( −(1−g)/ξ )
```

Branch: the argument `−(1−g)/ξ` lies in `[−1/e, 0)` iff `ξ ≥ e(1−g)`. **`W₀` is
the physical branch** (`w → ξ` as `ξ → ∞`); `W₋₁` sends `w → 0`. Branch point
`ξ* = e(1−g)`.

Measured residual vs the exact root:

| `g` | `ξ* = e(1−g)` | `ξ=3` | `ξ=10` | `ξ=10²` | `ξ=10⁴` |
|---|---|---|---|---|---|
| 0.10 | 2.4465 | 0.13 | 5.6e-3 | 4.6e-5 | 4.5e-9 |
| 0.25 | 2.0387 | 0.082 | 4.4e-3 | 3.8e-5 | 3.8e-9 |
| 0.50 | 1.3591 | 0.038 | 2.7e-3 | 2.5e-5 | 2.5e-9 |
| 0.75 | 0.67957 | 0.014 | 1.3e-3 | 1.3e-5 | 1.3e-9 |
| 0.90 | 0.27183 | 5.0e-3 | 4.8e-4 | 5.0e-6 | 5.0e-10 |

Residual falls as `ξ⁻²`, exactly the truncation order. **This is an asymptotic
law, not a closed form.** At the two points where an exact solution does exist —
`g = 0 → w = ξ − 1`, `g = 1 → w = ξ` — it is elementary and needs no `W` at all.

**Consequence for the priority claim.** The corpus records that no closed-form
Lambert-W solution of the Haldane–Wu occupancy equation exists in the
literature, and that Path B's law would be a new result if it supplies one. The
log form `g ln w + (1−g) ln(1+w) = ln ξ` is not of Lambert type for `0 < g < 1`;
it becomes so only after the `O(w⁻²)` truncation. So the likeliest true statement
is that **no exact W solution exists at all**, and the absence in the literature
is not a gap waiting to be filled. If Path B claims an *exact* law, that is the
single thing in NB-J most worth attacking. If it claims an *asymptotic* one, it
is correct and useful — but the priority language must say "asymptotic", and must
carry the `ξ ≥ e(1−g)` domain restriction.

---

## 3 · What I will do with the results

1. Recompute R1–R2 and J1–J4 here independently and diff against the notebook.
2. Diff the `.ipynb` against the `.nb` line by line on the frozen quantities (S4).
3. Report disagreements before anything advances, per SOP.
4. Report the cost ledger as accuracy per unit compute, not wall-clock alone.

### One correction to record about my own work

My first pass at an independent benchmark reconstructed Leaver's Schwarzschild
recursion coefficients from memory and landed on `Mω(2,2,0) = 0.35430 − 0.08984i`
— **5% off in the real part**, and stable under extrapolation, so the error was
in the coefficients, not the truncation. All four sign variants of the `s²` terms
I tried failed. The table in §1a is from an independent solver instead. Do not
use my hand-rolled coefficients for anything.
