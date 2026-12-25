# Review — Jewel_Statistics through Gate 3

4 Sep 2026. Independent check of the executed portion of the locked sequence
(`JWL_01`–`JWL_03`, `JWL_M01`–`JWL_M03`). Nothing in the repository was
modified; all probes live under `review/`.

---

## 1 · What passes, and passes harder than the logs record

### 1a · The two implementations genuinely agree (S4)

`JWL_M02_corridor_smoke_grid.csv` vs `haldane_wu_occupation`, all 20 grid points:

```
worst relative disagreement = 1.601e-12
```

That is the bisection tolerance in `solve_haldane_wu_log_w` (`tolerance = 1e-12`),
so the two stages agree to the limit of the Python solver's own setting. Endpoint
rows (`g = 0`, `g = 1`) agree to 0.00e+00 or ~1e-16. Coordinated stages, not
parallel calculations — this is the SOP condition, and it holds.

### 1b · The endpoint recovery is *derived*, and the log doesn't show it

`JWL_03_haldane_wu_validation.json` reports

```
"be_endpoint_error": 0.0,
"fd_endpoint_error": 0.0
```

**Those zeros are a branch artifact, not a result.** `haldane_wu_occupation`
short-circuits:

```python
if g == 0.0: return bose_einstein_occupation(...)
if g == 1.0: return fermi_dirac_occupation(...)
```

so at exactly `g = 0` and `g = 1` the solver is never called and the comparison
is `bose_einstein_occupation` against itself. An error of exactly `0.0` tests an
`if` statement.

The real question — does the *solver* reach BE and FD in the limit — is answered
by approaching the endpoints from inside. Measured on the JWL_03 grid
(`β = 1`, `μ = 0`, `E ∈ [0.05, 8]`, 500 points):

| `g → 0⁺` | `max\|n − n_BE\|` | `g → 1⁻` | `max\|n − n_FD\|` |
|---|---|---|---|
| 1e-3 | 1.451087e+00 | 1 − 1e-3 | 4.050311e-04 |
| 1e-4 | 1.573453e-01 | 1 − 1e-4 | 4.047055e-05 |
| 1e-5 | 1.586903e-02 | 1 − 1e-5 | 4.046729e-06 |
| 1e-6 | 1.588261e-03 | 1 − 1e-6 | 4.046696e-07 |
| 1e-7 | 1.588397e-04 | 1 − 1e-7 | 4.046702e-08 |

Both sides fall **exactly one decade per decade** — first order in `g` and in
`(1−g)`, with settled coefficients `1.5884e+03·g` and `4.0467e-01·(1−g)`. The
limit is derived by the solver, not imposed by the branch.

**This is the result that should be in the log.** Recommend `JWL_03` record the
limit slopes and drop, or explicitly label, the two `0.0` entries.

The Bose-side coefficient is ~3900× the Fermi-side one, which is physics, not a
defect: the error is dominated by the low-energy end where `n_BE(0.05) = 19.50`
and the leading correction goes as `g·n²`.

### 1c · The Mathematica symbolic results are correct

`JWL_M03_boundary_sensitivity.json` gives

```
dw/dg = −w(1+w) ln(w/(1+w)) / (g+w)
dn/dg = −(g+w)⁻² + w(1+w) ln(w/(1+w)) / (g+w)³
```

Verified by hand from `g ln w + (1−g) ln(1+w) = x`:

```
ln(w/(1+w)) + w′[g/w + (1−g)/(1+w)] = 0
g/w + (1−g)/(1+w) = (g+w)/[w(1+w)]
w′ = −w(1+w) ln(w/(1+w))/(g+w)            ✓
n = 1/(w+g)  ⇒  n′ = −(1+w′)/(w+g)²        ✓
```

Both correct.

**One recorded justification points at the wrong factor.** The JSON supports
monotonicity with `"dwdg_denominator_positive": "True"`. But `(g+w) > 0` is
trivially true for `g, w > 0` and carries no sign information. The monotonicity
comes from `ln(w/(1+w)) < 0`, which forces `w′ > 0` and hence `n` decreasing in
`g`. The theorem is right; the evidence field cites the uninformative half of it.

### 1d · Exclusion ceiling holds with room to spare

| `g` | `1/g` | `n(E=0.05)` | `g·n_max` |
|---|---|---|---|
| 0.1 | 10.0 | 2.947915 | 0.294791 |
| 0.05 | 20.0 | 4.749303 | 0.237465 |
| 0.01 | 100.0 | 11.222821 | 0.112228 |
| 0.001 | 1000.0 | 18.053079 | 0.018053 |

`g·n` never exceeds 0.30, so the grid stays far from saturation. Any later
excess-kernel work with a `1/(1 − g n)` pole is safe on this domain — but that
margin should be re-checked, not assumed, once fitted `g(T)` values replace the
swept grid.

---

## 2 · The one claim to keep precise

`src/jewel.py`:

```python
def jewel_occupation(energy, beta, chemical_potential=0.0, *, g):
    return haldane_wu_occupation(energy, beta, chemical_potential, g=g)
```

At Gate 3, **Jewel *is* Haldane–Wu — the same function object**. So "Jewel
recovers Haldane–Wu" is definitionally true and carries no evidential weight. The
module docstring already says this plainly ("The current baseline Jewel recovery
model is the constant-`g` Haldane-Wu occupation"), and the code is not at fault.
The exposure is downstream, in how the Gate 3 result gets described.

Suggested tightening of the `claim_boundary` string in
`JWL_03_haldane_wu_validation.json`:

> `"recovery is definitional at this gate: jewel_occupation delegates to haldane_wu_occupation; the content here is solver correctness and the first-order endpoint limits, not agreement between two models."`

---

## 3 · Gaps

| # | Finding |
|---|---|
| **G1** | `JWL_01_Data_Ingest_and_Audit.ipynb` has **7 code cells, 0 with outputs** — yet its products exist (`outputs/dataset_001_zenodo_20482260/`, `outputs/dataset_002_zenodo_18697242/`, `outputs/figures/wei_2026/`). Gate 1's evidence was produced outside its own notebook, so the notebook is not the reproducible record the sequence lock assumes. Re-run it end to end and commit the executed copy. |
| **G2** | Same on the Wolfram side: `JWL_M01_Definitions_and_Endpoint_Proofs.nb` has emitted nothing to `outputs/mathematica/`, while M02 and M03 have. The M01 definitions are what M02/M03 rest on. |
| **G3** | `outputs/fits/` is empty and `JWL_04`–`JWL_13` are unexecuted single-cell stubs. Correct and expected at this gate — noted so it isn't mistaken for a missing artifact. |

---

## 4 · Gate 4 is the real test — pre-registration before it runs

The blind occupation fit against `Fig1a1_f(epsilon)-epsilon.xlsx`. Three things
worth fixing in advance, because they cannot be fixed afterwards:

1. **Freeze the fit specification before opening `Fig3b1_alpha-T.txt` /
   `Fig3b2_alpha-T.txt`.** Free parameters, bounds, loss, and convergence
   criterion written down and hashed first. The gate is only blind if the
   specification predates the comparison.
2. **State the per-temperature error model.** Without it, "the fit is good"
   has no threshold, and Gate 5 (`JWL_09` must show residual structure) has no
   yardstick to declare structure against.
3. **The discriminator is not whether Haldane–Wu fits.**

Point 3 is the one that matters most, so stated at equation level. Jewel's
content beyond Haldane–Wu is that `g` is state-dependent — `g_I = 1 − e^{−D_I}`
in the corpus. That content is only visible if **constant-`g` Haldane–Wu fails
somewhere**:

```
constant g fits within experimental error at all T   ⇒  no residual structure
                                                     ⇒  JWL_09 finds nothing
                                                     ⇒  JWL_10 has nothing to explain
```

So a Gate 4 that succeeds *too cleanly* is the adverse outcome for the Jewel
claim, not the favourable one. Worth deciding now, in writing, what magnitude and
shape of residual would count as structure — otherwise the temptation at JWL_09
is to accept whatever turns up.

---

## 5 · Correction to my own acceptance criteria

The criteria I wrote on 4 Sep (`claude/acceptance-criteria-nbj-nbr.md`, checks
J4–J8) assumed this build followed the corpus's Path-B derivation program — a
`λ → 0` sweep, a Lambert-W occupation law, the excess kernel `K_g^J`. **It does
not.** This is an experimental-contact program against Wei et al. 2026 and Zeng
et al. 2026, with no `λ` and no Lambert-W anywhere in `src/` or `mathematica/`.

J1–J3 map over cleanly and are checked above. J4–J8 apply to the *derivation*
notebooks, not to these. The Lambert-W branch analysis (`ξ* = e(1−g)`, `W₀`,
residual `∝ ξ⁻²`) stands on its own terms but has no target in this repository.
My mistake was writing the criteria against the corpus rather than against the
build; corrected here.
