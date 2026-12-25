# review/

Independent verification probes, 4 Sep 2026. Read-only with respect to the
project: nothing here is imported by `src/`, `notebooks/` or `tests/`.

Run from the repository root with `src` on the path:

    python3 -c "import sys; sys.path.insert(0,'src'); exec(open('review/endpoint_probe.py').read())"

- `endpoint_probe.py`  — approaches g -> 0+ and g -> 1- through the solver, to
  test whether the BE/FD limits are derived rather than short-circuited by the
  `g == 0.0` / `g == 1.0` branches in `haldane_wu_occupation`.
- `ceiling_probe.py`   — exclusion ceiling `n <= 1/g` and the margin `g*n_max`.
- `s4_crosscheck.py`   — Python vs the Mathematica `JWL_M02` smoke grid.

Findings are written up in `REVIEW_2026-09-04_Gate3.md`.

---

## Change record, 2026-09-04

Applied during the Gate 3 review, with sign-off on the Gate 4 repoint:

| Area | Change |
|---|---|
| `JWL_03` | Added a one-sided limit sweep that runs the solver. The log now carries `be_limit_slope = 0.99980`, `fd_limit_slope = 1.00000` and their coefficients, instead of two `0.0` values produced by the `g == 0.0` / `g == 1.0` branches. `claim_boundary` rewritten to say the Gate 3 recovery is definitional. |
| `JWL_01` | The `alpha(T)` quick-look is replaced by a blind-safe `Fig2b` look with an explicit blind assertion. Notebook re-executed end to end, so Gate 1 is now reproducible from its own record. |
| Blind | `quick_fig3b1_alpha_vs_t.png` moved to `outputs/_blinded_until_JWL05/`. |
| Gate 4 | Fit target repointed from `Fig1a1` (theory curves) to `Fig2b` + `Fig2d_slope_experiment`. `Fig1a1` demoted to a `JWL_03` solver fixture. |
| Spec | `JWL_SEQUENCE_LOCK.json` amended (`gate_4_target_repoint`), `README.md` and `DATA_PROVENANCE.md` updated to match. |
| Tests | `tests/test_fig1a1_reference_fixture.py` added; `tests/test_sequence_lock.py` extended with the new contract, a pre-registration hash check, and an amendment check. |
| `JWL_M01` | `mathematica/scripts/JWL_M01_emit_record.wl` gives M01 the file-emitting contract M02/M03 already had. **Not yet run** -- needs a Wolfram kernel. |
| Gate 4 | `GATE4_PREREGISTRATION.md` frozen and hashed. |

**Interpreter note.** `JWL_01` and `JWL_03` were re-executed with CPython 3.10
(numpy 2.2.6, pandas 2.3.3), not the project's `.venv` (CPython 3.14). Re-run
both in the project venv before treating the stored outputs as canonical.

## Second pass, 2026-09-04 — making both tracks actually emit

Root cause of the "I ran it but nothing appeared" problem, on both sides:

- `JWL_M01`–`M03` resolved the project root with `NotebookDirectory[]` (empty
  outside the front end) and contained **no `Export` at all**. The `M02`/`M03`
  records already on disk were produced by something other than those notebooks.
- Executing cells in an editor does not necessarily write the `.ipynb` back, so
  a notebook can look re-run while the stored document is untouched.

Added:

| Path | Purpose |
|---|---|
| `mathematica/scripts/JewelRunner.wl` | Shared root resolution, kernel loading, staged printing, record writing, `_STATUS.txt` on abort |
| `mathematica/scripts/JWL_M0{1,2,3}_emit_record.wl` | One emitter per notebook, running the notebook's own content through the project Kernel package |
| `mathematica/scripts/run_M01_to_M03.wl` | Runs all three |
| `scripts/execute_notebooks.py` | Executes notebooks in place; reports `executed` cells and the interpreter that ran them |
| `scripts/run_python_track.sh` | Python track end to end, then the suite |
| `tests/test_mathematica_records.py` | Validates the M-records if present, skips with the exact command if not |
| `RUNNING.md` | Terminal instructions for both tracks |

The three `.nb` files were patched: robust root resolution, plus a final
"Emit Record" section so a front-end run leaves the same artifact as a headless
one. Suite: **41 passed, 2 skipped** — the skips are `JWL_M01`, pending a
Wolfram run.

## Third pass, 2026-09-04 — JWL_M06 and pre-registration rev 2

`JWL_M06` was an empty stub. Derived and populated:

```
E/(N k_B T) = (g/2)(N/t) + ln(1 - e^-y) + [pi^2/6 - Li2(e^-y)]/y,   y = N/t,  t = kT/(hbar w)
```

from the identity `n dx = dw/(w(1+w))` — the Jacobian cancels the occupation and
`g` leaves the measure, so `N = -t u0` and `s = exp(-N/t)` carry no `g`. Hence
**`g` enters the energy per particle only through the linear term**, and the EOS
measures `g` through the slope of `E/N` in `N`, with `d(slope)/dg = 1/2` exactly.

Two consequences, both in `GATE4_PREREGISTRATION.md` rev 2:

1. `mu` is not a free parameter — it is fixed by `N` and `T`. Rev 1's 15 nuisance
   `mu_T` were an artifact. `k` drops from 16 to 2, `nu` from 219 to 233, and
   test A's threshold from 1.287 to 1.278.
2. The closed form is not fit-grade everywhere. Against exact level sums it
   converges as `O(1/t)` and fails for `g -> 0` at large `y` (10% at `t = 21`,
   `y = 10`) because without an exclusion ceiling the continuum misses
   ground-state crowding. The Gate 4 likelihood uses the level sum.

Confirmed against the authors' own `Fig1b1` theory curves: the closed form fits
`FD` at log-RMS 6.8e-4 with one fitted `t = 20.82`, while their `BE` curve tracks
the level sum (0.09161 vs 0.09164 at `N1D = 496`), not the continuum.

Rev 1 is retained unmodified with its original hash `72287a30…`; rev 2 is
`cfc24978…`. Both are checked by the suite. **83 passed, 1 skipped** — the skip
is the Python↔Wolfram EOS comparison, pending a `JWL_M06` run.

### JWL_M06 run, 2026-09-04 08:15 — cross-check closed

```
worst |value| disagreement : 9.06e-15   (y=0.05, g=0.2)
worst |slope| disagreement : 6.01e-11   (y=0.05, g=0.5)
tolerance                  : 1e-10
```

45 grid rows, Wolfram `PolyLog[2, ...]` at 20 digits against the in-project
dilogarithm in double precision. The Gate 4 pre-registration's pre-`JWL_04`
requirement is met. Suite: **84 passed, 0 skipped.**

Note on the slope margin: `6.0e-11` clears `1e-10` but not by much, and it sits
at the smallest `y` on the grid, where `dE/dy = 0.00278` is a difference of
larger terms and relative error is amplified. It is a floating-point margin, not
a disagreement about the mathematics — but if the Gate 4 fit ever evaluates the
slope at `y < 0.05`, re-check it there rather than assuming this margin holds.

## Fourth pass, 2026-09-04 — anisotropic EOS, and how Wei et al. actually extract alpha

Two blind-preserving extractions from arXiv:2606.19009 (apparatus, then method).
The blind held: no alpha value, range or trend reached this session.

**The anisotropic generalization.** Transverse modes are independent 1D channels
(the Jacobian identity is indifferent to the density of states):

```
eps_{k,n} = (k+1/2) hbar w_z + (n+1) hbar w_perp,  degeneracy (n+1)
m_n = beta*mu - (n+1) Lam,   Lam = hbar w_perp/kT = 1/D_perp
m_n = -g ln s + ln(1-s);  N_ch = t(-ln s);  E_ch = m_n N_ch + t[pi^2/6 - Li2(s) - g(ln s)^2/2]
```

Wei's eps is the AXIAL kinetic energy, so the observable is half the axial energy
per particle. Validated against the full discrete double sum over (k,n): 1.3e-4
at t = 25, 5e-7 at t = 300, converging as O(1/t^2).

**The leverage result.** g = 0 -> 1 spread in eps, against the measured error bar:

```
  T = 260 nK    spread/sigma = 1.4 .. 12.6   (over omega_z 213-378 Hz, N_1D 10-50)
  T = 840 nK    spread/sigma = 0.05 .. 0.48
  T = 1680 nK   spread/sigma = 0.01 .. 0.11
```

Once D_perp > 1 the channels go dilute and dilute is classical: eps -> kT/2 for
every g. The energy data carries no information about g above the lowest
temperature or two. Pinned in tests/test_anisotropic_eos.py.

**How the paper gets a signal anyway.** Its forward model is strictly 1D on
levels E_j = (j+1/2) hbar w, transverse frozen throughout. It fits the SLOPE,

```
(1/hbar w) d(eps)/d(N_1D) = g(xi_gamma * xi_T, alpha)
xi_T = -a_1D/lambda_T,  xi_gamma = -a_ho/(a_1D sqrt(N_1D))
```

extracted per temperature by a linear fit, then inverts g on a grid in alpha of
step 0.1. Not a least-squares fit -- a root-find, one temperature at a time.
Transverse occupancy is handled AFTER the fact, on the final parameter:

```
alpha_tilde = alpha / D_perp^2        D_perp = kT/(hbar w_perp)
```

The paper calls this "rough" and gives a counting argument, not a derivation.

**Why that matters here.** D_perp is proportional to T, so the correction
imposes a T^-2 factor on the corrected parameter by construction. A trend test
run on alpha_tilde is therefore substantially a test of the correction rather
than of the data -- which is precisely what rev 2 section 7 test B would have
been measuring. Stated structurally; no alpha values were seen.

**Data blocker partly resolved.** Fig2e carries experimental N_1D directly for
five temperatures. At T = 260 nK the Fig2b and Fig2e point counts match (9 = 9)
and the empirical ratio N_1D/N_total = 3.797e-4 identifies the u_ODT = 3.5 V
S2a curve (3.781e-4, 0.4%). Elsewhere Fig2e is a subset and the S2a curves are
nonlinear, so interpolate the curves rather than using a slope.

Also from the extraction: T_TG = 4000 nK, and only the 260 nK point is certified
deep in the Tonks-Girardeau regime (T/T_TG ~ 0.07). Five of the fifteen
temperatures sit above T_TG entirely.

Suite: **102 passed.**

## Rev 3 frozen, 2026-09-04

```
rev 1  72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca
rev 2  cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0
rev 3  cba56e7c1598755d43fb58c26211a560406d693b1bf790d4e415b0ca70a143a3
```

Two-stage Gate 4. Stage 1 (Wei pipeline replication) is complete and recorded in
rev 3 section 1: their Fig2d slope reproduced to 2.63% at 260 nK, the Methods C
reduction shown to collapse to `1/sqrt(2 pi y)` (4.1e-16), and `omega_z(T)`
recovered at 210.8 Hz against their stated 213 Hz.

Stage 2 declares THREE parameters before the blind opens -- `alpha_raw`,
`alpha_tilde = alpha_raw/D_perp^2`, and `alpha_aniso` -- because
`s_corr = s_raw - 2` holds by construction and a trend test on the corrected
parameter alone cannot separate physics from the correction. Decision rules
R1-R4 and falsifiers F1-F6 are registered. Primary domain is `T < T_TG = 4000 nK`,
eight temperatures.

Suite: **111 passed.**

## Rev 4 frozen, 2026-09-04

```
rev 1  72287a30a59437876ae2be82b8f1f16073ad7312a8bf26b4af7a04a1ee1787ca
rev 2  cfc24978c2b3cdde8081e01e0703c23f676963a1dcfa9d21ef5f1ac62318f7e0
rev 3  cba56e7c1598755d43fb58c26211a560406d693b1bf790d4e415b0ca70a143a3
rev 4  fb2124ee45c1aaa9871067ce5441baa550425283103deb16517938755d315ada
```

Rev 3's pre-flight fired **F6**: the ideal model matched straight to the data put
alpha outside [0,1], the measured slope being 3.5x the fermionic ceiling. Two
investigations followed.

**Yang-Yang built** (`src/lieb_liniger.py`): TBA for the uniform Lieb-Liniger gas
plus the LDA trap extension. Tonks limit exact, classical trap limit 0.500284
against 0.5, gamma 18.5-6887 matching the paper's stated gamma >= 20 with nothing
tuned. It did NOT close the factor -- at gamma ~ 20 the beyond-Tonks correction
to the slope is small.

**The tube-weighting hypothesis is dead.** FigS2b weighted array vs single tube:
`<k^2>` differs by 0.5%, `n(0)` by 0.0%.

**The actual cause: `eps` is a truncated second moment with an unstated cutoff.**
Fitting `n(k) = A/k^4 + B` over `18 <= |k| a_ho <= 50` gives A = 11500.3 and a
flat pedestal B = 0.0983 on a peak-normalised n. That pedestal carries **85.4% of
INT n k^2 dk**, and `<k^2>` varies by a factor of **52** across the plotted range.
The 1.46x between our model and the measured eps is a cutoff of 11.2 versus 14.2
in units of 1/a_ho -- 1.56 against 1.98 thermal momenta, both ordinary.

Whether the SLOPE inherits this is **undeterminable from the archive**: it depends
on how the cutoff scales with N_1D, and the archive holds n(k) at one condition.
Rev 4 registers it as a declared, unquantified systematic, reframes R1 around
trend reproducibility rather than absolute agreement, adds R5 (route disagreement)
and F7 (Gate 4 may be undecidable on this dataset).

Suite: **118 passed.**
