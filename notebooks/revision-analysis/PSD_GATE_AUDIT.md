# Microscopic derivation and PSD gate audit

Working analysis, 16 October 2026. This is a mathematical audit of the accepted [Revision 16](../../framework/cosmology/rev16/IHD_Revision_16_Horizon_Film_Stack_and_Predeclared_Tests.pdf) and [Revision 16.1](../../framework/cosmology/rev16/IHD_Revision_16_1_Microscopic_Spectrum_Open_Item_Closure_and_Energy_Floor_Closure.pdf) against the earlier [PSD-1 to PSD-8 acceptance gate](../../framework/cosmology/rev14/IHD_Revision_14_9_TB1_Channel_PSD_Identifiability_and_F10_Predeclaration.pdf) and the [floor normalization rule](../../framework/cosmology/rev15/IHD_Revision_15_4_Open_Item_Closure_and_PSD_Gate_Freeze.pdf). It is not a new accepted revision or a proposed numerical PSD. Calculations below are reproducible with [`psd_gate_audit.py`](psd_gate_audit.py).

## 1. The two missing couplings

Rev16.1 §4 gives the horizon film self-energy and dissipative spectrum, in its conventions,

```text
Pi_j(nu; r*) = -i nu y_j delta(r* + d_j),
J_j(nu) = -2 Im Pi_j = 2 y_j nu,       y_j = y0 2^(-j).
```

Here `j=0` labels the outermost film.

Consequently the low-frequency slope of the outer film is **exactly**

```text
y0 = lim_(nu -> 0+) J_0(nu)/(2 nu).
```

That identity states what a microscopic calculation must produce; it is not a value for `y0`. The transformation `J_j -> a J_j`, `y0 -> a y0` for any `a > 0` preserves the Ohmic form, halving rule, film positions, passivity, thermal occupation factor and fluctuation-dissipation relation. Noise power scales by `a` along with absorption. Neither temperature nor the area law selects `a`. This is an identifiability obstruction within the adopted model, not a claim that no extended microscopic theory could fix the strength.

Under Rev16.1 §§12–13's **proposed identification** of the floor quantum with the leading logarithmic bath-induced shift, `E*0 = hbar gamma L_cross/(2 pi)`. Its one-bit-crossing closure gives `E*0 = (3/2) K L_cross hbar H_gamma,cross`. Equating the proposed forms cancels the bandwidth:

```text
K = gamma/(3 pi H_gamma,cross).
```

An Ohmic shape and a fixed bandwidth leave the coefficient `gamma` free. `K = 1.396 +/- 0.007` implies `gamma/H_gamma,cross = 13.157 +/- 0.066`, or `4.386 +/- 0.022` times `3 H_gamma,cross`; these numbers invert the fitted closure rather than deriving friction. The bath-only choice `gamma = 3 H_gamma,cross` gives `K = 1/pi`. At fixed `H_gamma,cross` and `L_cross`, `epsilon_I` scales as `gamma^2`, so the fitted `K` uncertainty alone corresponds to about 1.0% in `epsilon_I`, above the 0.33% target. This conditional sensitivity is not a full cosmological error propagation. Rev16.1 D16.1-12 leaves even the existence of a cosmological film stack open, so there is no stated equation equating this `gamma` with the horizon-film `y0`.

The [Jewel current-to-interaction closure, Rev4](../../framework/jewel-statistics/closure-notes/IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf) gives a separate exact relation `lambda = D'(0)/g0` after a physical accessibility sector is selected. Its `D'(0)` requires the chosen state and effect response. No accepted equation maps that sector-specific response to either `J_0` or the floor bath. Substituting a Jewel amplitude for `y0` or `gamma` would introduce a new bridge assumption.

## 2. Positive stationary floor spectra are not unique

The floor gate uses the **unprojected** energy trace `epsilon_I = integral dnu/(2 pi) Tr[E_A S_I(nu)]` (Rev15.4 §11). In a positive one-channel subcase let `E_A(u,N)>0`, choose any normalized nonnegative `p(u)` on the declared finite log support and any normalized nonnegative even frequency profile `g(nu)`, and set

```text
S_I(nu,u,N) = epsilon * p(u) * g(nu) / E_A(u,N),
integral p(u) du = 1,        integral g(nu) dnu/(2 pi) = 1.
```

Its energy trace is `epsilon`, its spectrum is positive, and its energy density is `e(u,N) = E_A integral S_I dnu/(2 pi) = epsilon p(u)`. For fixed `epsilon` and `p`, `partial_N e = 0` and `J_E = 0` satisfy the Rev15.4 continuity equation with zero boundary flux, even when `E_A` varies. This is only a counterexample to uniqueness: `epsilon` was inserted by hand, so it **fails PSD-3's independent-normalization requirement** and supplies no microscopic dynamics.

At fixed `epsilon`, the shape moment from Rev10.1 and Rev16.1 is

```text
M_Z = integral p(u) sech(2u) du.
```

Changing `p` changes `M_Z` while leaving positivity, the energy trace, and this stationary construction intact. Conversely scaling `epsilon` changes the floor while leaving `M_Z` intact. Thus a measured or assumed floor and a declared transport equation do not determine the microscopic shape, and a shape does not determine the floor.

Rev16.1's phrase “under about two bits wide” comes from its number-flat top-hat example at the stress-test value `M_Z = 0.8`; it is **not a support-width theorem for arbitrary spectra**. For a general energy-weighted `p`, let `f_out` be its mass outside `|u| < ln 2` (a two-bit-wide central interval). Since `sech(2u) <= 8/17` there and `sech(2u) <= 1` inside,

```text
M_Z <= 1 - (9/17) f_out.
```

If `M_Z >= 0.8`, this gives `f_out <= 17/45 = 0.3778`: at least 62.2% of the **energy weight** lies inside that central interval. It does not forbid a tail across the full support. For example, about 80% of the weight at `u=0` and 20% near `|u|=L_log/2` gives `M_Z=0.8` while occupying the entire band. Narrow smooth peaks approximate the example without delta functions. PSD-4 itself requires only finite moments and `0 < M_Z <= 1`; the 0.8 stress test is an additional modeling target.

## 3. The mismatch amplitude remains independent

Rev14.9 §3 defines the cosmological mismatch PSD by `S_Phi = d^dagger S_us d`, `d=(1,-1)`, while Rev15.4 §11.3 warns that this projected two-channel spectrum is not the unprojected floor spectrum. Even if a microscopic bridge later fixed both equal auto-powers to some nonnegative even `F(nu,u)`, the following covariance family is positive semidefinite for every `-1 <= c <= 1`:

```text
S_us = F * [[1,c],[c,1]],
eigenvalues = F(1+c), F(1-c),
S_Phi = 2 F(1-c).
```

The same auto-power and trace allow `S_Phi` from zero (`c=1`) to `4F` (`c=-1`). Positivity and an energy normalization therefore do not fix the physical mismatch variance or the response amplitude. The cross-channel coherence and the initial phase-space covariance must be supplied by the physical channel model, not inferred from the floor scalar.

## 4. PSD-1 through PSD-8 status

| Gate | What Revisions 16 and 16.1 provide | Missing for acceptance |
|---|---|---|
| PSD-1 channel | Rev14.9 names `c_cos`; Rev16.1 defines a separate horizon-film channel. | A microscopic cosmological state/effect pair, basis, units, Fourier convention and coarse-graining map tying its operator to `S_I` and `S_us`. |
| PSD-2 positivity | The adopted films are passive; positive illustrative spectra can be constructed. | A derived Hermitian `S_us(omega,q)` with checked conjugation and nonnegative eigenvalues over its support. |
| PSD-3 normalization | Rev16.1 §10 gives exact *conditional* floor identities once `H_epsilon` is supplied; CL-epsilon fits a candidate `K`. | An independently derived unprojected `S_I` whose integral predicts `epsilon_I` without observational calibration. |
| PSD-4 inertia | The moment formula and conditional concentration constraint are known. | The actual `p(u)` or `S_I` and finite `I_+`, `I_-` evaluated from it. |
| PSD-5 transport | The continuity equation and zero-net-flux requirement are declared. | A microscopic current/constitutive law and boundary behavior that maintain the stationary floor. |
| PSD-6 amplitude | Rev14.9 gives the projection and transfer formulas. | The physical `S_us`, cross-channel coherence, initial covariance and propagated uncertainty for `S_Phi` and `sigma_Phi,E`. |
| PSD-7 provenance | Revisions and data dates are recorded; Rev16.1 calls the current closure post hoc. | A frozen microscopic construction before any data used to claim prospective discrimination. |
| PSD-8 convergence | The film solver has numerical checks. | Frequency/support cutoff, grid and tail convergence and an error envelope for the *cosmological PSD integral*. |

**Result:** the full PSD gate remains open. The horizon Ohmic spectrum closes a response-shape question, not the independent cosmological spectrum or its amplitude. Existing observations cannot turn a post hoc normalization into a derivation.

## 5. Exact input needed to proceed

A candidate microscopic closure must state the `c_cos` Hilbert-space operators and state, derive the unprojected correlator `S_I` and the two-channel correlator `S_us` from that same construction, and calculate the film and floor dissipative slopes if it claims to link them. Those calculations would make `y0`, `gamma`, `epsilon_I`, `M_Z`, `J_E` and `S_Phi` outputs rather than inserted parameters. Only then can the numerical PSD-1–PSD-8 checks and the 0.33% floor-uncertainty target in Rev15.4 be evaluated.

For the general bath point, the independent-oscillator Hamiltonian and its freely specified Ohmic friction coefficient are explicit in [Ford and O'Connell (2007), §§II–III](https://www.phys.lsu.edu/faculty/oconnell/PDFfiles/303.%20Quantum%20Thermodynamic%20functions%20for%20an%20oscillator%20coupled%20to%20a%20heat%20bath.pdf). This supplies a standard comparison, not an IHD microscopic coupling.
