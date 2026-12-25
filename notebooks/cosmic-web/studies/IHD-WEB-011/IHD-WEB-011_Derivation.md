# IHD-WEB-011 — State normalization and energy-exchange audit

Information Horizon Dynamics · Continuation of WEB-010 · 11 December 2026 (UTC)

**Decision:** the inspected IHD definitions do not yet select a normalized physical state or a complete spatial stress tensor. We do not introduce another fitted fluid or repeat the already completed homogeneous metric variation. Instead, this study tests two concrete routes present in the original definitions: whether the running energy scale closes its own normalization, and whether one-way accessibility leakage preserves the energy floor without an exchange term. The first route retains a free state amplitude; the second requires an energy budget in the tested realization. These are conditional constraints on candidate completions, not an exclusion of IHD or an observational result.

## 1. What the saved framework actually specifies

The authoritative starting point is the Norm Energy Trace Product,

\[
\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),\qquad
\widehat E_A=E_*\sqrt{\widehat A},\qquad
\widehat N_I=\frac1{2\pi}\int\widehat S_I(\omega)d\omega.
\]

Rev9.1 pp. 6–9 defines the density normalization and quadratic spectral construction; Rev15.4 pp. 3–5 retains the trace as the primitive source and explicitly leaves its independent microscopic value open. The PSD integral is a representation, not an extra equation that determines its amplitude. Positivity of the PSD alone likewise does not select a state.

The native spectral coordinate is internal. Rev9.1 pp. 10–11 explicitly withdraws a general identification with ordinary photon momentum and fixes global support in

\[
u=\ln(q/q_*),\qquad -L_{\log}/2\le u\le L_{\log}/2.
\]

Physical spatial transport cannot be inferred merely by writing q/a in a spectral formula. The density measure per du is an additional physical input.

The source archive also already contains:

* A declared homogeneous lapse action and its metric-derived density and pressure (MEM-003 through MEM-005).
* A canonical trial state that failed identification with the stationary floor.
* A conditional conserved occupation-fluid action, stress, and compression derivative (WEB-006).
* An obstruction to treating the frozen inverse spectrum as a cold conserved occupation gas (WEB-007).
* Open spatial-map, state-normalization, and finite-wavenumber metric-vertex requirements (Observable Registry v11, §§18–22).

These results are preserved. Repeating their algebra would not provide the missing physical identification. In particular, the conditional fluid result

\[
p=n\mathcal E'(n)-\mathcal E(n),\qquad
c_s^2/c^2=n\mathcal E''/\mathcal E'
\]

requires a justified transported current and constitutive path; neither follows from the trace alone. The general fluid effective-action framework is standard [5].

## 2. Can the running scale fix the floor amplitude?

Use the retained branch identities from Rev15.4,

\[
E_*^2=4\hbar^2(H^2+K\epsilon_I),\qquad
K=\frac{8\pi G}{3c^2},
\]

and the native spectrum from Rev9.1,

\[
A(u)=2r\cosh(2u),\qquad r=\hbar H/E_*.
\]

For H>0, the mode energy is therefore

\[
\boxed{E_A(u)=2\hbar H^{1/2}(H^2+K\epsilon_I)^{1/4}
\sqrt{\cosh(2u)}}.
\]

This equation uses the existing running-scale relation; it does not derive that relation from a nonlinear action. Consider an algebraic family at fixed H, with a supplied nonnegative physical density profile n(u) per unit du and fixed support in u. Holding this profile fixed while solving the trace is an explicit conditional state convention, not a newly established transport law. Finite integrated energy is required.

Define dimensionless quantities

\[
s=K\epsilon_I/H^2,\qquad
\nu=\frac{2K\hbar}{H}\int n(u)\sqrt{\cosh(2u)}\,du.
\]

Here n has units m⁻³ per dimensionless u; Kε has units s⁻²; ν and s are dimensionless. The complete trace equation reduces to

\[
\boxed{s=\nu(1+s)^{1/4}},\qquad
s^4=\nu^4(1+s).
\]

No calibrated H0, Ωm, ΩI, target deficit, or fitted α enters the numerical examples.

For every supplied ν>0 there is exactly one positive s. Indeed, \(s/(1+s)^{1/4}\) increases continuously from zero to infinity. The small- and large-normalization limits are

\[
s\sim\nu\quad(\nu\ll1),\qquad
s\sim\nu^{4/3}\quad(\nu\gg1).
\]

For n=λn0, ν=λν0. Implicit differentiation gives

\[
R\equiv\left.\frac{\partial\operatorname{Tr}(E_AN_I)}{\partial\epsilon_I}\right|_{H,n}
=\frac{s}{4(1+s)},
\]

\[
\boxed{\frac{d\ln\epsilon_I}{d\ln\lambda}
=\frac1{1-R}=\frac{4(1+s)}{4+3s}},\qquad
1<\frac{d\ln\epsilon_I}{d\ln\lambda}<\frac43.
\]

**Interpretation:** this feedback computes a density given an independently supplied state amplitude. It does not select that amplitude. The bound concerns local fractional sensitivity in this algebraic family. It is not an upper bound of 4/3 on absolute energy, a causal susceptibility, a stability theorem, or a universal bound on IHD amplification. It must not be used to compare unrelated mechanisms directly with WEB-010's anomaly normalization gap.

The zero-profile limit gives zero trace in this algebraic model. It is not an assertion that a physical quantum vacuum has zero fluctuations: a vacuum state, physical mode measure, operator ordering, and renormalization prescription would first have to determine its nonzero or subtracted N_I.

### Coordinate-control calculation

If one instead holds the q cells and their density weights fixed, set x=E_u/(ℏH). The equation becomes

\[
s=\sum_i\nu_i\sqrt{x_i^2+4(1+s)/x_i^2},\quad
\nu_i=K\hbar n_i/H.
\]

Its logarithmic fixed-state feedback is an energy-weighted average of

\[
r_i=\frac{2s}{x_i^4+4(1+s)}<\frac12.
\]

Thus its local normalization elasticity lies between 1 and 2. This is a coordinate/state-path control, not the native fixed-u global support prescription and not a physical particle interpretation. Different held-fixed state conventions produce different derivatives; the state map must be specified before a derivative becomes a physical response.

## 3. What stationarity asks of the state

The native energy's fixed-ε geometric derivative is

\[
B_H=\left.\frac{\partial\ln E_A}{\partial\ln H}\right|_{\epsilon,u}
=\frac{2+s}{2(1+s)}.
\]

If the same algebraic relation is additionally promoted along a differentiable time-dependent family with fixed u support, then

\[
\boxed{(1-R)\dot\epsilon_I=
\epsilon_I B_H\frac{\dot H}{H}+\int E_A\partial_t n(u,t)\,du}.
\]

The profile n includes the physical-volume normalization; its derivative must include dilution, any changing measure, state transport, and sources. Additional moving-boundary contributions must be restored if this support convention is changed. Promoting the branch relation to time-dependent state evolution is an extra assumption, not a derivation of a covariant field equation.

For a stationary floor this equation requires

\[
\int E_A\partial_t n\,du=-\epsilon_I B_H\dot H/H.
\]

This is one energy-moment constraint on the state law, not that law itself. An arbitrarily chosen n(t) that enforces it would reproduce the floor by construction. Nor is it equivalent to conservation of an occupation number in physical space.

## 4. Test the existing one-way accessibility mechanism

Rev9.1 defines the accessible band by A≤Ac. Since E_A=E*√A with E*>0, this is also a low-energy spectral band. Let P select that band and Q=1−P. Its sufficient one-way-loss realization uses Lindblad operators Lα=QLαP.

For a trace-one state matrix σ, fixed P, and a Hamiltonian commuting with P, the dissipator gives

\[
\dot f=\operatorname{Tr}[P\mathcal D(\sigma)]
=-\sum_\alpha\operatorname{Tr}(\sigma L_\alpha^\dagger L_\alpha)\le0,
\qquad f=\operatorname{Tr}(P\sigma).
\]

This is accessibility loss, not an energy-conservation identity. To test a particular occupation realization, assume N_I=n_tot σ at fixed physical n_tot and fixed E_A. This identification is conditional; the saved framework does not establish it for the actual variance-density operator.

For energy-resolved jumps

\[
L_{ji}=\sqrt{\gamma_{ji}}|j\rangle\langle i|,
\quad i\in P,\ j\in Q,\quad E_j>E_i,
\]

the energy moment is

\[
\boxed{\dot\epsilon_{\rm leak}=
n_{\rm tot}\sum_{ji}\gamma_{ji}\sigma_{ii}(E_j-E_i)\ge0}.
\]

For nonzero jumps out of occupied modes it is strictly positive. Each term has units J m⁻³ s⁻¹ when γ is in s⁻¹. With a strictly positive minimum transition gap, \(\dot\epsilon_{\rm leak}\ge n_{\rm tot}\Delta E_{\min}(-\dot f)\). A continuum touching the band edge need not have a positive minimum gap; the resolved transition formula still applies where defined.

The state dynamics preserves probability while raising the energy of this tested sector. A stationary floor on a frozen background therefore needs compensating energy removal, reverse or other transitions, or a different state identification. In an expanding background geometric work may participate; it must be evaluated, not presumed absent or sufficient. An open-system reservoir must carry the opposite energy-momentum exchange. No energy creation from information loss is inferred.

### General jumps and the scope of the sign claim

For arbitrary coherent L=QLP, the energy rate need not be positive in every coherent state; we do not assert that stronger claim. Nevertheless, exact energy conservation for every state is impossible for a nonzero one-way generator connecting strictly ordered bands at fixed E. Test σ=P/dP, which commutes with E:

\[
\operatorname{Tr}[E\mathcal D(P/d_P)]
=\frac1{d_P}\sum_{ij\alpha}|(L_\alpha)_{ji}|^2(E_j-E_i)>0.
\]

A Hamiltonian commutator contributes zero energy rate in this particular initial state because [σ,E]=0, so it cannot cancel this universal-conservation counterexample. This statement assumes finite sums or convergent traces. It does not rule out an energy-balanced evolution for a specially prepared state or a larger coupled system.

### Numerical control

The illustrative energies are (1,1.6,3,5), with P selecting the first two states, initial populations (0.6,0.4,0,0), and rates 0.7 for 1→3 and 0.4 for 2→4. The initial energy is 1.24 and its initial rate is 1.384 in declared arbitrary units. Direct density-matrix integration agrees with analytic populations. Accessibility falls while the energy rises. These are test inputs, not measured cosmological quantities or physical IHD jump rates.

## 5. Consequence for the metric-stress derivation

The native source definition, a chosen background, and stationarity do not supply all independent variables needed to vary a complete action. The remaining input is concrete:

1. Specify the physical N_I state and mode-density measure independently of the desired gravitational deficit, including any quantum subtraction/renormalization rule.
2. Specify its evolution and the energy-momentum exchange with geometry or another sector. If the one-way construction is used, its energy moment must pass the budget test above.
3. Supply the spatially covariant coupling and vary all independent fields before imposing their equations. That determines density, momentum, pressure, anisotropic stress, and the conserved metric response together.

For any exchanging realization, the required structure is

\[
\nabla_\mu T_I^{\mu\nu}=Q^\nu,\qquad
\nabla_\mu T_{\rm rest}^{\mu\nu}=-Q^\nu.
\]

The quantity Qν must follow from that coupling. Defining it backwards from the desired density is a target reconstruction, not a prediction. Merely setting an effective action equal to minus the energy trace does not establish its validity, especially when the trace depends on the clock, metric derivatives, state, measure, or history.

**Stop condition reached:** neither inspected route independently fixes the physical state. No extra normalization constant is fitted, and no new growth/lensing curve is produced. This is a completed audit with a bounded conclusion, not a completed IHD constitutive theory. The next substantive input is an independently justified state-and-exchange model; further manipulation of the same trace cannot manufacture it.

## 6. Verification and provenance

The runnable script and executed notebook perform **20 checks**: symbolic native energy and derivatives, algebraic root residuals and limits, independent logarithmic fixed-point iteration, finite-difference normalization sensitivities, the alternate fixed-q control, one-way support and probability conservation, the energy-moment identity, density-matrix evolution versus exact populations, positivity, and general QLP universal-conservation counterexamples. The native and fixed-q numerical derivative discrepancies are approximately 3.0×10⁻¹⁰ and 5.4×10⁻¹¹. No observational fit is performed. Prior revisions and frozen calibration constants are unchanged.

The source snapshots are bounded excerpts, not full revisions. Their IDs, retrieved metadata, and page/line ranges are retained in the bundle. No citation to a remembered source substitutes for these reads.

1. [IHD Revision 9.1](https://chatgpt.com/library?file_id=libfile_74bb7f46b7788191abdad40a84532b9d&account_id=personal), pp. 6–11 and 19–20: trace, native support, threshold, stationarity, and leakage construction.
2. [IHD Revision 15.4](https://chatgpt.com/library?file_id=libfile_5989e8cde1d88191969e85c635a61cf5&account_id=personal), pp. 3–5: primitive trace, running-scale relation, independent-normalization requirement.
3. [Observable Registry v11](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), lines 595–757: completed conditional stress work, failed floor dictionary, and open spatial/state gates.
4. [IHD-WEB-006](https://chatgpt.com/library?file_id=libfile_ec9559155a9c8191a4f70e8e6e9ceb73&account_id=personal): conditional fluid action and trace derivatives. WEB-007 and WEB-010 are retained local antecedents; the former is checked directly for its spectral/source distinction.
5. G. Ballesteros and B. Bellazzini, [Effective perfect fluids in cosmology](https://arxiv.org/abs/1210.1561), JCAP 04 (2013) 001: standard symmetry-based fluid effective action; not evidence that the IHD state has those symmetries.
