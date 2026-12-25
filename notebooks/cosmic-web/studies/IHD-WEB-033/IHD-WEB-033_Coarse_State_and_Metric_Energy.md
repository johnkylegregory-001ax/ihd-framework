# IHD-WEB-033 — Coarse state, bath normalization and metric energy

13 December 2026, Pacific · Information Horizon Dynamics · Continuation of WEB-032

**Result.** The next connection can be calculated once a total coarse action and its bath reference are specified. Tracing out the bath determines a normalized retained state, while the ratio of total and reference partition functions determines an additional scalar normalization. That scalar and its metric dependence must be retained when deriving energy and stress. The retained-state entropy, bath-subtracted thermodynamic entropy and geometric horizon entropy are distinct quantities.

Revision 16.1 §13 already proposes a bath-induced ground-state shift. Here a finite Gaussian realization reproduces the same determinant integral and separates its energy from the bare oscillator energy. The calculation makes the state-to-thermodynamics dictionary explicit, without assigning a new physical bath, particle species or cosmological amplitude. Its metric variation supplies a precise source-matching prescription, not a completed IHD gravitational source.

There is also a geometric restriction: a local scalar action term with constant coefficient proportional to the expansion theta is a boundary term. It produces no bulk stress. A shift proportional to H cannot simply be inserted into a local action and then read as a positive cosmological floor. This conditional check preserves the earlier requirement to vary the full metric dependence.

## 1. Specify the coarse system, bath and reference together

Use hbar = k_B = c = 1 in the derivations, metric signature (−+++), and unit oscillator masses in the numerical controls. Entropies are in nats. The bath variables are unresolved coarse degrees of freedom, not an identification of microscopic constituents. Assume a frozen equilibrium reference for this calculation; an expanding nonequilibrium state requires its actual influence functional and preparation.

Take

\[
H_{\rm tot}=\frac{P^2+\Omega^2Q^2}{2}
+\sum_j\left[\frac{p_j^2}{2}
+\frac{\omega_j^2}{2}\left(x_j-\frac{g_jQ}{\omega_j^2}\right)^2\right],
\qquad
H_B=\sum_j\frac{p_j^2+\omega_j^2x_j^2}{2}.
\]

The square includes the counterterm sum_j g_j² Q²/(2 omega_j²). It keeps the specified static restoring coefficient Omega² fixed and ensures a positive finite stiffness matrix. Dropping it changes the action and the source. The choice of this counterterm is part of the declared model, not a derived IHD renormalization prescription.

Define the total and reference ensembles at the same beta and external geometry:

\[
Z_{\rm tot}=\operatorname{Tr}e^{-\beta H_{\rm tot}},\qquad
Z_B=\operatorname{Tr}_B e^{-\beta H_B},\qquad
\boxed{Z_{\rm ex}=Z_{\rm tot}/Z_B.}
\]

The retained density operator is rho_S = Tr_B(exp(−beta H_tot))/Z_tot. A useful exact representation is the Hamiltonian of mean force [1]:

\[
e^{-\beta H_{\rm mf}}
=\frac{\operatorname{Tr}_B e^{-\beta H_{\rm tot}}}{Z_B},\qquad
\rho_S=\frac{e^{-\beta H_{\rm mf}}}{Z_{\rm ex}},\qquad
F_{\rm ex}=-\frac{\ln Z_{\rm ex}}{\beta}.
\]

This definition fixes its additive scalar when the total action and reference are supplied. If only the normalized state is supplied, the identity

\[
\boxed{H_{\rm mf}=F_{\rm ex}\mathbf1-\beta^{-1}\ln\rho_S}
\]

shows what is missing: rho_S determines the normalized operator part, but not F_ex. A scalar energy addition cancels from rho_S while changing Z_ex, the free energy and potentially the metric source. WEB-027 already noted that cancellation; this study calculates the missing scalar from an explicit coupled action.

The bath subtraction is accounting, not permission to discard a physical source. If the reference bath is already included as another component, Gamma_B + Gamma_ex = Gamma_tot avoids double counting. If it is not included elsewhere, the total source must retain it.

## 2. One Gaussian integration supplies both the response kernel and its normalization

For a Euclidean frequency nu, the full kernel has blocks

\[
\mathsf K(\nu)=
\begin{pmatrix}
\nu^2+\Omega^2+\sum_jg_j^2/\omega_j^2&-g_j\\
-g_i&\delta_{ij}(\nu^2+\omega_j^2)
\end{pmatrix}.
\]

Eliminating the bath gives the Schur complement

\[
\boxed{\mathcal D(\nu)=\nu^2+\Omega^2
+\sum_j\frac{g_j^2}{\omega_j^2}
\frac{\nu^2}{\nu^2+\omega_j^2}
=\nu^2+\Omega^2+\nu\widehat\gamma(\nu).}
\]

The determinant identity det K = det K_B times D carries the normalization through the same integration. In this finite model, with the free bath as reference and the same functional measure,

\[
\Delta F\equiv F_{\rm ex}-F_S^{(0)}
=\frac1{2\beta}\sum_{n\in\mathbb Z}
\ln\frac{\mathcal D(\nu_n)}{\nu_n^2+\Omega^2},
\qquad \nu_n=2\pi n/\beta.
\]

The n = 0 summand is zero because of the counterterm. Arbitrarily replacing the determinant by one preserves the normalized response kernel but loses the free-energy contribution.

At zero temperature, restoring hbar for clarity,

\[
\boxed{\Delta E_0=\frac{\hbar}{2\pi}\int_0^\infty d\nu\,
\ln\frac{\nu^2+\Omega^2+\nu\widehat\gamma(\nu)}{\nu^2+\Omega^2},}
\]
\[
\boxed{E_0^{\rm ex}=\frac{\hbar\Omega}{2}+\Delta E_0
=\frac\hbar2\left(\sum_r\widetilde\omega_r-\sum_j\omega_j\right).}
\]

Equivalently E_0^ex = hbar/(2pi) integral dnu ln[D(nu)/nu²]. This is the form inherited in Revision 16.1 §13. The normal-mode sum and integral are checked independently below. Ford, Lewis and O'Connell explicitly distinguish the coupled-total-minus-free-bath energy from the bare oscillator expectation [2].

For a declared broad Ohmic interval, the inherited logarithmic shift is proportional to hbar gamma times its logarithmic width. The calculation does not determine that gamma, the physical number of retained modes, or its metric dependence. Revision 16.1/16.3's missing friction that would derive the closure coefficient K remains missing. A finite bath also has recurrences; it is not proof of irreversible Ohmic damping.

## 3. Derive energy and entropy without swapping objects

Differentiate the partition ratio, holding the physical model and reference fixed:

\[
U_{\rm ex}=-\partial_\beta\ln Z_{\rm ex}
=\langle H_{\rm tot}\rangle_{\rm tot}-\langle H_B\rangle_B.
\]

Because H_mf generally depends on beta, cyclicity of the trace gives

\[
\boxed{U_{\rm ex}=\left\langle H_{\rm mf}
+\beta\,\partial_\beta H_{\rm mf}\right\rangle_S.}
\]

This is not obtained by differentiating only the Boltzmann weight of a temperature-independent effective Hamiltonian. Operator derivatives are taken at fixed canonical operators, not at a beta-dependent choice of coordinates.

The retained-state entropy and thermodynamic excess entropy are

\[
S_{\rm vN}=-\operatorname{Tr}\rho_S\ln\rho_S
=\beta(\langle H_{\rm mf}\rangle-F_{\rm ex}),
\]
\[
S_{\rm ex}=\beta(U_{\rm ex}-F_{\rm ex})=S_{\rm tot}-S_B.
\]

Therefore

\[
\boxed{S_{\rm ex}=S_{\rm vN}
+\beta^2\langle\partial_\beta H_{\rm mf}\rangle_S.}
\]

These relations follow from a single specified partition ratio; the extra term is not an adjustable entropy factor. In interacting systems S_ex is a thermodynamic difference and need not be the von Neumann entropy of any independent positive density operator.

The energy decomposition is equally explicit:

\[
\boxed{U_{\rm ex}=U_{\rm bare}
+\langle H_{SB}\rangle_{\rm tot}
+\left(\langle H_B\rangle_{\rm tot}-\langle H_B\rangle_B\right).}
\]

The bath deformation and interaction energy survive coarse graining. They cannot be recovered by keeping only the retained oscillator's bare energy trace.

### Zero-temperature limit

For this finite gapped model the total and free-bath ground states are unique, so S_ex tends to zero. The reduced ground state can remain mixed through entanglement. For the coupled control with a full-rank reduced ground state, let K_0 = −ln rho_S^0. Its Gaussian low-temperature identity becomes

\[
H_{\rm mf}=E_0^{\rm ex}\mathbf1+\beta^{-1}K_0+o(\beta^{-1}).
\]

Its expectation has a term S_vN/beta, canceled in U_ex by beta times the explicit beta derivative. The same derivative cancels S_vN in S_ex. There is no contradiction between a mixed reduced state and vanishing thermodynamic excess entropy.

The effective level spacing encoded in H_mf can consequently vanish as temperature tends to zero while the real-time normal-mode frequencies stay positive. It is a parameter describing the reduced equilibrium state, not a newly discovered soft propagating mode. Inserting it as E_gap in WEB-032's fixed-Hamiltonian criterion would change the object being tested.

## 4. Exact finite control, including the pair covariance

Choose scaled parameters Omega = 1, omega_B = 2 and g = 3. These are synthetic controls, not cosmological inputs. The stiffness matrix and normal frequencies are

\[
\mathsf D=\begin{pmatrix}3.25&-3\\-3&4\end{pmatrix},
\qquad
(\widetilde\omega_-,\widetilde\omega_+)
=(0.775663164259,\;2.578438801991).
\]

The full covariance is evaluated in normal modes and transformed back before tracing out the bath. At zero temperature:

| Quantity | Computed value |
|---|---:|
| Bare retained energy U_bare | 0.614918693812 |
| Interaction expectation, including counterterm | −0.167705098312 |
| Change of bath energy relative to its free reference | +0.229837387625 |
| Sum: U_ex | 0.677050983125 |
| Coupling-induced ground shift Delta E_0 = U_ex − 1/2 | 0.177050983125 |
| Retained-state entropy S_vN | 0.314646195706 nats |
| Thermodynamic excess entropy S_ex | 0 nats |

The two independent energy calculations agree to floating-point precision. The entropy distinction is present before any horizon assignment or gravitational fit.

For this one-mode retained example, in the bare oscillator basis,

\[
\mathsf N=\frac{\Omega\langle Q^2\rangle+\langle P^2\rangle/\Omega}{2}
=0.614918693812,
\qquad
\mathsf M=\frac{\Omega\langle Q^2\rangle-\langle P^2\rangle/\Omega}{2}
=-0.167705098312.
\]

The symplectic eigenvalue controlling entropy is

\[
\nu_S=\sqrt{\mathsf N^2-|\mathsf M|^2}
=\sqrt{\langle Q^2\rangle\langle P^2\rangle}
=0.591607978310.
\]

Thus the energy weight N and the entropy's symplectic weight nu_S are distinct even in this simple example. For multiple retained modes N and M remain full matrices, and entropy uses the symplectic eigenvalues of the full covariance. A diagonal occupation replacement would discard information relevant here.

![Bare and excess energies from one action](01_energy_dictionary.png)

![Retained-state and thermodynamic entropies](02_entropy_dictionary.png)

WEB-032 remains valid for S_vN and the bare positive oscillator Hamiltonian; its inequality is checked in every finite-temperature control. This study does not repair the excluded simultaneous identification of full horizon entropy and floor energy. It establishes why a bath-excess energy/entropy pair is a different proposed dictionary that must be tested on its own terms.

## 5. Vary the same normalization to obtain the source

For a parameter lambda describing a specified static external deformation,

\[
\boxed{\partial_\lambda F_{\rm ex}
=\langle\partial_\lambda H_{\rm tot}\rangle_{\rm tot}
-\langle\partial_\lambda H_B\rangle_B.}
\]

All explicit vertices, the counterterm and the reference variation enter. The second derivative includes both their second variation and the change of state. In quantum equilibrium, its covariance term is the canonical/BKM covariance, not an arbitrary symmetrized covariance or an isolated retarded limit. WEB-031's stationary-weight distinction remains active.

The same statement for the Gaussian determinant is

\[
\delta\Gamma_{E,\rm ex}
=\frac12\operatorname{Tr}(\mathsf K^{-1}\delta\mathsf K)
-\frac12\operatorname{Tr}(\mathsf K_B^{-1}\delta\mathsf K_B)
+\delta\Gamma_{E,\rm local},
\]
\[
\delta_2\delta_1\Gamma_{E,\rm ex}
=\frac12\operatorname{Tr}\left[
\mathsf K^{-1}\delta_2\delta_1\mathsf K
-\mathsf K^{-1}\delta_2\mathsf K\,\mathsf K^{-1}\delta_1\mathsf K\right]
-\{\text{same reference terms}\}+\delta_2\delta_1\Gamma_{E,\rm local}.
\]

Here Gamma_E = −ln Z in the chosen units. The explicit oscillator counterterm is already inside K; Gamma_E,local denotes any remaining specified local/reference contribution, not a second copy of that counterterm. A metric-dependent measure and local terms must be defined in the same regularization. In the finite fixed canonical measure used here there is no unrecorded measure factor.

An exact sign control illustrates the importance of the full vertex. Varying g in the ground-state example gives

\[
\frac{\partial F_{\rm ex}}{\partial g}
=-\langle Qx\rangle+\frac{g}{\omega_B^2}\langle Q^2\rangle
=-0.223606797750+0.335410196625
=+0.111803398875.
\]

Keeping only the bilinear interaction would even give the wrong sign. This g variation is a source-control calculation, not a gravitational observable; its use as a metric vertex requires the missing functions g_j[g], omega_j[g], the clock/lapse dependence, volume measure and reference.

For a declared covariant Lorentzian effective action, the physical stress convention is

\[
T_{\mu\nu}^{\rm ex}
=-\frac{2}{\sqrt{-g}}\frac{\delta\Gamma_{\rm ex}}{\delta g^{\mu\nu}}.
\]

For causal evolution it is the physical variation of the closed-time-path functional, with the actual state and boundary conditions, that is needed. An equilibrium Euclidean free-energy derivative alone is not the cosmological retarded response. Conservation also requires the clock/bath equations and any energy exchange terms, as in WEB-017/027–030.

## 6. A geometric restriction on a shift proportional to H

Revision 16.1's candidate shift contains a damping rate. Whether that rate is a material bath parameter or a function of the expansion matters when taking a metric derivative. The following is a **conditional local-action test**, not a derivation of the native bath's covariant completion.

Let u be the normalized coarse clock flow, theta = divergence(u), and H = theta/3 on a homogeneous background. Suppose a local term is proposed as

\[
\Gamma_A=-\int d^4x\sqrt{-g}\,A H
=-\frac A3\int d^4x\sqrt{-g}\,\nabla_\mu u^\mu,
\quad A=\text{constant}.
\]

This is a boundary integral. With the boundary variation fixed, it has no bulk stress. An independent homogeneous calculation with lapse n gives

\[
L_A=-na^3A\frac{\dot a}{na}
=-Aa^2\dot a=-\frac A3\frac{d(a^3)}{dt}.
\]

Both the lapse source and the bulk Euler–Lagrange scale variation vanish exactly. Identifying a positive number AH with density before varying this action would therefore be incorrect.

If A depends on a dynamical clock or bath state, integration by parts leaves a term proportional to u^mu partial_mu A. It has its own stress and state equations; it is no longer the constant-coefficient boundary case. H_gamma, the rate inferred from photon energy density, must not be silently equated with the geometrical H. A nonlocal dissipative influence functional also cannot be replaced by this local ansatz without a controlled reduction.

By comparison, a genuine constant local volume coefficient gives

\[
\Gamma_C=-\int d^4x\sqrt{-g}\,\epsilon_C,
\qquad T_{\mu\nu}^{C}=-\epsilon_Cg_{\mu\nu},
\qquad \rho_C=\epsilon_C,\quad p_C=-\epsilon_C.
\]

This derives the tensor form conditional on that term. It does not derive its coefficient from a covariance, a damping rate or a horizon count. The running WEB-027 background still needs its clock kinetic/potential completion; a constant term cannot reproduce its nonzero enthalpy. Neither a constant volume term nor a constant-coefficient linear-expansion boundary term supplies the missing fixed-expansion compression coefficient C_2.

More generally, a ground-state shift alone does not determine pressure. For fixed model parameters and a fixed number of independent copies, a volume-independent energy has p = −partial_V F = 0. A local constant energy density gives U proportional to V and p = −rho. The physical metric and mode-measure dependence must select the appropriate source; lack of thermal excitations does not select it.

## 7. Locate the horizon entropy in the action

At stationary Einstein–Hilbert order, the geometric entropy is determined by the curvature dependence of the gravitational action [3]. For the local scalar Lagrangian M² R/2 − epsilon_C with constant M² = 1/(8pi G), its Wald contraction gives

\[
\mathcal I_{\rm grav}=2\pi M^2 A=\frac{A}{4G}
\]

in these units. Restoring constants yields A/(4 ell_P²). The constant volume term has zero explicit curvature derivative and hence no separate local Wald-entropy contribution at fixed geometry. It can still alter the solution and therefore the horizon area. This distinguishes a direct entropy term from a change of the geometry on which the entropy is evaluated.

Consequently the inherited horizon area law does not identify either S_vN or S_ex with the entire horizon entropy. Adding quantum contributions requires a common reference and renormalization; area information and retained-state entropy cannot be counted twice. No boundary-to-bulk state count or identification of the IHD decoherence fraction is established by the finite bath example.

The three operations now have explicit definitions:

| Quantity | Required input and operation |
|---|---|
| Retained state and its entropy | Partial trace of the total state; symplectic covariance for the Gaussian control |
| Excess thermodynamic energy and entropy | Derivatives of ln(Z_total/Z_B), including explicit beta dependence of H_mf |
| Metric energy, momentum, pressure and contacts | First and second metric variations of the same referenced effective action |
| Geometric horizon entropy | Stationary horizon entropy functional of that action, with a consistent quantum reference if included |

## 8. Verification, scope and next finite input

The [executed notebook](IHD-WEB-033_Executed.ipynb) captures actual CPython outputs from the supplied [code](coarse_bath_dictionary.py). The controls are:

- Nine symbolic identities: Schur determinant, static counterterm, positive stiffness determinant, two-mode frequency sum, linear-expansion boundary identity and its two bulk variations, and constant-volume density/pressure.
- Twenty-five finite-temperature cases testing both mean-force identities and the unchanged WEB-032 bare-state bound. Maximum energy-identity residual is 3.95e-12; maximum entropy-identity residual is 2.55e-11.
- Twenty-four seeded finite baths with one to three bath modes. The ground-shift integral and normal-mode sum agree within 1.28e-15; Schur log determinants agree within 3.56e-15.
- Six finite-temperature determinant sums at cutoffs 128 and 256, with explicitly included n^-2 and n^-4 analytic tails. They agree with normal-mode free energies within 1.73e-12.
- Twelve first/second source-variation controls including the counterterm/contact. The maximum first-variation error is 1.79e-12 and the second-variation finite-difference error is 2.55e-10.

All energy decompositions retain the full system–bath covariance. The finite-bath sums converge because their model is finite. These checks do not close the continuum IHD ultraviolet gate or justify a new cosmological equilibrium assumption. No observed abundance, Hubble calibration, old-band pivot or target fraction enters.

**Completed at this scope:** an exact coarse state / excess thermodynamics / action-variation dictionary, its connection to the inherited ground-shift integral, and the geometric boundary restriction on a linear expansion term.

**Still needed for physical IHD normalization:** the metric-dependent bath kernel and reference, its physical mode measure, and the coupling that determines the floor-mode friction. These must be specified before the determinant can predict an absolute source. The next finite calculation is its lapse/clock variation with those dependencies retained; only then can it be matched to the WEB-030 compression projection. The stationary free-energy calculation alone does not select that coefficient or a lensing amplitude.

## Sources and reproduction

Internal source commit: 0d08863ca5b8fad23632c6a6c4b126dff901c22c. Git blob hashes and read locations are in [provenance.json](provenance.json).

- Revision 16.1, §§10 and 13: horizon count, ground-state-shift integral, finite Ohmic band, and still-undetermined friction/closure coefficient. The accepted 16.3 status remains governed by [CURRENT_STATUS](../../../../corpus/CURRENT_STATUS.md).
- [WEB-017](../IHD-WEB-017/IHD-WEB-017_Coarse_Grained_Closure.md), §§3 and 6: reconstruction of omitted covariances, contacts and full metric variation.
- [WEB-027](../IHD-WEB-027/IHD-WEB-027_Coarse_Action_and_Metric_Response.md), §§2–6: covariant clock reconstruction, reference contribution and open compression coefficient.
- [WEB-030](../IHD-WEB-030/IHD-WEB-030_Compression_Response.md): fixed-expansion compression projection and non-identifiability.
- [WEB-031](../IHD-WEB-031/IHD-WEB-031_Spectral_Normalization.md): covariance normalization, isothermal/retarded distinction and stationary spectral weight.
- [WEB-032](../IHD-WEB-032/IHD-WEB-032_Horizon_Normalization.md): conditional horizon/oscillator entropy–energy bound.

[1] S. Hilt, B. Thomas and E. Lutz, *Hamiltonian of mean force for damped quantum systems*, Physical Review E **84**, 031110 (2011), [arXiv:1106.1775](https://arxiv.org/abs/1106.1775), §§II–III. The mean-force definition and oscillator-bath setup are established statistical mechanics, not a new IHD microscopic theory.

[2] G. W. Ford, J. T. Lewis and R. F. O'Connell, *Quantum Oscillator in a Blackbody Radiation Field. II. Direct Calculation of the Energy Using the Fluctuation-Dissipation Theorem*, Annals of Physics **185**, 270–283 (1988), [doi:10.1016/0003-4916(88)90047-4](https://doi.org/10.1016/0003-4916(88)90047-4), §§I and III. This primary calculation explicitly subtracts the free bath and separates the bare oscillator's contribution.

[3] R. M. Wald, *Black Hole Entropy is Noether Charge*, Physical Review D **48**, R3427–R3431 (1993), [arXiv:gr-qc/9307038](https://arxiv.org/abs/gr-qc/9307038). Used for the stationary local geometric entropy distinction, not as a count of IHD oscillator states.

Reproduce from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python analysis/web/studies/IHD-WEB-033/build_notebook.py
```

The builder executes the displayed cells sequentially in CPython, captures real stdout, embeds both figures as Markdown attachments and writes an integrity manifest. It does not claim execution by a Jupyter kernel. Package versions are recorded in environment.json. Prepared with OpenAI Codex assistance; accepted revision sources and the earlier archive are preserved.
