# IHD-WEB-017 — Coarse-grained covariance, memory, and gravitational response

11 December 2026 (Pacific) · Information Horizon Dynamics

**Question.** Starting from zero-mean coarse-grained information fluctuations, derive (1) their energy normalization, (2) the closure obtained by eliminating unresolved correlations, and (3) the interface to gravitational growth and lensing. No conserved particle population is assumed.

**Result.** A positive canonical covariance admits an explicit energy-equivalent variance-density operator. Eliminating unresolved covariance components produces a calculable retarded memory kernel and an initial-condition term, rather than an arbitrary relaxation rate. In the stationary quadratic diagnostic, single-mode stiffness response oscillates at twice the mode frequency. A cross-mode covariance has both sum- and difference-frequency response; the latter is weighted by the difference of stationary action weights. It vanishes for equal weights, including canonical vacuum weights, but can survive for a nonuniform zero-mean state. This identifies a candidate slow response and a testable state requirement. It does not establish its gravitational strength, cold pressure, or native spatial vertex. The full native finite-wavenumber metric response remains underdetermined by the supplied homogeneous action.

## 1. Preserve the coarse-grained meaning of the state

The starting point in Rev9.1, PDF pages 6–8, is zero-mean stochastic information fluctuation, a density-normalized PSD integral, and the energy trace

\[
\langle\eta_I\rangle=0,\qquad
\widehat N_I=\frac1{2\pi}\int\widehat S_I(\omega)d\omega,
\qquad \epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I).
\]

Here a coarse-grained covariance retains the second moments of the underlying fluctuations. It is not generally the square of an averaged field: \(\overline{\eta^2}\ne\bar\eta^2\). Removing unresolved fields from the list of state variables does not justify discarding their energy, conditional covariance, or influence on the retained state.

The supplied quadratic action defines, for independent real modes,

\[
\mathcal H=\tfrac12(P^TP+Q^T\Omega^2 Q),\qquad
\Omega=\frac{E_*}{\hbar}\sqrt A>0,
\]

with Q=ℏχ and P=π/ℏ for the Rev9.1 action. In its native FLRW basis,

\[
A_q=\left(\frac{\hbar c q}{aE_*}\right)^2+
\left(\frac{aH}{cq}\right)^2.
\]

This is a conditional effective quadratic Hamiltonian. Its finite-mode construction can be investigated without a microscopic constituent model. Identifying its internal labels with causal physical spatial transport is a separate action-level requirement; the failed stand-alone inverse-Laplacian spatial promotion documented in SPR-002 is not reinstated here.

Write the symmetrized zero-mean covariance in a finite physical cell of volume V as

\[
\Sigma=\begin{pmatrix}X&C\\C^T&Z\end{pmatrix},\quad
X_{ij}=\langle Q_iQ_j\rangle,\quad
Z_{ij}=\langle P_iP_j\rangle,
\quad C_{ij}=\tfrac12\langle Q_iP_j+P_jQ_i\rangle.
\]

For quantum canonical modes, \(\Sigma+i\hbar J/2\succeq0\); for a classical stochastic model covariance positivity is required without automatically imposing the quantum lower bound. Neither use requires nonzero first moments. Gaussianity is needed to identify the complete state from this covariance, but the second-moment equations below hold for any state with finite second moments under a quadratic Hamiltonian.

## 2. An explicit energy-equivalent normalization

Define

\[
\boxed{N_{\rm cg}=\frac1{2\hbar V}
\left(\Omega^{1/2}X\Omega^{1/2}
+\Omega^{-1/2}Z\Omega^{-1/2}\right).}
\]

It is positive semidefinite by congruence and has units m⁻³. With E=ℏΩ,

\[
\boxed{\operatorname{Tr}(E N_{\rm cg})
=\frac1{2V}\operatorname{Tr}(Z+\Omega^2X)
=\epsilon_{\rm can}.}
\]

This identity holds even when X and Z do not commute with Ω. The trace proof uses cyclicity; no mode-diagonal state is assumed. It also specifies a PSD realization: use the two dimensionless quadrature vectors \(u=\Omega^{1/2}Q/\sqrt\hbar\) and \(v=\Omega^{-1/2}P/\sqrt\hbar\). The sum of their symmetrized covariance matrices divided by 2V is N_cg. For a stationary state, the corresponding integrated two-sided PSD gives this covariance. For a time-dependent state, use equal-time covariance or a specified time-frequency construction, rather than silently assuming a stationary PSD.

For a diagonal mode, define the dimensionless action weight

\[
\nu_q=\frac{Z_q+\omega_q^2X_q}{2\hbar\omega_q},
\qquad (N_{\rm cg})_{qq}=\nu_q/V.
\]

In the quantized oscillator interpretation ν=n+1/2. In the coarse-grained description it is sufficient to regard ν as normalized phase-space variance. The canonical vacuum has ν=1/2, not zero variance. A subtraction of that reference changes the energy prescription and can remove positivity of the subtracted operator; it must be specified separately.

**What is fixed:** the covariance-to-energy dictionary once the canonical action, physical cell, and measure are given. **What is not fixed:** the value of Σ, the actual physical mode measure for native internal q, the vacuum/reference prescription, and whether this energy-equivalent operator is the physical N_I. Matching one energy trace is not a proof that the two operators have identical state evolution or stress. Cross Q–P correlations C, which do not enter this energy trace directly, remain essential for dynamics. The construction is a sufficient normalization, not a unique operator identification.

In SI units [X]=J s², [Z]=J, [Ω]=s⁻¹, [N_cg]=m⁻³, and [ε_can]=J m⁻³. A changing Ω or V contributes explicitly to the derivative of N_cg. Fixing the instantaneous basis while differentiating would miss those terms.

## 3. Derive the missing memory step by eliminating covariances

Set z=(Q,P), \(\mathcal H=z^TGz/2\), and \(A=JG\). Then

\[
\dot\Sigma=A\Sigma+\Sigma A^T.
\]

Linearize around a background Σ₀(t), with metric or other generalized perturbations h_b:

\[
\delta\dot\Sigma=\mathscr L(t)\delta\Sigma+
\sum_b B_b(t)h_b(t),\quad
\mathscr L\delta\Sigma=A_0\delta\Sigma+\delta\Sigma A_0^T,
\]
\[
B_b=JG_b\Sigma_0+\Sigma_0(JG_b)^T,
\qquad G_b=\left.\frac{\partial G}{\partial h_b}\right|_0.
\]

Vectorize the independent covariance entries and apply a specified, fixed linear coarse-graining projection. Denote the retained components by r and the omitted components by u:

\[
\dot r=L_{rr}r+L_{ru}u+B_rh,\qquad
\dot u=L_{ur}r+L_{uu}u+B_uh.
\]

Let U_uu(t,s) propagate the omitted homogeneous equation, \(\partial_tU_{uu}=L_{uu}(t)U_{uu}\). Variation of constants gives

\[
u(t)=U_{uu}(t,t_i)u_i+
\int_{t_i}^t U_{uu}(t,s)[L_{ur}(s)r(s)+B_u(s)h(s)]ds.
\]

Substitution yields the exact linear reduced law

\[
\boxed{\dot r(t)=L_{rr}(t)r(t)+B_r(t)h(t)+\eta(t)
+\int_{t_i}^t K(t,s)r(s)ds
+\int_{t_i}^t M(t,s)h(s)ds,}
\]
\[
\boxed{K(t,s)=L_{ru}(t)U_{uu}(t,s)L_{ur}(s),\quad
M(t,s)=L_{ru}(t)U_{uu}(t,s)B_u(s),}
\]
\[
\eta(t)=L_{ru}(t)U_{uu}(t,t_i)u_i.
\]

This is a finite-dimensional realization of the projection/memory construction discussed by Widder, Zimmer and Schilling [4]. The equations here are independently obtained by block elimination. Time dependence poses no existence problem for these finite smooth matrices. A time-dependent projection adds its derivative to the transformed generator; it cannot be omitted if the retained basis changes with the geometry.

For ensemble-mean covariance variables, η is an unresolved-initial-state term. It becomes stochastic only if the unresolved initial data or omitted physics are supplied with a statistical model. Its statistics are then inherited from that model; it is not arbitrary white noise. No thermal fluctuation-dissipation relation is assumed without an equilibrium state and the corresponding projection.

For a frozen background, the same relation has the resolvent

\[
\boxed{\left[sI-L_{rr}-L_{ru}(sI-L_{uu})^{-1}L_{ur}\right]r(s)
=\left[B_r+L_{ru}(sI-L_{uu})^{-1}B_u\right]h(s)
+\text{initial terms}.}
\]

This supplies an exact memory closure once the covariance generator and projection are specified. It does not imply a local relaxation law. Replacing the memory integral by a constant damping matrix requires a decaying kernel, scale separation, and a controlled treatment of its low-frequency integral. A finite set of uncoupled Hamiltonian oscillators generally gives oscillation and recurrence. A continuum can phase mix without thereby producing thermodynamic equilibration or a unique positive relaxation rate. Thus the Γ or τ introduced as an ansatz in WEB-016 is not derived merely by declaring coarse graining.

## 4. Execute the closure for the supplied single-mode Hamiltonian

On a frozen stationary background F=ω²>0, Y₀=0, Z₀=FX₀. Perturb the stiffness by f(t)=δF(t). Let x=δX, y=δY, z=δZ:

\[
\dot x=2y,\quad \dot y=z-Fx-X_0f,\quad \dot z=-2Fy.
\]

Retaining x and eliminating (y,z) gives the explicit memory

\[
\boxed{K(t-s)=-2F\cos[\sqrt{2F}(t-s)],\quad
M(t-s)=-2X_0\cos[\sqrt{2F}(t-s)].}
\]

The unresolved propagator frequency √(2F) is projection-dependent. It is not the physical covariance resonance. Recombining the memory gives

\[
z+Fx=C,\qquad
\boxed{\ddot x+4Fx=2C-2X_0f.}
\]

For zero initial perturbation C=0,

\[
\boxed{x(t)=-\frac{X_0}{\omega}\int_{t_i}^t
\sin[2\omega(t-s)]f(s)ds,\qquad
x(s)=-\frac{2X_0}{s^2+4\omega^2}f(s).}
\]

The physical poles are ±2iω. The energy variation is

\[
\delta U=\tfrac12(z+Fx+X_0f)=\tfrac12X_0f
\]

for this initial condition. Hence δν=0 at first order, although x and z respond. The state contributions to total oscillator energy cancel at this order; the explicit stiffness term survives. This is not a zero gravitational-response theorem: metric stress has additional vertices, volume factors, and contacts. Parametric excitation of an initially stationary state can occur at higher order.

The preserved quantity XZ−Y² is another check on the full quadratic covariance evolution. A relaxation rule that changes it needs its additional environment/coarse-graining assumptions stated.

## 5. A slow channel without a mean field or an assumed particle gas

Take two independent stationary zero-mean canonical modes with

\[
X_j=\hbar\nu_j/\omega_j,\quad Z_j=\hbar\nu_j\omega_j,
\quad Y_j=0,
\]

and no initial cross correlations. A declared quadratic mixing probe is

\[
\delta\mathcal H=h(t)Q_1Q_2.
\]

It represents one possible finite-spatial-wavenumber stiffness vertex; the native gravitational coefficient of this probe is not assumed. Solving the covariance equations gives

\[
\delta X_{12}(t)=\int_{t_i}^t R_{12}(t-s)h(s)ds,
\]
\[
\boxed{R_{12}(t)=-\Theta(t)\frac{\hbar}{2\omega_1\omega_2}
\left[(\nu_1+\nu_2)\sin((\omega_1+\omega_2)t)
+(\nu_2-\nu_1)\sin((\omega_1-\omega_2)t)\right].}
\]

One direct derivation varies Q₁ using its retarded oscillator Green function and multiplies by Q₂(t), then adds the variation of Q₂. The products sin(ω₁t)cos(ω₂t) and sin(ω₂t)cos(ω₁t) yield the two frequencies. No first moment is generated, and no particle-number law is inserted.

In the Laplace half-plane Re(s)>0,

\[
\widetilde R_{12}(s)=-\frac{\hbar}{2\omega_1\omega_2}
\left[\frac{(\nu_1+\nu_2)(\omega_1+\omega_2)}{s^2+(\omega_1+\omega_2)^2}
+\frac{(\nu_2-\nu_1)(\omega_1-\omega_2)}{s^2+(\omega_1-\omega_2)^2}\right].
\]

The sum-frequency term is fast. The difference-frequency term can be slow and survives averaging over the fast period if the averaging time remains short compared with the beat period. Its residue requires unequal ν. Canonical vacuum weights ν₁=ν₂=1/2 cancel it; so do equal nonvacuum weights. Zero mean alone neither guarantees nor excludes the channel. These conclusions apply to this stationary quadratic state and vertex, not to every interacting vacuum or every IHD completion.

For a smooth state ν(ω), bringing the frequencies together does not give an arbitrarily large static susceptibility:

\[
\lim_{\Delta\omega\to0}\widetilde R_{\rm slow}(0)
=\frac{\hbar\nu'(\omega)}{2\omega^2}.
\]

This limit takes the slow-driving/static limit first. At exactly zero splitting the finite-time sine term vanishes; the long-time and degeneracy limits need not commute. A small splitting gives a long response timescale, not free gravitational amplitude. In physical spatial modes p±K/2, Δω≈v_g·K; using that relation for the internal native labels still needs their spatial identification.

**Executed diagnostic.** In arbitrary oscillator units, ω₁=1.05, ω₂=0.95, ν₁=0.8, ν₂=1.2 give frequencies 2 and 0.1. The slow contribution is 80% of the adiabatic static magnitude for these chosen values. This percentage is solely a two-mode illustration, not a mass fraction or a prediction for IHD. Direct 4×4 covariance propagation agrees with the analytic impulse kernel; the equal-weight control removes the slow term.

**Identifiability control.** With the same frequencies, the state (ν₁,ν₂)=(1,1) and the state (0.8,1.2210526316) both have total energy 2 in ℏ=1 units. Both are stationary, zero-mean and quantum-admissible. The former has no difference-frequency response; the latter has a nonzero one. Therefore even a known energy-floor amplitude does not determine the slow response. A spectral covariance measurement or independently justified state law is needed, rather than another fitted overall amplitude.

## 6. Connect the covariance kernel to metric stress

For a fully specified constrained action, construct its Hamiltonian and metric vertices before reducing variables. In a fixed canonical representation, a generalized perturbation h_a with vertex G_a probes

\[
\mathcal S_a=\frac1{2V}\operatorname{Tr}(G_a\Sigma).
\]

The corresponding linear response contains both a covariance term and an explicit second variation:

\[
\delta\mathcal S_a(t)=\frac1{2V}\operatorname{Tr}(G_a\delta\Sigma(t))
+\frac1{2V}\operatorname{Tr}(G_{ab}\Sigma_0)h_b(t)
-\bar{\mathcal S}_a\frac{\delta V}{V}.
\]

For simple algebraic vertices on a frozen background, its retarded kernel is

\[
\boxed{\mathcal R_{ab}(t,s)=\frac1{2V}\operatorname{Tr}
\left[G_a\,\mathcal U(t,s)\left(JG_b\Sigma_0+\Sigma_0(JG_b)^T\right)\right],}
\]

where \(\mathcal U\) propagates covariances. The contact D_ab=Tr(G_abΣ₀)/(2V), volume response, and any constraint/clock terms must be added. For vertices containing derivatives of the metric, the vertex and contact are differential operators and require integration by parts. The simple algebraic formula is not a license to omit those terms. If omitted covariance components enter the observable, reconstruct them as well as the retained equation; otherwise the observable's response is truncated inconsistently.

The lapse, shift, spatial trace and traceless spatial variation determine energy density, momentum, pressure and anisotropic stress with the action's signs and factors. Choosing a stiffness probe Q₁Q₂ does not independently identify it as the density vertex. Neither the energy trace nor the covariance kernel alone fixes all four stress channels.

An already derived homogeneous example makes this distinction concrete. For the native trial action with F_q(a,H), WEB-012 gives

\[
\epsilon_{\rm can}=\frac1{2V}\sum_q(Z_q+F_qX_q),\quad
p_a=-\frac1{6V}\sum_q aF_{q,a}X_q,\quad
J_H=\frac1{2V}\sum_qF_{q,H}X_q,
\]
\[
\boxed{\rho_I=\epsilon_{\rm can}-HJ_H,\qquad
p_I=p_a+\dot J_H/3+HJ_H.}
\]

These satisfy the homogeneous conservation law under that action. They show why inserting Tr(E N) alone as the gravitational density can miss terms. The full finite-K lapse/shift/shear vertices are not selected by this homogeneous result. WEB-015 exhibited geometric terms vanishing on the homogeneous background but changing spatial metric response. That ambiguity survives coarse graining.

For reference, in an Einstein–Hilbert completion with a conserved total stress, use c=1 and conformal Newtonian gauge. The previously checked WEB-013 conventions give

\[
-k^2\Phi=4\pi Ga^2\sum_I(\delta\rho_I+3\mathcal H U_I),\qquad
k^2(\Phi-\Psi)=12\pi Ga^2\sum_I\Pi_I,
\]

and the source equations

\[
\delta\rho_I'+3\mathcal H(\delta\rho_I+\delta p_I)
=3(\bar\rho_I+\bar p_I)\Phi'-k^2U_I
+a(\delta\mathscr Q_I+\bar{\mathscr Q}_I\Psi),
\]
\[
U_I'+4\mathcal H U_I=\delta p_I+(\bar\rho_I+\bar p_I)\Psi-\Pi_I+a\mathcal Q_{m,I}.
\]

Exchanges must cancel in the complete source. Here δT⁰_i=−ik_iU and the traceless spatial stress is −(3/2)Π(\hat k^i\hat k_j−δ^i_j/3). Motion probes Ψ; lensing probes Φ+Ψ. Conservation does not determine pressure or shear from density alone. The combined state response, contacts, and metric constraints must satisfy these identities; that is a check on a proposed spatial completion, not a substitute for it.

## 7. A concrete gravitational target for the derived susceptibility

To state what a successful response would need to achieve, impose an explicit restricted diagnostic: subhorizon quasistatic Einstein gravity, negligible momentum term, negligible anisotropic stress, and an induced information density \(\delta\rho_I=-\chi_I(k,s)\Psi\), with no independent information initial perturbation. Densities are energy densities in c=1 units. Then

\[
-k^2\Psi=4\pi Ga^2(\delta\rho_b+\delta\rho_I),\qquad
\beta(k,s)=\frac{4\pi Ga^2\chi_I(k,s)}{k^2},
\]
\[
\boxed{\frac{\delta\rho_I}{\delta\rho_b}
=\frac{\beta}{1-\beta},\qquad
\beta_{\rm required}=\frac{R_{\rm required}}{1+R_{\rm required}}.}
\]

This is an operational target for the *density* susceptibility obtained from the metric vertices. For illustration only, R_required=5 would require β=5/6 in this diagnostic. No such χ_I or R is calculated from the two-mode probe, and no coefficient is fit to enforce it. A large amplification near β=1 also requires examination of the full dynamical poles; a positive static denominator alone does not establish stability. If pressure, slip, memory timescales, momentum, exchanges or modified gravity invalidate these assumptions, use the full coupled equations instead. Under the stated no-slip approximation the same Ψ contributes to lensing, but that agreement cannot be assumed for native IHD.

## 8. Closure status and next discriminant

| Task | Obtained | Remaining physical input |
|---|---|---|
| Covariance normalization | Positive energy-equivalent N_cg and exact trace identity | Physical state, measure, reference, and identification with N_I |
| Coarse-grained dynamics | Explicit projected memory, source memory, initial-state term; evaluated single-mode kernel | Native finite-K generator and chosen projection; no arbitrary τ supplied |
| Slow response | Exact difference-frequency covariance kernel and its state-weight criterion | Whether the physical stationary IHD covariance has those weights and nonzero metric coupling |
| Growth and lensing | Stress response formula, homogeneous metric correction, conserved scalar interface, susceptibility target | Full spatial stress vertices/contact terms, pressure/shear, and resulting self-consistent solution |

The next discriminant is finite and specific: evaluate the native stationary covariance and native spatial metric vertex on the difference-frequency channel. A nonzero slow residue is necessary for this proposed mechanism, but not sufficient for cold clustered gravity. Equal action weights kill this channel in the tested quadratic case. Nonuniform weights keep it available but do not determine its amplitude without the normalization and vertices. Coarse graining gives the mechanism for memory; it does not choose the state or generate the missing mass by itself.

This study supersedes treating the WEB-016 conserved carrier density or relaxation coefficient as established IHD ingredients. Its compression result remains conditional on its original state path. No frozen cosmological calibration is changed and no observational fit is claimed.

## Reproduction and sources

Run `python coarse_covariance.py`. It executes 21 checks of normalization, quantum admissibility of the control state, exact projected memory (including unresolved initial data), single-mode response and energy cancellation, pair kernels against independent matrix propagation, the vacuum/flat-weight cancellation, equal-energy states with different slow response, the smooth degeneracy limit, and the need for metric contacts. See results.json for actual counts/errors. The notebook contains this derivation, the full code, the executed check summary and figure. The figure is a synthetic finite-mode control.

1. IHD Revision 9.1, PDF pages 6–8: zero-mean PSD, quadratic stiffness, energy trace. https://chatgpt.com/library?file_id=libfile_74bb7f46b7788191abdad40a84532b9d&account_id=personal
2. IHD-WEB-012 and IHD-WEB-013: canonical work/covariance and metric energy correction; spatial normalization and conserved source equations. https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal ; https://chatgpt.com/library?file_id=libfile_6ffb33b1716c81919d5209f60c2595ff&account_id=personal
3. IHD-WEB-015 and IHD-WEB-016: spatial-action ambiguity and conditional state relaxation. https://chatgpt.com/library?file_id=libfile_983d75ea64b081918bb3fe04358b99aa&account_id=personal ; https://chatgpt.com/library?file_id=libfile_3dbd75a02c1c81918cc40a03a152eb1c&account_id=personal
4. C. Widder, J. Zimmer and T. Schilling, On the generalized Langevin equation and the Mori projection operator technique, arXiv:2503.20457. https://arxiv.org/abs/2503.20457 . General mathematical context for projection/memory; the finite block derivation and IHD diagnostics above are independent calculations, not results claimed by that paper.
5. C. Weedbrook et al., Gaussian Quantum Information, Rev. Mod. Phys. 84, 621 (2012), https://arxiv.org/abs/1110.3234 . Covariance framework; convention here is [Q,P]=iℏ.
6. C.-P. Ma and E. Bertschinger, Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges, ApJ 455, 7 (1995), https://arxiv.org/abs/astro-ph/9506072 . Background for scalar gravitational variables; the exchange conventions and checks are those of WEB-013.
