# IHD-WEB-020 — Retarded tensor response, assumption audit, scalar transfer

11 December 2026 · Requested order: **2 → 1 → 3**

**Result:** in the conditional, frozen quadratic model inherited from WEB-019, homogeneous shear retains a nonzero response. A finite-wavelength disturbance can instead lose its coherent stress through collisionless phase mixing. Transforming both metric and state cancels the static coordinate-relabeling response. The same state produces a scalar lapse-density susceptibility, but the complete covariant action and gravitational constraints remain missing. These results are diagnostic calculations, not a causal completion, a dark-matter replacement, or a fit to lensing data.

## Common definitions and fixed inputs

Use natural units ℏ=c=1, physical momentum magnitude p, λ=p², and the conditional spatial measure dμ=p²dp/(2π²), with angular averages normalized to one. The frozen mode Hamiltonian is

\[
H_p=\frac12(P_p^2+F_p Q_p^2),\qquad
F_p=\lambda+B_p,\quad B_p=\frac{E_*^2H^2}{\lambda},\quad E_p=\sqrt{F_p}.
\]

The stationary excess covariance is X=ν/E, Z=νE, Y=0. Here ν is an action-covariance weight above the fixed reference; it is not a postulate of a particle population. Zero field mean is compatible with nonzero covariance. Positivity of this excess is an assumption of this selected state family, not a property of every subtraction prescription.

For reproducibility, retain one existing state from WEB-019:

\[
\nu=f(E)=A\exp[-(E/\sqrt2-1)/\Delta],\qquad \Delta=0.03,
\]

in diagnostic units E*=H=1, with A chosen so ε=∫dμνE=1. Thus f′=−f/(√2Δ). This is a chosen state, not a derived thermal law. There is no new width scan, change of calibration, or fitted relaxation time. All response numbers below are divided by ε. This normalization does not determine a cosmological abundance.

## 2. Tensor response: contacts and evolving covariance together

### Homogeneous strain

For γ=diag(e^h,e^−h,1), the momentum eigenvalue obeys

\[
\lambda_h=\lambda(n_y^2-n_x^2),\quad
\lambda_{hh}=\lambda(n_x^2+n_y^2),
\quad g=F_\lambda\lambda_h,\quad
g_2=F_{\lambda\lambda}\lambda_h^2+F_\lambda\lambda_{hh}.
\]

The required angular averages are ⟨(n_y²−n_x²)²⟩=4/15 and ⟨n_x²+n_y²⟩=2/3. Define the generalized source S_h=V⁻¹⟨∂H/∂h⟩ and δS_h=G_h h for a step. With the usual spatial stress convention, S_h=−(Tˣₓ−Tʸᵧ)/2. This sign and polarization factor must be retained when inserting the result into a gravitational-wave equation.

For unit step strain, the linear covariance equations are

\[
\delta\dot X=2\delta Y,\quad
\delta\dot Y=\delta Z-E^2\delta X-gX_0,\quad
\delta\dot Z=-2E^2\delta Y.
\]

With zero initial perturbations,

\[
\delta X=-\frac{\nu g}{2E^3}(1-\cos2Et).
\]

Adding the explicit second metric derivative of the Hamiltonian gives

\[
\boxed{G_h(0,t)=G_{\rm ad}+\int d\mu\,\frac{\nu\langle g^2\rangle}{4E^3}\cos2Et},
\]

\[
D=\int d\mu\frac{\nu\langle g_2\rangle}{2E},\qquad
G_{\rm ad}=D-\int d\mu\frac{\nu\langle g^2\rangle}{4E^3}
=\int d\mu\nu\left(\frac{4\lambda^2}{15}E_{\lambda\lambda}+\frac{2\lambda}{3}E_\lambda\right).
\]

For the fixed state:

| Quantity | Value / ε |
|---|---:|
| Instantaneous non-derivative contact D | 0.1510293927 |
| Pair transient weight D−G_ad | 0.0041995236 |
| Homogeneous dephased plateau G_ad | 0.1468298692 |

At the exact dispersion minimum λ=E*H, the first vertex g vanishes but the second contact remains: G_h=2ε/15. For a smooth continuum spectrum, the oscillatory integral dephases while the plateau survives. An isolated oscillator need not dephase.

This formula covers the dispersion contact and oscillator response. The additional geometric derivative contact inherited from WEB-019 is

\[
\Delta S_{TT}=-\int d^4x\,a^3\frac{C_\Xi}{24}
\left(\dot h_{ij}\dot h_{ij}-a^{-2}\partial_lh_{ij}\partial_lh_{ij}\right),
\quad C_\Xi=\int d\mu\frac{E_*^2\nu}{2\lambda E}.
\]

It shifts the local tensor kinetic and gradient coefficients; it is not included in the plotted material step response. Its variation produces derivative terms, including ideal-step distributions. A smooth ramp is needed for a complete finite-time metric-source calculation. It does not remove the constant homogeneous held-strain plateau. At finite k it also contributes a local gradient term, so decay of the plotted material response does not mean every tensor term vanishes.

### Static coordinate consistency

A volume-preserving static coordinate relabeling transforms both γ and ν. Set r=(e^−h/2 p_x,e^h/2 p_y,p_z) and ν_h(p)=f(E(r)); the Jacobian is one. The generalized stress remains zero after the change of integration variables. At linear order this requires

\[
\boxed{G_{\rm ad}+\int d\mu f'(E)\langle E_h^2\rangle=0},\qquad
\langle E_h^2\rangle=\frac{p^2v^2}{15},\quad v=\frac{dE}{dp}.
\]

Integration by parts gives the same identity. Numerical residual: 5.6×10⁻¹⁷ in the chosen normalization. Thus a relabeling of the same physical state does not produce shear. A physical strain applied while the covariance evolves according to its Hamiltonian is a different initial-value problem. A time-dependent coordinate transformation also changes lapse and shift; this static check is not a proof of all gravitational Ward identities.

### Finite wavelength: the slow covariance channel

For long wavelengths k≪p and slow envelopes compared with E, use the leading-gradient Wigner transport equation for the action covariance:

\[
\partial_t\delta\nu+ikv\mu\,\delta\nu
=ikv\mu f'(E)V_h h,\qquad V_h=E_h.
\]

It follows from Hamiltonian phase-space transport of the quadratic field covariance and does not require identifying the weights with particles. For a step and zero initial perturbation,

\[
\delta\nu=f'(E)V_h[1-e^{-ikv\mu t}]h.
\]

The static coordinate identity then leaves

\[
\boxed{G_{\rm slow}(k,t)=\int d\mu[-f'(E)]\frac{p^2v^2}{15}\mathcal B(kvt)},
\]

\[
\mathcal B(z)=\frac{15j_2(z)}{z^2}
=\frac{15}{16}\int_{-1}^{1}(1-\mu^2)^2\cos(z\mu)d\mu,
\quad \mathcal B(0)=1.
\]

This angular structure also occurs in the free-streaming tensor stress kernel derived by Weinberg [1]. Our dispersion, weights, contact normalization and scalar vertices are different; no neutrino damping percentage is imported.

For this smooth state, G_slow(0,t)=G_ad, while G_slow(k,t)→0 at fixed nonzero k in the formal continuum long-time limit. The k→0 and t→∞ limits do not commute. At kt=100 the normalized slow response is 1.8785×10⁻⁴. This is phase mixing of a coherent moment, not microscopic destruction of covariance or a derived irreversible collision law.

The initial curvature of the response defines

\[
v_{\parallel,\rm rms}^2=\frac{\int W_T v^2}{7\int W_T},\quad
W_T=d\mu[-f']p^2v^2/15,
\quad t_{\rm mix}\sim\frac1{k v_{\parallel,\rm rms}}.
\]

Here v_parallel,rms=0.205714 and kt_mix≈4.86112. This is an initial phase-spreading scale, not an exponential relaxation time. The homogeneous pair transient and slow finite-k result are computed separately; combining them is only a matched long-wavelength approximation, not an exact finite-k response.

![Tensor response](01_retarded_tensor.png)

## 1. Effective-description audit prompted by that result

The calculation identifies precisely what the assumed model supplies and what it does not.

| Element | Status |
|---|---|
| Quadratic oscillator covariance evolution | Explicit and solved at homogeneous linear order |
| Second metric contact | Included for the specified dispersion; geometric derivative term stated separately |
| Coarse-grained physical measure | Assumed d³p/(2π)³ per physical volume; its native IHD identification remains conditional |
| State and normalization | One prescribed noninverted covariance spectrum; ε=1 is a comparison convention |
| Static coordinate consistency | Verified for joint metric/state transformation |
| Finite-k transport | Leading-gradient collisionless approximation |
| Local relaxation rate | Not derived; no interactions or collision operator supplied |
| Full spatial causal action, lapse/shift/clock constraints | Not supplied by the frozen mode spectrum |
| Running E* and cosmological state selection | Not determined here |

Retarded initial-value evolution is not sufficient to establish propagation inside a light cone. The standalone spatial inverse-Laplacian realization was already rejected in SPR-002 for causality; this calculation does not reinstate it. In the diagnostic dispersion v=(p−p⁻³)/√(p²+p⁻²), |v| is unbounded as p→0. Group velocity alone is not a general proof of signal acausality, but this extrapolation supplies no causal completion and cannot be assumed to repair the earlier problem.

The frozen background is also a substantive restriction: physical cosmological evolution cannot automatically be neglected for the long times plotted. With k≪p≈1 and H=1, the estimated phase-mixing time is longer than H⁻¹. The plot therefore establishes a mathematical limit of the frozen model, not completed cosmological relaxation. There is no controlled physical claim that the shear has time to mix before the background changes.

## 3. Transfer the same state into the scalar channel

Use the same ν, measure, E* and covariance. The inherited homogeneous lapse Hamiltonian is

\[
H_p(N)=\frac12\left[NP^2+\left(N\lambda+\frac{B}{N}\right)Q^2\right],\quad N=1+\Psi.
\]

Its diagonal scalar vertex and second contact are

\[
V_\Psi=\frac{\lambda}{E},\qquad
H_{NN}=BQ^2,\qquad
\rho_I=\int d\mu\nu\frac{\lambda}{E}=\epsilon-2H^2C_\Xi.
\]

For this state, ρ_I/ε=0.5442401484 and H²C_Ξ/ε=0.2278799258. Canonical oscillator energy and the native lapse source are therefore different even before perturbations.

### Local covariance response

The lapse perturbs both kinetic and stiffness matrices. The effective forcing is (λ−B)−E²=−2B, giving

\[
\delta X=\frac{\nu B}{E^3}(1-\cos2Et)\Psi.
\]

The complete homogeneous oscillator contact-plus-state response is

\[
\boxed{R^{\rm hom}_{\rho\Psi}(t)=D_\Psi-\int d\mu\frac{\nu B^2}{E^3}(1-\cos2Et)},
\qquad D_\Psi=\int d\mu\frac{\nu B}{E}.
\]

For the fixed state, D_Ψ/ε=0.4557598516 and the dephased local response is 0.2342517867. At the exact minimum shell the response is ε[1+cos(2Et)]/4. Varying N while keeping the coordinate background a(t) fixed changes physical expansion H/N; it is not merely a change of time label.

### Spatial scalar redistribution and moments

The same slow transport equation gives δν=f′V_Ψ(1−e^−ikvμt)Ψ. The density correction is

\[
R_{\rho,\rm slow}(k,t)=\int d\mu f'(E)V_\Psi^2[1-j_0(kvt)].
\]

Since f′≤0, this correction is negative: an externally imposed negative Ψ can increase the density source. Adding the dephased local oscillator contribution gives the formal static finite-k susceptibility

\[
R_{\rho\Psi}^{\rm static}/\epsilon=-10.34182789.
\]

This is a derivative with respect to a small dimensionless externally prescribed potential, not an inferred mass fraction. It must not be read as “ten times the missing mass.” The linear expansion requires |ΨV_Ψ|≪√2Δ on the modes carrying the weight. Large susceptibility could affect collective stability once gravity feeds back; this calculation has not determined that feedback or its poles.

With the same covariance, the explicit transport moments are

\[
\frac{\delta p_a^{\rm tr}}\Psi=\int d\mu f'V_\Psi\frac{pv}{3}(1-j_0),\qquad
\frac{\delta\pi_s^{\rm tr}}\Psi=\int d\mu f'V_\Psi\frac{2pv}{3}j_2,
\]

\[
\frac{\delta q_z^{\rm tr}}\Psi=i\int d\mu f'V_\Psi p\,j_1(kvt).
\]

Here π_s is the angular moment with weight pv(μ²−1/3), and the imaginary momentum coefficient follows the e^ikz Fourier convention. These are transport contributions only. The full native pressure also contains geometry/clock response (previously p_I=p_a+dot J_H/3+HJ_H); metric contacts and the complete scalar constraints remain necessary. There is no established pressureless closure, gravitational slip prediction, or lensing map yet.

![Scalar response](02_scalar_response.png)

## Verification and next decision

The executable notebook checks independent covariance ODEs for tensor and lapse driving, coordinate cancellation, angular kernels, shared tensor/scalar moments and radial quadrature convergence. Radial quadrature uses 720 and 1050 nodes in log p∈[−3,3]; the maximum tensor streaming difference on the sampled grid is 2.12×10⁻⁸. The full check ledger is in results.json. These are mathematical and numerical consistency checks, not observational validation.

The next useful task is to specify an admissible spatial action with lapse, shift and clock dependence, then derive its coupled expanding-background scalar constraints and tensor evolution. That permits an actual stability and growth-versus-lensing comparison. If such an action cannot reproduce the assumed spatial kernel while satisfying causality, the spatial model must change; tuning the covariance cannot supply the missing action.

## Sources and provenance

1. S. Weinberg, *Damping of Tensor Modes in Cosmology*, especially equations (16)–(17), https://arxiv.org/abs/astro-ph/0306304. Cited for the free-streaming tensor angular kernel, not as evidence for IHD.
2. Internal source: IHD-WEB-019_Tensor_State_Scalar.md, Library file libfile_0c344b128cfc8191ade164c8f8af4b3b, read in full before this calculation. The read response is retained as a provenance record, not represented as original downloaded bytes.
3. Previous scope constraint: SPR-002 rejected the standalone inverse-Laplacian spatial realization; WEB-020 does not reverse that result.

All displayed new response integrals and numerical values are conditional derivations for the stated diagnostic model. No image data, redshifts, shear catalogue or galaxy kinematics were fitted.
