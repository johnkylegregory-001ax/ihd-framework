# IHD-WEB-027 — Coarse action for the cosmological stress and its spatial response

Continuation of corrected WEB-026 · Expansion and scalar response first · Active-theory background retained

## Result

A local, generally covariant coarse clock action can reproduce the retained IHD background density and negative pressure exactly. Its two background coefficients are fixed by the already adopted cosmological function:

\[
\boxed{\mathcal K=-\frac{\epsilon_I F_I'}6,\qquad
\mathcal V=\epsilon_I\left(F_I+\frac{F_I'}6\right),
\quad {}'=\frac{d}{d\ln a}.}
\]

The same action provides a linear density, momentum and pressure response to spatial perturbations. A further coefficient, \(\mathcal C_2\), controls compression and scalar propagation without changing the background. This identifies a concrete effective coefficient for the full covariance response to determine.

This is a reconstruction of one coarse effective-action family from the existing background. It is not an independent prediction of that background, a unique action selected by IHD, or a computed cluster amplitude. The reconstruction uses the standard single-clock effective-field-theory structure [1,2], with its coefficients evaluated for the retained IHD cosmological function. The working description remains macroscopic.

## 1. Scope and conventions

Use \(c=1\), signature \((-+++)\), and constant reduced Planck mass \(M^2=(8\pi G)^{-1}\). Densities and pressures have the same units. Let \(\tau(x)\) be a scalar defining the coarse cosmological clock. It is not an identification of any internal mode coordinate \(Q_j\) with a new particle field. Its perturbation may have zero ensemble mean.

Define

\[
X=-g^{\mu\nu}\nabla_\mu\tau\nabla_\nu\tau.
\]

There is **no factor 1/2** in this definition. Choose clock units so that the homogeneous solution has \(\bar\tau=t\) and \(\bar X=1\). Thus \(X\) is dimensionless. \(\mathcal K,\mathcal V,\mathcal C_2\) all have units of energy density. These scalar coefficients are distinct from the full normal and pair covariance matrices \(\mathsf N,\mathsf M\).

The branch assumptions are a timelike clock gradient, a local scalar response admitting this derivative expansion, minimal metric coupling, constant \(G\), and separate conservation of the IHD component. Dust/radiation retain their prior background normalization. The present calculation covers \(0\le z\le3\); it introduces neither shear operators nor a recalibration.

## 2. One action gives both the cosmological stress and the perturbation vertices

Consider

\[
S=\int d^4x\sqrt{-g}\left[\frac{M^2}{2}R+P_I(\tau,X)\right]+S_{\rm other},
\]

\[
\boxed{P_I(\tau,X)=-\mathcal V(\tau)+\mathcal K(\tau)X
+\frac{\mathcal C_2(\tau)}2(X-1)^2.}
\]

Higher-order terms in \(X-1\), higher derivatives and additional coarse fields are omitted in this declared candidate. They are not assumed absent in the complete IHD response. In coordinates with \(\tau=t\), \(X=-g^{00}\), so this is the familiar background-plus-quadratic lapse structure of a single-clock effective action [1].

Using \(\delta X=-\nabla_\mu\tau\nabla_\nu\tau\,\delta g^{\mu\nu}\), metric variation gives

\[
\boxed{T^I_{\mu\nu}=2P_{I,X}\nabla_\mu\tau\nabla_\nu\tau+P_I g_{\mu\nu}.}
\]

For a timelike clock, define \(u_\mu=-\nabla_\mu\tau/\sqrt X\). The exact fluid form is

\[
\rho_I=2X P_{I,X}-P_I,\qquad p_I=P_I,\qquad
T^I_{\mu\nu}=(\rho_I+p_I)u_\mu u_\nu+p_Ig_{\mu\nu}.
\]

On \(X=1\),

\[
\boxed{\bar\rho_I=\mathcal V+\mathcal K,\qquad
\bar p_I=-\mathcal V+\mathcal K.}
\]

Both the value and first metric variation of the \(\mathcal C_2\) term vanish on that background. Its second variation does not. This is why the background does not determine its coefficient.

An independent homogeneous check uses lapse \(n\):

\[
L_I=V_c n a^3 P_I(\tau,\dot\tau^2/n^2),\qquad
\rho_I=-\frac1{V_ca^3}\frac{\partial L_I}{\partial n},\quad
p_I=\frac1{3V_cna^2}\frac{\partial L_I}{\partial a}.
\]

These variations reproduce the tensor result. The physical volume factor here belongs to the new coarse continuum action. It has not been inserted into, or used to alter, the earlier finite canonical oscillator action.

## 3. Match the existing cosmological function

Retain WEB-026's separately conserved background:

\[
\bar\rho_I=\epsilon_I F_I,\qquad
\bar p_I=-\epsilon_I(F_I+F_I'/3),\qquad \epsilon_I'=0.
\]

Solving the two action equations for the two background coefficients gives

\[
\boxed{\mathcal K=\frac{\bar\rho_I+\bar p_I}{2}
=-\frac{\epsilon_I F_I'}6,\qquad
\mathcal V=\frac{\bar\rho_I-\bar p_I}{2}
=\epsilon_I(F_I+F_I'/6).}
\]

The present values on the retained active-theory branch are:

| Quantity | Value |
|---|---:|
| \(F_I\) | 0.9809739087435605 |
| \(F_I'\) | −0.006398998719279687 |
| \(\mathcal K/\epsilon_I\) | 0.001066499786546615 |
| \(\mathcal V/\epsilon_I\) | 0.9799074089570139 |
| \(\bar\rho_I/\epsilon_I\) | 0.9809739087435605 |
| \(\bar p_I/\epsilon_I\) | −0.9788409091704673 |
| \(w_I\) | −0.9978256306777565 |

The potential-like coefficient \(\mathcal V\) is slightly below the total density: it is not simply the GR-equivalent density \(c^4\Lambda_I/(8\pi G)\). The difference \(\mathcal K\) is required by the running background. In the constant-density limit \(F_I'=0\), the minimal choice \(\mathcal C_2=0\) reduces to the constant volume term.

For the spatial projector \(h_{\mu\nu}=g_{\mu\nu}+u_\mu u_\nu\), the background tensor is exactly

\[
\boxed{\bar T^I_{\mu\nu}=-\epsilon_I F_I g_{\mu\nu}
-\frac{\epsilon_I F_I'}3h_{\mu\nu}.}
\]

This obtains the tensor identified in the preceding discussion from an explicit action. The action replaces the proposed effective description of this component; it is not an extra copy of \(\epsilon_I F_I\) added to the failed oscillator source.

### Clock equation and conservation

Variation with respect to \(\tau\) yields

\[
\boxed{P_{I,\tau}+2\nabla_\mu(P_{I,X}\nabla^\mu\tau)=0.}
\]

On \(\tau=t\), it becomes

\[
-(\dot{\mathcal V}+\dot{\mathcal K}+6H\mathcal K)
=-[\dot{\bar\rho}_I+3H(\bar\rho_I+\bar p_I)]=0.
\]

Thus the retained background satisfies the clock equation as well as the metric equations. More generally, \(\nabla^\mu T^I_{\mu\nu}\) equals the clock Euler–Lagrange expression times \(\nabla_\nu\tau\); it vanishes on the clock solution. A prescribed time-varying volume term alone would miss this dynamical completion.

The functions are specified along a monotonic clock by

\[
\tau(N)-\tau(N_i)=\int_{N_i}^{N}\frac{d\widetilde N}{H(\widetilde N)},\qquad N=\ln a.
\]

The numerical output includes this clock map. In the covariant action, \(\mathcal K\) and \(\mathcal V\) are functions of the scalar \(\tau\), not external coordinate-time functions held fixed under a coordinate transformation.

## 4. Derive the linear spatial metric source

Use the explicit Newtonian-gauge convention

\[
ds^2=-(1+2\Psi)dt^2+a^2(1-2\Phi)d\mathbf x^2,
\qquad \tau=t+\pi(t,\mathbf x).
\]

Then

\[
\boxed{\delta X=2(\dot\pi-\Psi).}
\]

Define \(\mathcal A=\mathcal K+2\mathcal C_2\). Expanding the same tensor gives

\[
\boxed{\delta\rho_I=\dot{\bar\rho}_I\,\pi+\mathcal A\,\delta X,\qquad
\delta p_I=\dot{\bar p}_I\,\pi+\mathcal K\,\delta X,}
\]

\[
\boxed{\delta T^0{}_i=-2\mathcal K\,\partial_i\pi,
\qquad \delta T^i{}_j=\delta p_I\,\delta^i{}_j.}
\]

This minimal scalar action has no linear anisotropic stress. The linear source is nonzero because the background has a timelike clock gradient and \(\mathcal K>0\). This differs from WEB-014/015's minimally coupled mismatch field expanded about exact stationary zero matching, where its first stress variation vanished. No nonzero ensemble mean for the information fluctuations is required.

The complete linear gravitational problem also uses Einstein's lapse/shift constraints, the clock equation, and the other matter perturbations. The expressions above are source vertices, not an independently chosen Poisson enhancement.

## 5. Compression, propagation and stability

The clock-rest-frame perturbations are

\[
\delta\rho_{I,\rm rest}=\delta\rho_I-\dot{\bar\rho}_I\pi,
\qquad
\delta p_{I,\rm rest}=\delta p_I-\dot{\bar p}_I\pi.
\]

Their ratio is

\[
\boxed{c_s^2=\frac{\delta p_{I,\rm rest}}{\delta\rho_{I,\rm rest}}
=\frac{\mathcal K}{\mathcal K+2\mathcal C_2}.}
\]

Here \(c_s\) is in units of light speed. The same expression follows by expanding the action on a fixed background to its principal derivative terms:

\[
\boxed{S^{(2)}_{\pi,\rm principal}
=\int dt\,d^3x\,a^3
\left[(\mathcal K+2\mathcal C_2)\dot\pi^2
-\frac{\mathcal K}{a^2}(\nabla\pi)^2\right].}
\]

Terms with fewer derivatives and mixing with the metric must be retained for horizon-scale evolution. This principal action and the exact rest-frame formula agree with the standard first-derivative scalar-fluid result [2]. It is not a complete decoupled large-scale growth action.

For the scalar high-frequency principal part, require

\[
\mathcal K+2\mathcal C_2>0,\qquad \mathcal K>0.
\]

These are the positive kinetic-energy and positive gradient-energy conditions. On the sampled IHD branch \(\mathcal K/\epsilon_I\) ranges from 0.00106650 to 0.00205311 and remains positive. The sufficient choice \(\mathcal C_2\ge0\) gives \(0<c_s^2\le1\). It does not establish a nonlinear cutoff, absence of every long-wavelength instability, or applicability at arbitrarily small spatial scales.

| Declared \(\mathcal C_2/\mathcal K\) | \(c_s^2\) | Background |
|---:|---:|---|
| 0 | 1 | Retained IHD background |
| 0.5 | 0.5 | Same |
| 4.5 | 0.1 | Same |
| 49.5 | 0.01 | Same |

These are controls showing nonuniqueness, not fitted IHD coefficients. The minimal \(\mathcal C_2=0\) case has relativistic pressure support; by the regular field redefinition \(d\varphi/d\tau=\sqrt{2\mathcal K}\), it is equivalent over this interval to a minimally coupled canonical scalar. A small sound speed requires additional response, and does not by itself establish the required clustering amplitude.

The background derivative is a different quantity:

\[
c_a^2=\frac{\dot{\bar p}_I}{\dot{\bar\rho}_I}
=-1-\frac{F_I''}{3F_I'}=-0.354113295\quad\text{today}.
\]

It is not the propagation speed in this clock-dependent fluid. Explicit time-state dependence permits nonadiabatic pressure:

\[
\delta p_I=c_s^2\delta\rho_I
+(\dot{\bar p}_I-c_s^2\dot{\bar\rho}_I)\pi.
\]

Therefore the negative background slope is not, on its own, a gradient-instability diagnosis. In an exact de Sitter limit the minimal clock kinetic term vanishes; a finite \(\mathcal C_2\) with vanishing gradient term requires a fresh derivative-expansion/strong-coupling analysis, not an extrapolated cold component.

## 6. Where the full covariance response enters

The background fixes \(\mathcal K,\mathcal V\); it leaves \(\mathcal C_2\) open. Within this chosen local action, the off-background density susceptibility at fixed clock is

\[
\left.\frac{\partial\rho_I}{\partial X}\right|_{\tau,X=1}
=\mathcal K+2\mathcal C_2,
\qquad
\boxed{\mathcal C_2=\frac12\left[
\left.\frac{\partial\rho_I}{\partial X}\right|_{\tau,X=1}-\mathcal K\right].}
\]

This is the coefficient to match. The derivative is the local action coefficient in the specified clock variables. It is not automatically the total on-shell density response after the clock, gravity and other fields have relaxed. Matching must preserve metric contact terms, gauge/clock choices, constraints and the same energy-reference prescription.

For a quadratic coarse observable \(\hat O_A=\tfrac12\hat z^T V_A\hat z\), its covariance contribution is

\[
\langle O_A\rangle=\tfrac12\operatorname{tr}(V_A\Sigma),\qquad
\delta\langle O_A\rangle=\tfrac12\operatorname{tr}(\delta V_A\Sigma+V_A\delta\Sigma).
\]

The WEB-026 full-matrix transport supplies \(\delta\Sigma\) once its vertices and initial state are specified. The first term is an explicit vertex/contact contribution. A metric-dependent volume or reference term contributes as well, even when it cancels from the normalized state. Both terms and the reference contribution are needed for a conserved metric response. None may be replaced by isolated diagonal entries \(N_{jj},M_{jj}\).

The next matching experiment is therefore well specified: perturb the coarse clock-lapse invariant \(X\), compute the full density and pressure response using the same metric vertices and conserved stress, separate the local coefficient from propagated modes, and test whether one \(\mathcal C_2\) reproduces both channels. If the response has important frequency dependence, memory or dissipation, retain the corresponding retarded kernel and noise instead of forcing it into a single real local number. The earlier causal-memory integral remains relevant in that case. Decoherence history affects the state/kernel; its survival fraction is not an automatic multiplier of \(\mathcal C_2\) or the full covariance.

This study has not identified \(\tau\) or physical spatial wavenumber with an internal spectral label. It establishes the macroscopic matching target without making that unsupported identification.

## 7. Consequences for lensing and the missing-mass target

For this minimal constant-\(G\) action and vanishing anisotropic stress from the other components, the linear gravitational slip vanishes: \(\Phi=\Psi\). The clock component can affect the lensing potential through its actual density and momentum perturbations. In the usual subhorizon comoving-density Poisson form,

\[
-\frac{k^2}{a^2}(\Phi+\Psi)
=8\pi G\sum_A\delta\rho_A^{\rm com}.
\]

This does not predict \(\delta\rho_I^{\rm com}\). That quantity requires \(\mathcal C_2\), initial perturbations and the coupled evolution. The small background enthalpy \(\bar\rho_I+\bar p_I=2\mathcal K\) also means that a low sound speed alone is not a missing-mass normalization. No 2/3 share or cluster map has been inferred.

The construction leaves the retained matter term in \(H(a)\) untouched. It is not a replacement for that component and does not claim to remove a fitted matter density. Additional curvature, clock-gradient, shear or memory operators can change the scalar response and slip; they require their own matching and are outside this expansion-first calculation.

## 8. Executed verification

Fourteen symbolic identities pass, including independent lapse/scale variation, the background matching, the clock conservation equation, the principal quadratic action, and cancellation of an energy offset from a normalized state.

| Independent numerical check | Maximum absolute residual |
|---|---:|
| Tensor stress vs finite variations of the determinant action, 12 metric directions | 5.11 × 10⁻¹¹ |
| Linear density stress vs exact perturbed mixed tensor | 1.70 × 10⁻¹¹ |
| Linear momentum stress vs exact perturbed mixed tensor | 1.10 × 10⁻¹³ |
| First derivative of \(F_I\), analytic vs five-point difference | 2.04 × 10⁻¹³ |
| Second derivative of \(F_I\), analytic vs five-point difference | 1.98 × 10⁻⁹ |
| Background conservation over 201 samples | 3.30 × 10⁻¹⁶ |
| Retained dimensionless Friedmann constraint | 4.11 × 10⁻¹³ |

Units and control settings are recorded in the code and results. The action/tensor variation controls use arbitrary dimensionless values to exercise all terms; the background evaluation uses the inherited active-theory adapter unchanged. Negative-kinetic and degenerate choices are explicitly rejected as controls. These checks do not substitute for solving the coupled cosmological perturbations or matching the native response coefficient.

## References and continuation

1. G. Gubitosi, F. Piazza and F. Vernizzi, *The Effective Field Theory of Dark Energy*, JCAP 02 (2013) 032, [arXiv:1210.0201](https://arxiv.org/abs/1210.0201), especially §§2.2–2.3 and 4.1. Establishes the separation between background coefficients and operators first entering the perturbations.
2. J. Garriga and V. F. Mukhanov, *Perturbations in k-inflation*, Phys. Lett. B 458 (1999) 219–225, [arXiv:hep-th/9904176](https://arxiv.org/abs/hep-th/9904176). Scalar-fluid stress and sound speed; its signature and factor-1/2 convention for X differ from those used here.

The background and full-matrix conventions are inherited from corrected WEB-026. WEB-015's proof that homogeneous dynamics cannot fix all spatial coefficients remains active. Those derivations and the unchanged numerical background adapter are included with source hashes.

Next finite target: match the scalar clock-lapse density and pressure response to the full weighted covariance/contact response, then evolve that matched scalar sector with the Einstein constraints. Introduce shear only after the expansion/scalar matching is established. Rev16.3 has not been incorporated into this package.
