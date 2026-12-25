# IHD-WEB-028 — Joint metric-response matching and the expansion channel

Continuation of WEB-027 · Coarse macroscopic description · Expansion before shear

## Result

The inherited covariance response does not match a single compression coefficient \(\mathcal C_2\). Once the explicit metric contact is included, the stationary reference gives a **joint lapse–expansion response of rank one**. Its local limit depends on the perturbation of the physical expansion rate. Assigning its lapse entry alone to \(\mathcal C_2\) would discard equally large expansion and mixed entries and misidentify the sign.

The result identifies a conditional expansion-trace operator that preserves the previously matched background. It does not determine the native \(\mathcal C_2\), a physical density normalization, or a cluster amplitude. The actual evolving WEB-026 preparation is also tested with a compact metric pulse; its response persists after the probe has ended, so the earlier causal-memory description remains relevant.

## 1. The two independent geometric probes

Use signature \((-+++)\), \(c=\hbar=1\). At a reference geometry let \(n\) be the lapse and \(h=\dot a/a\) the coordinate expansion rate. The physical rate is \(H=h/n\). Parameterize the two probes by

\[
n=1+\eta,\qquad h=\bar H(1+\xi).
\]

At first order,

\[
\boxed{\delta H=\bar H(\xi-\eta).}
\]

The two probe amplitudes are dimensionless. For the local velocity Hessian, hold the instantaneous scale factor, canonical variables and preparation prescription fixed. An arbitrary history of \(a(t)\) also changes the volume, explicit scale-factor vertices and boundary terms. Those terms are not discarded from a full stress calculation; they are outside this particular two-velocity Hessian.

WEB-027's local clock action, on \(\tau=t\), gives

\[
L_I=VnP_I(\tau,n^{-2}),\qquad
\left.\frac1V\frac{\partial^2L_I}{\partial\eta^2}\right|_0
=2\mathcal K+4\mathcal C_2.
\]

It has no dependence on \(\xi\), hence both its mixed and expansion Hessians vanish. Matching its lapse entry alone is therefore insufficient: a nonzero expansion block signals an additional operator. This is consistent with the broader clock effective-action organization [1].

## 2. Full covariance response plus explicit metric contact

For \(\hat z=(\hat Q,\hat P)^T\), use a zero-mean Gaussian state and a quadratic Hamiltonian

\[
\hat H(f)=\tfrac12\hat z^T G(f)\hat z,
\quad \Sigma_{ab}=\tfrac12\langle\{\hat z_a,\hat z_b\}\rangle.
\]

Let \(\delta\hat H=-f_A\hat O_A\), where \(\hat O_A=\tfrac12\hat z^T V_A\hat z\). On a stationary reference, \(A_0=JG_0\), and the causal covariance tangent obeys

\[
\dot{\delta\Sigma}=A_0\delta\Sigma+\delta\Sigma A_0^T
-f_A[J V_A\Sigma+\Sigma(JV_A)^T].
\]

This equation retains the entire covariance matrix, including every normal and pair channel. The corresponding ordered two-time covariance and connected quadratic correlator are

\[
W(t)=e^{JG_0t}(\Sigma+iJ/2),\qquad
K_{AB}(t)=\tfrac12\operatorname{tr}[V_AW(t)V_BW(t)^T].
\]

The last transpose is ordinary, not Hermitian. The retarded susceptibility is

\[
\boxed{\chi^R_{AB}(t)=-2\Theta(t)\operatorname{Im}K_{AB}(t).}
\]

The metric response has a second contribution:

\[
\boxed{\mathscr R^R_{AB}
=-\left\langle\frac{\partial^2\hat H}{\partial f_A\partial f_B}\right\rangle
+\chi^R_{AB}.}
\]

The first term is the explicit metric contact. Volume/reference terms and any other sectors must be included when present. This expression is the response of the chosen finite action, not a license to add a freely normalized stress. A causal influence action uses forward/backward histories; the symmetric noise and retarded response are distinct objects [2].

## 3. Apply the inherited expansion-dependent dispersion

The canonical lapse Hamiltonian is

\[
\hat H_n=\frac n2\sum_j[\hat P_j^2+F_j(a,h/n)\hat Q_j^2],
\qquad
F_j=u_j+\frac{W(H)}{u_j},
\]

\[
u_j=(q_j/a)^2,\qquad W=4\alpha H^2+4H^4.
\]

The numerical expressions use the inherited \(H_0=1\) convention. The q labels are retained internal labels; this calculation does not turn them into physical three-dimensional Fourier momenta.

At \(n=1,h=\bar H\), the conjugate operators are

\[
\hat O_\eta=-\tfrac12\sum_j[\hat P_j^2+(F_j-HF_{j,H})\hat Q_j^2],
\]

\[
\hat O_\xi=-\frac H2\sum_jF_{j,H}\hat Q_j^2,
\qquad \hat O_\eta+\hat O_\xi=-\hat H_0.
\]

Take a specified stationary Gaussian reference with positive invariant weights \(\mu_j\) and frequencies \(\omega_j=\sqrt{F_j}\). It has \(X_j=\mu_j/\omega_j\), \(Z_j=\mu_j\omega_j\), and no pair covariance in its own normal basis. The retained weights satisfy the quantum uncertainty condition \(\mu_j\ge1/2\) in the stated units. This is a reference for the stationary response test. It is not the actual evolved squeezed state reset to equilibrium; that history is tested separately below.

In the Fourier convention \(e^{-i\Omega t}\), the exact pair-channel susceptibility is

\[
\chi(\Omega)=\sum_j\frac{\mu_j(HF_{j,H})^2}
{\omega_j[4\omega_j^2-(\Omega+i0^+)^2]}.
\]

The contact magnitude is

\[
D=\sum_j\frac{\mu_jH^2F_{j,HH}}{2\omega_j}.
\]

The complete two-channel response is

\[
\boxed{\mathscr R^R(\Omega)
=[\chi(\Omega)-D]
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.}
\]

The null direction is \(\eta=\xi\), which leaves the physical expansion unchanged to first order. The negative mixed entries are essential. The conserved-energy channel has no retarded response in the stationary reference, but it can still have nonzero constant energy noise. A response null direction is not a declaration of zero fluctuations.

## 4. The static sign is fixed in this reference

Combining the two terms gives

\[
\boxed{\chi(0)-D=-H^2\sum_j\mu_j\omega_{j,HH}.}
\]

This is independently obtained by varying the adiabatic action

\[
L_{\rm ad}=-n\sum_j\mu_j\omega_j(a,h/n)
\]

at fixed mode weights. Its full lapse–expansion Hessian is precisely the matrix above at zero frequency. The fixed-weight response differs from an isothermal calculation that repopulates modes after each perturbation.

For the inherited dispersion,

\[
\omega_{HH}=\frac{2FF_{HH}-F_H^2}{4F^{3/2}},
\]

\[
\boxed{2FF_{HH}-F_H^2
=16\alpha+96H^2+
\frac{192\alpha H^4+128H^6}{u^2}>0}
\]

for the retained positive \(\alpha,H,u\). Therefore

\[
\boxed{\mathcal B_H\equiv\frac1V\sum_j\mu_j\omega_{j,HH}>0.}
\]

This sign holds for every positive weight in this stationary diagonal native reference. It does not establish the sign of arbitrary nonstationary or active-state response matrices.

The local quadratic contribution is

\[
\boxed{\Delta L^{(2)}=-\frac V2\mathcal B_H(\delta h-H\eta)^2.}
\]

If its lapse entry alone were assigned to WEB-027's \(2\mathcal K+4\mathcal C_2\), one would obtain a negative apparent kinetic coefficient. That assignment is invalid: it drops the nonzero mixed and expansion entries. It does not prove that the full original canonical model has a ghost.

## 5. A coarse expansion-trace operator reproduces this block

Let the normalized clock define

\[
u_\mu=-\nabla_\mu\tau/\sqrt X,\quad
\theta=\nabla_\mu u^\mu,\quad
\mathcal J=\theta/3-\bar H(\tau).
\]

The local operator

\[
\boxed{\Delta S_{\rm exp}=-\frac12\int d^4x\sqrt{-g}\,
\mathcal B_H(\tau)\mathcal J^2}
\]

has zero value and zero first variation on the matched background, where \(\mathcal J=0\). Its homogeneous quadratic block is the one found above. It is a conditional covariant extension of that block, not a unique full spatial completion. Other operators can remain invisible to the homogeneous test.

The coefficient \(\mathcal B_H\) has units of energy density times time squared, while \(\mathcal J\) has units of inverse time. It is dimensionally distinct from the energy-density coefficient \(\mathcal C_2\).

This involves the trace of expansion, not shear. In the Newtonian convention of WEB-027, with \(\tau=t+\pi\),

\[
\boxed{\delta\mathcal J=-\dot\Phi-H\Psi-\dot H\pi
-\frac{\nabla^2\pi}{3a^2}.}
\]

Thus the expansion term contributes both to the metric source and to spatial gradients. In the fixed-metric principal limit,

\[
\Delta S_{\pi}^{(2)}\supset
-\int dt\,d^3x\,a^3\frac{\mathcal B_H}{18a^4}(\nabla^2\pi)^2.
\]

For positive \(\mathcal B_H\), this is a positive quartic-gradient energy. Combined with WEB-027's fixed-metric scalar principal action, its formal dispersion is

\[
\Omega^2\simeq
\frac{\mathcal K}{\mathcal K+2\mathcal C_2}\frac{k^2}{a^2}
+\frac{\mathcal B_H}{18(\mathcal K+2\mathcal C_2)}\frac{k^4}{a^4}.
\]

This is not the final coupled cosmological dispersion: the lapse/shift constraints, metric mixing, other components and validity cutoff must be handled before asserting physical propagation or stability. The positive quartic term can add pressure support; it is not automatically a clustering enhancement.

The joint block also explains why density and pressure cannot be represented by a single local compression coefficient. For a homogeneous scale perturbation \(a\to ae^\zeta\), \(\delta h=\dot\zeta\). The quadratic expansion block alone gives

\[
\delta\rho_{\rm exp}=-\mathcal B_H H(\dot\zeta-H\eta),\qquad
\delta p_{\rm exp}=\frac1{3V}\frac{d}{dt}
[V\mathcal B_H(\dot\zeta-H\eta)].
\]

At \(\zeta=0\), the pressure contains a derivative of the lapse perturbation. A local \(P(\tau,X)\) term by itself gives \(\delta p=-2\mathcal K\eta\). The same \(\mathcal C_2\) cannot reproduce both structures.

## 6. Numerical stationary reference

Use the three original WEB-026 q labels and invariant weights, now evaluated in a declared stationary reference at \(a=1,H=1,V=1\):

\[
\mu=(0.9530747765,1.0943037597,0.9664972224),
\quad \omega=(2.705577909,2.285684762,2.647063322).
\]

| Contribution to the lapse action response | Value in reference units |
|---|---:|
| Retarded covariance, \(\chi(0)\) | +6.463813828 |
| Explicit metric contact, \(-D\) | −15.245551482 |
| Total | −8.781737654 |

The reference has \(\epsilon_{\rm can}=7.638230838\), so

\[
\mathcal B_H H^2/\epsilon_{\rm can}=1.149708334.
\]

This ratio is not a value normalized to the physical IHD floor. The physical mode measure, source identification and full action remain necessary for that normalization. No mode count or temperature has been tuned to a desired abundance.

The first pair pole is at \(\Omega=4.571369524H_0\). In this frozen reference, replacing the complete kernel by its zero-frequency value has less than 1% error only up to \(\Omega\simeq0.597171370H_0\); at \(\Omega=H_0\), the error is 2.8765%. This is a test of the reference kernel, not a bound on the actual evolving state.

## 7. Test the actual evolving preparation

The separate time-domain test starts from the original WEB-026 Gaussian preparation at \(z=3\), evolves the canonical covariance on the retained background and perturbs the lapse by

\[
n(N)=1+\lambda f(N),\quad
f(N)=\begin{cases}(1-r^2)^4,&|r|<1,\\0,&|r|\ge1,\end{cases}
\quad r=\frac{N+0.65}{0.2}.
\]

The pulse is exactly zero outside \(-0.85<N<-0.45\). Initial preparation is held fixed. The coordinate expansion history is held fixed while the physical rate changes to \(H_n=H/n\). The tangent generator is

\[
A_N=\frac nH J\begin{pmatrix}F(a,H/n)&0\\0&I\end{pmatrix},
\]

\[
\left.\partial_\lambda A_N\right|_0
=\frac fH J\begin{pmatrix}F-HF_H&0\\0&I\end{pmatrix}.
\]

Both the covariance and explicit density/pressure vertices are varied. The pressure includes the derivative of the lapse through \(dF_H/dt\). Central finite perturbations independently check the tangent result. No instantaneous Gibbs reset, fitted damping or invented reservoir is used.

The delivered `evolving_lapse_pulse.csv`, executed notebook and third figure give the complete density and pressure histories. Nonzero response after the pulse is zero means that the retained state still carries memory. If those variables are integrated out, that response must remain in a causal kernel. It cannot be encoded by a single instantaneous \(\mathcal C_2\) over arbitrary probe histories.

At the final event, after the pulse is exactly zero, the density and pressure responses per unit infinitesimal pulse amplitude, divided by the final unperturbed canonical density, are respectively −0.112641627 and −0.906065808. For the finite validation amplitude \(\lambda=5\times10^{-5}\), these correspond at linear order to approximately −5.63 × 10⁻⁶ and −4.53 × 10⁻⁵ of that reference density. They are not cosmological density fractions. The maximum tangent-vs-finite errors are 1.12 × 10⁻⁸ for covariance, 2.11 × 10⁻⁶ for density, and 1.23 × 10⁻⁵ for pressure in the raw reference units.

## 8. Verification and what is now determined

Seven symbolic identities verify the joint Hessian, null direction, positive native spectral curvature, exact covariance/contact combination, the single-clock comparison and the zero lapse curvature of a true constant vacuum term.

Independent numerical checks compare the full covariance resolvent with the analytic kernel, preserve it under a dense symplectic change of basis, compare Wick contraction with the tangent response, and finite-difference the adiabatic action. The transformation mixes coordinates and momenta; the check does not silently restrict the state representation to diagonal \(\mathsf N,\mathsf M\).

The stationary checks give maximum errors of 3.56 × 10⁻¹⁵ for the matrix resolvent, 2.40 × 10⁻¹³ under the dense canonical change of basis, 1.38 × 10⁻¹¹ for the Wick time kernel, and 3.39 × 10⁻⁷ for the independent finite action Hessian. Exact time-domain tangent errors and final pulse responses are recorded in `results.json`.

The matching outcome is specific:

- The background coefficients \(\mathcal K,\mathcal V\) from WEB-027 remain unchanged.
- The inherited stationary expansion response determines a conditional \(\mathcal B_H\) and its frequency-dependent kernel, with a necessary explicit contact term.
- That response cannot supply \(\mathcal C_2\) by identifying just the lapse diagonal.
- An expansion-trace operator reproduces the local joint block and has spatial consequences that must be constraint-reduced.
- Physical \(\mathcal C_2\), the full spatial normalization and a lensing amplitude remain undetermined. The small-sound-speed examples in WEB-027 remain examples, not selected IHD parameters.

The next finite calculation is the constraint reduction of the clock action with this expansion-trace response retained, testing density, momentum and pressure together. Use the two-time kernel where the local approximation fails. Do not add shear or normalize to a missing-mass fraction before that test.

## References and reproducibility

1. G. Gubitosi, F. Piazza and F. Vernizzi, *The Effective Field Theory of Dark Energy*, [arXiv:1210.0201](https://arxiv.org/abs/1210.0201), especially the background/quadratic operator separation and extrinsic-curvature operators. Supplies the standard effective-action organization; the native dispersion and numerical evaluation here are the inherited IHD controls.
2. B. L. Hu and E. Verdaguer, *Stochastic Gravity: A Primer with Applications*, [arXiv:gr-qc/0211090](https://arxiv.org/abs/gr-qc/0211090). Causal response and symmetric stress noise are distinct parts of an influence description. The finite Gaussian covariance identities used here are independently checked.

Immediate ancestry: WEB-027's coarse action, WEB-018's weighted metric response, MEM-005's stress/noise conventions, and the exact WEB-026/027 numerical inputs. Preserved copies and hashes are included. The current calculation is macroscopic and finite; it does not require a microscopic origin. Rev16.3 has not been incorporated.
