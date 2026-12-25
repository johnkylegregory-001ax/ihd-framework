# IHD-WEB-029 — Constraint reduction and the causal expansion response

Continuation of WEB-028 · Coarse cosmological description · Expansion before shear

## Result and scope

The conditional expansion-trace operator from WEB-028 has a density, momentum and pressure response tied together by metric variation. Its density and momentum cancel in the gauge-invariant combination that directly sources the scalar gravitational potential:

\[
\boxed{\delta\rho_{\rm exp}-3Hq_{\rm exp}=0.}
\]

This is a restriction on this particular operator at linear order, not a statement that it cannot affect gravity. It changes the clock dynamics and therefore can change the remaining density source and the lensing potential indirectly. It cannot be counted as an independent extra Poisson density while omitting its momentum response.

The clock/metric constraints are reduced below with the retained matter and radiation background present. An independent single-clock action reduction establishes a positive local kinetic coefficient when the declared coefficients are positive. A separate exact flat-background control exhibits a Jeans growth band despite positive quartic spatial stiffness. The causal response is retained as a Volterra equation, with an auxiliary-state realization of the inherited stationary spectral shape used as a reproducibility control.

The physical \(\mathcal C_2\), the physical normalization and time/space dependence of \(\mathcal B_H\), initial cosmological perturbations and a lensing amplitude are not selected here. No matter abundance is removed or fitted. All numerical choices for these open coefficients are labeled controls. The stationary kernel is not substituted for the actual evolving two-time response.

## 1. Action, units and perturbation conventions

Use \(c=\hbar=1\), signature \((-+++)\), constant \(M^2=(8\pi G)^{-1}\), and

\[
S=\int\!\sqrt{-g}\,d^4x\left[\frac{M^2R}{2}
-\mathcal V(\tau)+\mathcal K(\tau)X
+\frac{\mathcal C_2(\tau)}2(X-1)^2
-\frac{B(\tau)}2\mathcal J^2\right]+S_o,
\]

\[
X=-g^{\mu\nu}\nabla_\mu\tau\nabla_\nu\tau,\quad
u_\mu=-\nabla_\mu\tau/\sqrt X,\quad
\mathcal J=\nabla_\mu u^\mu/3-\bar H(\tau).
\]

Here \(B=\mathcal B_H\), and \(\mathcal A=\mathcal K+2\mathcal C_2\). The clock background is \(\tau=t\), so \(\bar X=1\) and \(\bar{\mathcal J}=0\). There is no factor of one half in \(X\). The expansion term leaves the matched background and its first metric variation unchanged. This is one candidate within the standard effective-action organization [1,2], not a uniquely determined spatial completion of the finite covariance model.

\(\mathcal A,\mathcal K,\mathcal C_2\) have energy-density units; \(B\) and \(M^2\) have energy-density times time-squared units. With Newtonian potentials,

\[
ds^2=-(1+2\Psi)dt^2+a^2(1-2\Phi)d\mathbf x^2,\qquad \tau=t+\pi,
\]

define the physical spatial wavenumber \(\kappa=k/a\) and

\[
v=\dot\pi-\Psi,\quad Y=\dot\Phi+H\Psi,\quad
J\equiv\delta\mathcal J=-Y+\left(\frac{\kappa^2}{3}-\dot H\right)\pi.
\]

This spatial \(k\) is not any of the inherited internal \(q_j\) labels. Define the momentum potential by \(\delta T^0{}_i=\partial_i q\). For clarity write \(U=BJ\) in the local limit; \(U\) has energy-density times time units.

## 2. Vary density, momentum and pressure together

Keep the scalar shift during variation and set it to zero afterward. With \(g_{0i}=\partial_i\beta\), the expansion perturbation contains \(-\nabla^2\beta/(3a^2)\). The lapse variation gives density; the shift variation fixes the sign and normalization of momentum. Variation of the spatial trace gives pressure, including the time derivative of the coefficient.

\[
\boxed{\delta\rho_{\rm exp}=-HU,\qquad
q_{\rm exp}=-\frac U3,\qquad
\delta p_{\rm exp}=\frac{\dot U+3HU}{3}.}
\]

There is no linear anisotropic stress from this trace-square operator on the matched background. A trace-free spatial metric variation has no linear contribution to \(J\). The original minimal clock also has no such stress. This does not set the anisotropic stress of unspecified additional species to zero.

The expansion part obeys the momentum identity

\[
\dot q_{\rm exp}+3Hq_{\rm exp}+\delta p_{\rm exp}=0.
\]

Its energy residual is instead

\[
\delta\dot\rho_{\rm exp}+3H(\delta\rho_{\rm exp}+\delta p_{\rm exp})
-\kappa^2q_{\rm exp}
=\left(\frac{\kappa^2}{3}-\dot H\right)U.
\]

This term is balanced by the clock equation. The expansion operator is not an independently conserved dust fluid.

Adding WEB-027's clock source gives

\[
\boxed{\begin{aligned}
\delta\rho_I&=\dot{\bar\rho}_I\pi+2\mathcal A v-HU,\\
q_I&=-2\mathcal K\pi-U/3,\\
\delta p_I&=\dot{\bar p}_I\pi+2\mathcal K v+(\dot U+3HU)/3.
\end{aligned}}
\]

Using \(\dot{\bar\rho}_I=-6H\mathcal K\), the full IHD comoving density perturbation is

\[
\boxed{\Delta_I\equiv\delta\rho_I-3Hq_I=2\mathcal A v.}
\]

Both \(J\) and \(v\) are gauge invariant at linear order for the stated background. In particular, the cancellation is not a consequence of discarding a gauge-dependent density by hand.

## 3. Reduce the gravitational constraints with other components retained

The scalar Einstein constraints are

\[
\kappa^2\Phi+3HY=-\frac{\delta\rho_I+\delta\rho_o}{2M^2},\qquad
Y=-\frac{q_I+q_o}{2M^2}.
\]

Define \(\Delta_o=\delta\rho_o-3Hq_o\). Combining the constraints gives

\[
\boxed{-2M^2\kappa^2\Phi=2\mathcal A v+\Delta_o.}
\]

Thus, for \(\mathcal A\ne0\),

\[
\boxed{\begin{aligned}
\dot\pi&=\Psi-\frac{M^2\kappa^2\Phi+\Delta_o/2}{\mathcal A},\\
\dot\Phi&=-H\Psi+\frac{\mathcal K\pi+U/6-q_o/2}{M^2}.
\end{aligned}}
\]

These equations have not dropped the other matter perturbations. With zero total scalar anisotropic stress, \(\Psi=\Phi\). Otherwise the additional stress supplies the slip relation.

The retained background satisfies

\[
-2M^2\dot H=2\mathcal K+\bar\rho_o+\bar p_o.
\]

Use this identity in the definition of \(J\) to obtain

\[
\boxed{J=\mathcal S_k-\frac{U}{6M^2},\qquad
\mathcal S_k=\left[\frac{\kappa^2}{3}
+\frac{\bar\rho_o+\bar p_o}{2M^2}\right]\pi
+\frac{q_o}{2M^2}.}
\]

For a local coefficient \(U=BJ\),

\[
\boxed{U=B_{\rm eff}\mathcal S_k,\qquad
B_{\rm eff}=\frac{B}{1+B/(6M^2)}.}
\]

This denominator comes from the metric momentum constraint. It is not a new fit or a renormalization of the measured Newton constant. It also shows why the fixed-metric quartic coefficient from WEB-028 is not the complete gravitational result.

For separately conserved perfect components \(o\), the accompanying equations are

\[
\delta\dot\rho_o=-3H(\delta\rho_o+\delta p_o)
+3(\bar\rho_o+\bar p_o)\dot\Phi+\kappa^2q_o,
\]

\[
\dot q_o=-3Hq_o-\delta p_o-(\bar\rho_o+\bar p_o)\Psi.
\]

Apply these equations species by species; they are not a substitute for a Boltzmann hierarchy where free streaming is relevant. Dust and perfect radiation are used only in the finite consistency controls here.

The remaining clock energy equation, also useful as an independent check, is

\[
\boxed{2\mathcal A\dot v+2(\dot{\mathcal A}+3H\mathcal A)v
+6\mathcal KJ+\left(\frac{\kappa^2}{3}-\dot H\right)U=0.}
\]

The spatial Einstein trace and this equation are satisfied by the reduced constrained evolution, as checked independently below. At nonzero \(k\), the spatial momentum identity and Einstein identities enforce this consistency. The exactly homogeneous mode is a separate background/gauge problem; do not divide its Poisson constraint by \(k^2\).

## 4. Independent action reduction and the stability distinction

As an analytic control, consider a self-consistent universe containing only the clock, so \(-M^2\dot H=\mathcal K\). This control must not be evaluated on the retained matter-containing background while forgetting matter perturbations.

In unitary gauge use lapse perturbation \(n\), curvature \(\zeta\), and scalar shift divergence \(s=\nabla^2\beta/a^2\). After background equations and integrations by parts, the quadratic action for one Fourier mode is

\[
\frac{L^{(2)}}{a^3}=-3M^2(\dot\zeta-Hn)^2+\mathcal A n^2
+2M^2(\dot\zeta-Hn)s+M^2\kappa^2\zeta^2
+2M^2\kappa^2n\zeta-\frac B2(\dot\zeta-Hn-s/3)^2.
\]

For \(B>0\), solving the shift and lapse constraints gives

\[
\mathcal D=3M^2+\frac{18M^4}{B},\quad
s=3\left(1+\frac{6M^2}{B}\right)(\dot\zeta-Hn),\quad
n=\frac{\mathcal D H\dot\zeta-M^2\kappa^2\zeta}{\mathcal A+\mathcal D H^2}.
\]

Define

\[
Q=\frac{\mathcal D\mathcal A}{\mathcal A+\mathcal D H^2},\quad
F=\frac{\mathcal D HM^2}{\mathcal A+\mathcal D H^2},\quad
C_4=\frac{M^4}{\mathcal A+\mathcal D H^2},\quad
G=\frac1a\frac{d(aF)}{dt}-M^2.
\]

The reduced action and its mode equation are

\[
\boxed{S^{(2)}=\int\!dt\,d^3k\,a^3
[Q|\dot\zeta|^2-G\kappa^2|\zeta|^2-C_4\kappa^4|\zeta|^2],}
\]

\[
\ddot\zeta+(3H+\dot Q/Q)\dot\zeta
+\frac{G\kappa^2+C_4\kappa^4}{Q}\zeta=0.
\]

For \(\mathcal A>0,B>0\), both \(Q>0\) and \(C_4>0\). The sign and time dependence of \(G\) still matter. There is no general stability conclusion from a single entry of the uneliminated metric Hessian. As \(B\to0\), for \(H\ne0\), \(Q\to\mathcal A/H^2\), \(G\to\mathcal K/H^2\), and \(C_4\to0\), reproducing the minimal-clock result.

An especially transparent exact control has \(H=\mathcal K=\mathcal V=0\), \(\mathcal A=2\mathcal C_2>0\), and constant \(B>0\). This is a flat-background clock solution, not the IHD cosmological background. The dispersion is

\[
\boxed{\omega^2=\frac{B_{\rm eff}}{18\mathcal A}\kappa^4
-\frac{B_{\rm eff}}{18M^2}\kappa^2.}
\]

It has a Jeans growth band \(0<\kappa^2<\mathcal A/M^2\), with

\[
\kappa_J^2=\frac{\mathcal A}{M^2},\qquad
\Gamma_{\max}^2=\frac{B_{\rm eff}\mathcal A}{72M^4},\qquad
\kappa_{\max}^2=\frac{\mathcal A}{2M^2}.
\]

This recovers the familiar gravitational mixing mechanism of higher-gradient clock effective theories [3]; it is not a new microscopic model or an independently discovered observational effect. Cosmological expansion, time-dependent coefficients, matter, the causal kernel and the effective description's cutoff must be included before deciding whether any such growth is allowed, useful for structure formation, or too rapid.

## 5. Preserve the causal response through the constraints

If a trace-channel completion has a retarded kernel, write its response as

\[
U(t,k)=U_{\rm init}(t,k)+\int_{t_i}^{t}\!dt'\,
\mathcal B^R(t,t';k)J(t',k).
\]

The time measure and any volume factors are included in the kernel definition. An instantaneous contact is a delta-function part. \(U_{\rm init}\) denotes a specified initial-state response; it is not an arbitrary extra density. Inserting the momentum constraint produces the causal equation

\[
\boxed{U(t,k)=U_{\rm init}(t,k)+\int_{t_i}^{t}\!dt'\,
\mathcal B^R(t,t';k)
\left[\mathcal S_k(t')-\frac{U(t',k)}{6M^2}\right].}
\]

The density/momentum cancellation and the pressure derivative still hold for this same trace-channel structure. A causal influence formulation or explicit retained state variables implements it; a symmetric single-history nonlocal action does not by itself impose retarded evolution.

Only on a stationary reference can this be reduced to

\[
\boxed{B^R_{\rm eff}(\omega,k)=
\frac{B^R(\omega,k)}{1+B^R(\omega,k)/(6M^2)}.}
\]

This is the frequency-dependent version of the local denominator. A time-dependent kernel must be solved as a causal operator equation rather than by substituting an instantaneous Fourier spectrum.

For the inherited frozen shape,

\[
B^R(\omega)=D-\sum_j\frac{c_j}{\nu_j^2-(\omega+i0^+)^2},
\qquad c_j>0,\quad\nu_j=2\omega_j,
\]

an equivalent retained-state system is

\[
\ddot x_j+\nu_j^2x_j=c_jJ,\quad U=DJ-\sum_jx_j,\quad
J=\frac{\mathcal S_k+\sum_jx_j/(6M^2)}{1+D/(6M^2)}.
\]

With specified initial \(x_j,\dot x_j\), this preserves the memory without an equilibrium reset or an invented damping rate. It is checked against the independent frequency-domain resolvent.

The homogeneous WEB-028 matching did not determine spatial \(k\) dependence, every metric vertex, or a unique two-time kernel on the evolving state. The Volterra equation is the causal completion of the *declared trace channel*. Additional independent channels must be added if the full spatial matching requires them. The pulse response of the original canonical model cannot simply be relabeled as this entire covariant stress.

## 6. Executed checks and numerical controls

All 19 symbolic identities pass: the stress vertices, two conservation identities, Poisson cancellation, full clock equation, matter-inclusive momentum constraint, local response denominator, independent lapse/shift elimination, minimal limits and exact flat-space Jeans relations.

The reduced-action coefficients are independently verified by a numerical Schur complement of the original lapse/shift quadratic form in 25 random positive parameter configurations. Maximum absolute error: \(1.43\times10^{-14}\).

The retained active-theory background is unchanged:

\[
\Omega_{m0}=0.307546469,\quad \Omega_{r0}=0.00009,\quad
\alpha=0.7057919938836978,\quad L_{\log}=73.947406464.
\]

In numerical units \(M^2=H_0=1\), its Friedmann equation implies \(\epsilon_I=3\alpha\). Today \(\mathcal K=0.0022581810324698195\) and \(\dot H=-0.4637578845324698\). This is the background normalization, not a determination of the response coefficient \(B\).

Six local consistency controls use \(\mathcal C_2/\mathcal K=4.5\), \(B/M^2\in\{0,0.1,1\}\), and \(k/H_0\in\{0.3,3\}\). Dust and perfect radiation are propagated from \(z=3\) to the present with the clock and metric. The initial potential is \(-10^{-6}\), initial clock and fluid momenta vanish, and \(\delta\rho_m=-2\kappa_i^2\Phi_i\). These are finite, constraint-compatible seeds, not selected adiabatic growing-mode initial conditions.

Across these controls the largest normalized algebraic residual is \(2.04\times10^{-14}\). Independent five-point derivatives of the integrated histories test the clock equation and spatial Einstein trace; maximum normalized errors are respectively \(1.77\times10^{-8}\) and \(3.49\times10^{-7}\). No displayed control is a physical IHD growth forecast; in particular the local coefficient has not been justified over the entire frequency content of these histories. The test checks the equations of the declared local action.

The separate stationary memory control uses the WEB-028 spectral shape scaled to the explicitly arbitrary value \(B(0)/M^2=0.1\). Its constrained static response is \(0.0983606557377049M^2\). The auxiliary-state and frequency-domain calculations agree to \(1.12\times10^{-16}\). A compact source pulse ends at reference time 1.5, while the retained-state response continues afterward. The lowest pair frequency changes from 4.571369524 to 4.564425262 in the reference units. These are diagnostic frequencies, not a cosmological timescale prediction.

## 7. What closes and what is next

The missing metric momentum vertex is now explicit. Density, momentum and pressure follow from the same expansion operator, and the gravitational constraints can be solved without discarding the retained matter background. The cancellation excludes treating this trace term as an independently adjustable missing-mass density. The coupled action also separates positive kinetic energy from possible gravitational Jeans growth.

The next finite matching target is the **irreducible clock-rest density response** \(2\mathcal A v\), together with the independent spatial/memory channels. A useful discriminating experiment is a finite-wavenumber lapse/shift/clock probe that holds \(J\) fixed while varying \(v\); this isolates compression from the expansion response that contaminated the earlier single-lapse inference. It requires a specified physical spatial measure and state transport law. Those cannot be manufactured by identifying an internal \(q_j\) with a cosmological \(k\).

Once that input is fixed, the equations above determine the conditional transfer functions and lensing potential \(\Phi+\Psi\). Until then, the task is coefficient and state matching, not an abundance fit. Shear remains a later step; Rev 16.3 has not been incorporated.

## References and reproducibility

1. G. Gubitosi, F. Piazza and F. Vernizzi, *The Effective Field Theory of Dark Energy*, [arXiv:1210.0201](https://arxiv.org/abs/1210.0201). Background/quadratic operator organization, clock and metric mixing, expansion operators.
2. C. Cheung et al., *The Effective Field Theory of Inflation*, [arXiv:0709.0293](https://arxiv.org/abs/0709.0293). Unitary-gauge lapse and extrinsic-curvature operators; restoration of the scalar clock.
3. N. Arkani-Hamed et al., *Ghost Condensation and a Consistent Infrared Modification of Gravity*, [arXiv:hep-th/0312099](https://arxiv.org/abs/hep-th/0312099), especially section 7. Gravitational mixing and a long-wavelength Jeans band in a higher-gradient clock theory. Used as a structural check, not as an identification of IHD with that model.

The package includes this report, the executed notebook, standalone Python, inherited inputs with hashes, tabulated consistency controls, a retained-state pulse, individual PNGs, an environment record and a checksum manifest. The code reruns locally without network access.
