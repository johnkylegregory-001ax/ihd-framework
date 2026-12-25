# IHD-WEB-015 — Spatial stiffness, metric mixing, and the joint lensing test

Information Horizon Dynamics · 10 December 2026 (Pacific)

**Outcome.** The inherited IHD homogeneous action does not determine a unique spatial-gradient or metric-mixing coefficient. We exhibit explicit clock-based spatial operators proving that ambiguity, give the constraint-reduction prescription that a native action must satisfy, and execute a complete covariant curvature-mixing benchmark. In that benchmark the same coupling changes the scalar kinetic normalization and response range, produces a conserved linear metric source, and enhances nonrelativistic motion. Its direct contribution cancels from the lensing potential for a fixed matter source. It therefore does not supply the joint missing-mass response sought here. This is a result about a specified standard scalar–tensor control, not an exclusion of IHD or a newly established IHD field theory.

## 1. What can actually be inherited

WEB-014 recovered Revision 9.1's energy-to-internal-coordinate map and showed that the collective spatial range requires a gradient coefficient. It also established that the minimally coupled mismatch field has no linear stress about exact stationary matching. The present task is to determine what geometry can add.

Revision 10.1, the Einstein/Relativity closure, pp. 32–33 of the retrieved PDF, explicitly describes its Einstein–Hilbert + matter + IHD action as schematic. It requires metric variation of the inertia, measure, and interaction sector, and states that its illustrative sourced scalar equation must not replace the canonical mismatch dynamics. SPR-001 already demonstrated a lapse-gradient ambiguity; SPR-002's direct inverse-Laplacian physical promotion failed its finite-propagation test. Those boundaries remain in place.

Accordingly, we cannot label a convenient scalar–tensor action as the native IHD action. We can derive the coefficient relations and observables of a declared action, test them, and identify exactly what a native completion must improve.

## 2. Explicit spatial terms invisible to the homogeneous equations

Let a dynamical clock chi define a unit timelike normal n_mu and spatial projector h^{mu nu}=g^{mu nu}+n^mu n^nu, using c=1 and signature (-+++). Write D_mu phi=h_mu^nu grad_nu phi, acceleration a_mu=n^nu grad_nu n_mu, and intrinsic slice curvature R3. Consider the additional terms

\[
\Delta S=\int d^4x\sqrt{-g}\left[
-\frac{\delta Y(\chi)}2D_\mu\varphi D^\mu\varphi
+B(\chi)D_\mu\varphi\,a^\mu
+C(\chi)\varphi\,{}^{(3)}R\right].
\]

On spatially flat FLRW with homogeneous clock, lapse and mismatch, all three terms vanish for every homogeneous history. They therefore cannot be selected by homogeneous mode frequencies, work histories, or homogeneous metric derivatives.

In clock-unitary coordinates set N=1+nu and h_ij=a² exp(2 zeta) delta_ij. At first order a_i=partial_i nu and R3=-4 a^-2 laplacian zeta. About zero mismatch, the quadratic addition is

\[
\Delta S^{(2)}=\int dt\,d^3x\,a\left[
-\frac{\delta Y}2(\nabla\varphi)^2
+B\nabla\varphi\cdot\nabla\nu
-4C\varphi\nabla^2\zeta\right].
\]

For a Fourier mode of comoving wavenumber K, its Hessian in the order (varphi,nu,zeta) is

\[
\boxed{\Delta\mathsf H=aK^2
\begin{pmatrix}
-\delta Y&B&4C\\
B&0&0\\
4C&0&0
\end{pmatrix}}.
\]

The B and C vertices generate linear constraint/stress variations proportional to the mismatch, even though the background action is unchanged. The Hessian is symmetric, as required for variations of one real local action, and every entry vanishes at K=0. The code checks these statements.

These operators demonstrate freedom, not physical admissibility for every choice of coefficients. Their complete clock equation, lapse/shift constraints, stability and propagation must be solved. A further exact mismatch-reflection symmetry could forbid the odd B and C terms. The unitary-gauge lapse nu must not be identified with the Newtonian potential without the appropriate clock/gauge treatment.

## 3. The native coefficient must be extracted after constraints

Suppose a fixed-gauge quadratic action has dynamical variables q and nondynamical variables n. Use the block form

\[
S^{(2)}=\frac12
\begin{pmatrix}q\\n\end{pmatrix}^{T}
\begin{pmatrix}D_{qq}&D_{qn}\\D_{nq}&D_{nn}\end{pmatrix}
\begin{pmatrix}q\\n\end{pmatrix}
-J_q^Tq-J_n^Tn.
\]

When D_nn is invertible on the constrained, gauge-fixed subspace, eliminating n gives

\[
\boxed{D_{\rm red}=D_{qq}-D_{qn}D_{nn}^{-1}D_{nq}},
\qquad
\boxed{J_{\rm red}=J_q-D_{qn}D_{nn}^{-1}J_n}.
\]

The code verifies this by direct substitution in a finite quadratic action. Propagating clock or metric modes must remain in q; this formula does not authorize eliminating them as algebraic constraints. Singular blocks require the correct constraint analysis rather than an arbitrary inverse.

For an isolated scalar response that admits a local analytic expansion, normalize its inverse-response equation as

\[
\mathcal D_{\rm phys}(\omega,k)
=\epsilon_{\rm eff}-Z_{\rm eff}\omega^2+Y_{\rm eff}k^2+\cdots.
\]

Then the static k² slope determines Y_eff and the real even frequency slope determines Z_eff. These are coefficients of the constrained response, not necessarily the coefficients read directly from the unreduced action. Memory, damping, nonanalytic spectra and additional light modes may prevent this simple expansion and require the full retarded matrix.

The gravitational source is simultaneously fixed by the mixed response and metric variation. A scalar propagation equation alone does not determine how Phi and Psi respond. The missing native input is the complete spatial action/state realization from which all these blocks can be computed, including the clock, contacts, measure and renormalization.

## 4. A fully specified curvature-mixing benchmark

To test the geometric route concretely, choose the standard local scalar–tensor control

\[
\boxed{S=\int d^4x\sqrt{-g}\left[
\frac{F(\varphi)}2R
-\frac Z2g^{\mu\nu}\partial_\mu\varphi\partial_\nu\varphi
-V(\varphi)\right]+S_m[g,\text{matter}]},
\]

\[
F(\varphi)=F_0+F_1\varphi,\qquad
V(\varphi)=\frac{\epsilon}{2}\varphi^2+O(\varphi^4).
\]

The quadratic potential is the small-mismatch form; using epsilon(cosh varphi-1) gives the same linear equations. Throughout this benchmark hbar=c=1, varphi is dimensionless, F0, F1 and Z have mass dimension 2, and epsilon has mass dimension 4. F1 is a new declared benchmark coefficient; it is neither occupation nor an inferred IHD constant. The numerical control uses arbitrary scaled units, without cosmological calibration.

Assume F0>0, Z>0, epsilon>0 and perturb about Minkowski with background varphi=0. Matter couples minimally to the Jordan metric. This Lorentz-covariant kinetic choice imposes equal temporal and spatial coefficients in c=1 units; it does not derive that property for a clock-dependent IHD medium. If exact varphi -> -varphi symmetry must also hold in the gravitational coupling, F1 would vanish, eliminating this linear mechanism.

Variation gives

\[
F G_{\mu\nu}=T^m_{\mu\nu}+T^{\varphi,\rm min}_{\mu\nu}
+\nabla_\mu\nabla_\nu F-g_{\mu\nu}\Box F,
\]

\[
Z\Box\varphi-V_{,\varphi}+\frac{F_1}{2}R=0.
\]

The minimal scalar stress is quadratic around this background. The nonminimal term supplies a linear metric source,

\[
\boxed{\delta T^{\rm mix}_{\mu\nu}
=F_1(\partial_\mu\partial_\nu-\eta_{\mu\nu}\Box)\delta\varphi}.
\]

Its flat-background divergence vanishes identically by commutation of derivatives. It is an effective source obtained by moving the nonminimal term to the right-hand side, not a separately added particle mass density. In a curved background the full coupled identities must be used.

## 5. Geometry changes the kinetic normalization and range together

Taking the trace of the linearized metric equation gives

\[
F_0R=-T_m+3F_1\Box\varphi.
\]

Substitution in the scalar equation yields

\[
\boxed{Z_{\rm eff}\Box\varphi-\epsilon\varphi
=\frac{F_1}{2F_0}T_m},\qquad
\boxed{Z_{\rm eff}=Z+\frac{3F_1^2}{2F_0}}.
\]

This is checked independently using the Einstein-frame kinetic coefficient at varphi=0. In this Lorentz-covariant control Y_eff=Z_eff in natural units. Therefore

\[
m_s^2=\frac{\epsilon}{Z_{\rm eff}},\qquad
\ell_{\rm eff}=\sqrt{\frac{Z_{\rm eff}}{\epsilon}},\qquad
\alpha_{\rm ST}=\frac{F_1^2}{2F_0Z_{\rm eff}}.
\]

The new alpha_ST is a dimensionless force-strength parameter for this benchmark; it is not the historical IHD alpha_I. For positive bare Z,

\[
0\le\alpha_{\rm ST}<\frac13,\qquad
\boxed{\alpha_{\rm ST}=\frac13\left(1-\frac{\ell_{\rm bare}^2}{\ell_{\rm eff}^2}\right)},
\quad\ell_{\rm bare}^2=Z/\epsilon.
\]

The 1/3 limit is specific to this positive-bare-kinetic subclass, not a universal scalar–tensor or IHD bound. Restoring c, the scalar speed for this control is c and the range is c divided by its physical restoring angular frequency. The benchmark coupling also shifts that frequency; it cannot be inserted while claiming the already coupled homogeneous dynamics are unchanged.

For a static nonrelativistic matter source, T_m=-rho, the scalar response is

\[
\varphi_{\mathbf k}=\frac{F_1\rho_{\mathbf k}}
{2F_0(Z_{\rm eff}k^2+\epsilon)}.
\]

Equivalently,

\[
\varphi(\mathbf x)=\frac{F_1}{8\pi F_0Z_{\rm eff}}
\int d^3x'\,\frac{e^{-|\mathbf x-\mathbf x'|/\ell_{\rm eff}}}
{|\mathbf x-\mathbf x'|}\rho(\mathbf x').
\]

The real-space convolution and independent Fourier integral agree in the smooth Gaussian control. For localized sources and decaying solutions, the integrated linear mixing energy density F1 laplacian(varphi) is zero. Its redistribution is not a new everywhere-positive halo mass; gradient, pressure and slip contributions must be retained.

## 6. The joint dynamical and lensing test

Define the Jordan-frame weak metric by

\[
ds^2=-(1+2\Psi)dt^2+(1-2\Phi)d\mathbf x^2,
\quad \nabla^2\Phi_N=\frac{\rho}{2F_0},
\quad G_0=\frac1{8\pi F_0}.
\]

The 00 and traceless spatial equations give

\[
\boxed{\Phi=\Phi_N+\frac{F_1\varphi}{2F_0}},\qquad
\boxed{\Psi=\Phi_N-\frac{F_1\varphi}{2F_0}}.
\]

The code constructs the linearized Einstein tensor directly from the metric, independently of these expressions, and verifies all components together with the original scalar equation. Thirty direct matrix solves also reproduce the closed form.

Nonrelativistic acceleration depends on Psi. At fixed Fourier source, define mu=Psi/Phi_N and Sigma=(Phi+Psi)/(2 Phi_N). Then

\[
\boxed{\mu(k)=1+\alpha_{\rm ST}\frac{k^2}{k^2+m_s^2}},
\qquad
\boxed{\Sigma(k)=1}.
\]

The scalar force enhancement survives in motion but cancels in the sum that deflects light. This familiar scalar–tensor cancellation is recovered here from the explicit action; related subhorizon cosmological formulas appear in De Felice, Kobayashi and Tsujikawa [4], with different spatial-potential sign conventions.

For a localized point mass Ms,

\[
\Psi(r)=-\frac{G_0M_s}{r}\left[1+\alpha_{\rm ST}e^{-r/\ell_{\rm eff}}\right],
\quad
\Phi(r)=-\frac{G_0M_s}{r}\left[1-\alpha_{\rm ST}e^{-r/\ell_{\rm eff}}\right].
\]

The force ratio is

\[
\frac{|a_r|}{G_0M_s/r^2}
=1+\alpha_{\rm ST}(1+r/\ell_{\rm eff})e^{-r/\ell_{\rm eff}}.
\]

Differentiating the potential numerically verifies the additional (1+r/ell) factor. Integrating the transverse gradient of Phi+Psi yields the GR weak-deflection value 4G0 Ms/b in c=1 units, or 4G0 Ms/(b c²) in SI.

**Normalization and scope matter.** These ratios hold at fixed matter distribution and fixed bare G0. The locally inferred Newton constant can include the scalar force; in the unscreened short-distance limit it is G_local=G0(1+alpha_ST). A comparison normalized to that laboratory value must transform both channels consistently. Cosmological scalar-driven changes in matter clustering or background F can also change lensing indirectly. Thus Sigma=1 here is not a statement that every observable lensing statistic in every scalar–tensor cosmology equals GR.

The relevant result for our task is narrower and decisive: this linear static coupling alone does not provide extra direct lensing for the same baryonic source. Enhancing motion does not complete a joint missing-mass explanation.

## 7. Background compatibility is a separate test

The trial background varphi=0 solves the scalar equation in flat vacuum. On a prescribed FLRW geometry with nonzero Rbar, the same potential has V'(0)=0 while the scalar equation contains F1 Rbar/2. Therefore exact matching is generally not a solution there when F1 is nonzero.

One must solve the background or derive the required additional coupling/potential consistently. Subtracting a chosen time-dependent Rbar by hand would introduce a clock and additional variations, not preserve a covariant theory automatically. This benchmark is not imported as a replacement for IHD's frozen cosmological background, and its zero vacuum energy is not a claim that the stationary information floor vanishes.

## 8. Executed results and decision

The notebook executes **23 checks**. The maximum relative error across 30 independent coupled solves is about 3.95e-16; the radial force check is accurate to 3.78e-12 in dimensionless ratio; the Gaussian-kernel cross-check differs by about 1.38e-14. These numbers are numerical consistency, not observational precision.

For the illustrative scaled choice F0=Z=F1=1 and epsilon=0.4, the coupled kinetic coefficient is 2.5, the range changes from 1.5811 to 2.5, and alpha_ST=0.2. The short-scale dynamical response approaches 1.2 while the fixed-source lensing response stays 1. No mass deficit or cosmological data were fitted.

The native spatial coefficients remain unselected, but the derivation has supplied two concrete requirements. First, determine the reduced spatial Hessian including clock and gravitational constraints, rather than inferring Y from homogeneous inertia. Second, test its output in both metric potentials: a source that only strengthens Psi is insufficient if Phi cancels its lensing contribution. The clock/spatial-curvature vertices in section 2 are examples of where a distinct response could enter, not coefficients already justified by IHD.

## Sources and reproduction

1. [IHD-WEB-014](https://chatgpt.com/library?file_id=libfile_b249340099a48191b3d265d7e1601cfd&account_id=personal): recovered spectral map, gradient coefficient and absence of minimal linear mismatch stress.
2. [IHD Revision 10.1](https://chatgpt.com/library?file_id=libfile_14cf64814bac819190c8fab1ae0dbe52&account_id=personal), PDF pp. 32–33: schematic gravitational action, complete metric variation and ADM constraints. Bounded retrieved text is bundled.
3. [SPR-001](https://chatgpt.com/library?file_id=libfile_83bd178a3bb08191be80734232624600&account_id=personal) and [SPR-002](https://chatgpt.com/library?file_id=libfile_6139292946c88191b5c053c98d42ae64&account_id=personal): inherited homogeneous ambiguity and spatial-promotion boundary, read from the WEB-013 source snapshot.
4. A. De Felice, T. Kobayashi and S. Tsujikawa, [Effective gravitational couplings for cosmological perturbations in the most general scalar-tensor theories with second-order field equations](https://arxiv.org/pdf/1108.4242), sections IV–V, especially Eqs. (55) and (61): standard separation of motion, slip and light deflection. The calculation above is an independently executed local benchmark, not a new scalar–tensor result.

Run `python metric_mixing.py` with numpy, scipy, sympy and matplotlib. The notebook contains executed code and two figures; the ZIP includes the report, code, results, source excerpts and SHA-256 manifest.
