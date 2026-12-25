# IHD-WEB-001: Linear matter–field feedback and cosmic-web scale test

9 December 2026. Finite continuation of MAP-002. This study solves the candidate's linear density feedback in a controlled slow-field regime on a prescribed expansion history. It does not complete the physical IHD action, simulate nonlinear filaments, or fit observations.

**Main result:** the 30 kpc field-length example does not produce a large direct dynamical–lensing difference on megaparsec wavelengths. Its larger common growth shift is dominated by the laboratory-G normalization. Keeping the reviewed expansion history also requires a homogeneous source that the candidate has not supplied. These are useful scale and background matching constraints, not evidence against IHD as a whole.

## 1. Which open item is addressed

MAP-002 specified a conditional conformal matter coupling but prescribed the halo density. Here the density evolves under the potential it generates: δ sources Q and X, their response enters the matter acceleration, and the resulting δ sources them again. Linear scalar perturbations and joint growth/lensing tests have a standard theoretical foundation [1,2]; the two-field candidate and its parameters remain assumptions inherited from our diagnostic.

The calculation assumes pressureless matter, a smooth remaining source, subhorizon weak fields, small perturbations, constant physical masses, and a preferred frame aligned with cosmological time. The physical length L=0.03 Mpc and coupling α=0.2 are retained. Neither is derived from IHD's microscopic source. Canonical field normalization cannot determine an unspecified matter coupling or a physical length from dimensionless parameters alone.

The background is the reviewed Rev.15.3 active-theory geometry adapter, marked `validation_only`, evaluated at H0=67.777941 km/s/Mpc, Ω_m0=0.307511457 and Ω_r0=0.00009. This use of the numerical constants is not the frozen Redshift SOP branch and does not recalibrate it. A flat ΛCDM geometry with the same H0 and matter/radiation values supplies a separate GR control.

All k values are **comoving Mpc^−1, not h/Mpc**. The physical wavenumber is p=k/a and the comoving wavelength is 2π/k. A Fourier wavelength must not be identified with either 1/k or a halo radius.

## 2. The coupled equations and their slow-field reduction

Let Ψ govern nonrelativistic motion and (Φ+Ψ)/2 govern light. To leading order in the weak conformal background, the dust continuity and Euler equations combine into

$$\ddot\delta+2H\dot\delta=-\frac{k^2}{a^2}\Psi.$$

The Newtonian constraint is −k²Ψ_N/a²=4πG_*ρ̄_mδ. With δq=(δQ,δX)^T,

$$\delta\ddot{\mathbf q}+3H\delta\dot{\mathbf q}
\begin{pmatrix}k^2/a^2+2/L^2&g_0/L^2\\g_0/L^2&v^2k^2/a^2+2/L^2\end{pmatrix}
\delta\mathbf q=-\frac{\alpha\bar\rho_m\delta}{M_{\rm Pl}}\binom10,$$

$$\Psi=\Psi_N+\frac{\alpha\delta Q}{M_{\rm Pl}},\qquad
\Phi=\Psi_N-\frac{\alpha\delta Q}{M_{\rm Pl}}.$$

These equations use c=1. The propagation speeds and mixing are v=0.5 and g_0=0.9887112824. Perturbed metric terms multiplying the small homogeneous scalar, matter mass variation, and medium-induced mass corrections are omitted at this stated order. A complete covariant clock/frame sector is still missing.

For slowly varying, well-prepared fields, eliminate their accelerations relative to the positive stiffness matrix. The static spatial residues w_i and inverse physical ranges κ_i from MAP-002 give

$$F(k,a)=\sum_iw_i\frac{k^2}{k^2+a^2\kappa_i^2},\qquad
\zeta\equiv\frac{G_*}{G_{\rm lab}}=\frac1{1+2\alpha^2},$$

$$\boxed{\mu(k,a)=\zeta[1+2\alpha^2F(k,a)],\qquad\Sigma(k,a)=\zeta.}$$

Here μ multiplies the matter source in the dynamical Poisson equation, and Σ multiplies it in the Weyl Poisson equation, both relative to G_lab. The scalar cancels directly from the Weyl potential at fixed source, but changing density still changes lensing. The physical ranges are 0.025292 and 0.010234 Mpc, with positive weights 0.91747 and 0.08253.

Writing N=ln a and primes for d/dN, the resulting closed linear feedback equation is

$$\boxed{D''+\left(2+\frac{H'}H\right)D'
-\frac32\Omega_{m,\rm lab}(a)\mu(k,a)D=0.}$$

The field responds to the current D, not to a fixed externally imposed density. This is closure of the **conditional linear perturbation system**. It is not closure of the background, nonlinear halo evolution or the underlying IHD source theory.

## 3. Verify collective response before extrapolating

An independent check freezes the coefficients over a local interval and seeks a joint mode proportional to exp(sN). Let u=kL/a, K̂=[[u²+2,g_0],[g_0,v²u²+2]], h=H'/H and ε_H=HL/c. The exact positive growth root obeys

$$s^2+(2+h)s=\frac32\Omega_m\zeta\left[1+2\alpha^2u^2
\left(\widehat K+\epsilon_H^2[s^2+(3+h)s]I\right)^{-1}_{QQ}\right].$$

It agrees with the growing eigenvalue of the independently assembled six-dimensional matter–field evolution matrix. In the deliberately resolvable dimensionless test (u,Ω_m,h,ε_H)=(0.7,0.9,−1.4,0.03), the exact root is 0.867954099709 and the slow-field root is 0.867966033544. Their relative difference is 1.375×10^−5. Reducing ε_H tenfold reduces the difference by approximately 100, as expected for the leading inertial correction. This frozen-coefficient check is not itself an expanding-universe solution.

Along the cosmological slow-field solution at k=0.1 Mpc^−1, evaluate the residual δq̈_QS+3Hδq̇_QS and multiply by the inverse field stiffness. Its largest relative correction estimate is 1.17×10^−8, with agreement under grid refinement. This supports the approximation for the slowly varying forced solution. It does not bound an arbitrary freely excited field mode. The numerical cosmological calculation uses this reduction; it does not claim to integrate the full rapidly oscillating FRW field initial-value problem.

The smallest numerical k is 0.02 Mpc^−1; max(aH/ck)≈0.0199 over the run. Relativistic corrections, radiation perturbations and nonlinear dynamics remain excluded. In particular, a tiny scalar signal should not be interpreted as a precision observable merely because the scalar's own slow-field approximation is accurate.

## 4. The scale test: galaxies do not automatically imply a strong web signal

The Fourier counterpart of the MAP-002 dynamical/Weyl statistic is

$$\mathcal N_k(a)=\mu/\Sigma-1=2\alpha^2F(k,a).$$

Because the weights are positive,

$$0\le\mathcal N_k\le2\alpha^2,\qquad
\mathcal N_k\le2\alpha^2\frac{k^2}{a^2}\sum_i\frac{w_i}{\kappa_i^2}.$$

Thus the direct force difference is quadratically suppressed when k/a is much smaller than the inverse field ranges. This is a scale-selection result, not an absence of gravity on large scales.

| k (Mpc^−1) | Comoving wavelength (Mpc) | Present direct difference μ/Σ−1 |
|---:|---:|---:|
| 0.02 | 314.16 | 0.00000191% |
| 0.1 | 62.83 | 0.0000476% |
| 1 | 6.283 | 0.00476% |
| 10 | 0.6283 | 0.448% |
| 40 | 0.1571 | 3.807% |

The last rows are kernel evaluations; evolving those scales with linear dust equations does not make them valid present-day nonlinear structure predictions. The length is fixed in physical units, so a given comoving mode samples a stronger direct force earlier, when its physical wavelength is shorter.

Holding α=0.2 fixed, a 1% direct difference at k=0.1 Mpc^−1 today would require L≈4.666 Mpc, about 156 times the assumed 30 kpc value. This is a diagnostic solution for a hypothetical target, not a fitted scale or a change to the existing benchmark. A different range, scale-dependent mass, or additional component must be justified by the physical action and independently constrained.

## 5. Density, velocities and lensing evolve together

Integrate from a_i=0.1 to 1 with D(a_i)=D'(a_i)=1 for every comparison. These are identical finite-epoch density/velocity initial conditions; D is a normalized transfer, and physical density amplitudes can be arbitrarily small. The calculation is not normalized to the CMB, a primordial spectrum or a fitted σ8. Modified growth before z=9 is not included.

On the reviewed IHD geometry, the GR transfer ends at D=7.82889. A calibration-only control with constant μ=ζ ends at 7.26386. This control is a comparison of equations, not a physical homogeneous k=0 density mode.

| k (Mpc^−1) | D / same-background GR | D / constant-μ control |
|---:|---:|---:|
| 0.1 | 0.927839 | 1.00001265 |
| 1 | 0.928965 | 1.00122537 |
| 10 | 0.962667 | 1.03754891 |
| 40 | 0.992130 | 1.06930441 |

The approximately 7% common growth suppression on long wavelengths mainly reflects G_*<G_lab at the specified expansion and matter density. It must not be advertised as a newly generated megaparsec scale or a unique IHD shape signal. The scale-dependent effect is isolated by comparison with the constant-μ control.

For identical initial density power and the same prescribed geometry,

$$\frac{P_\delta}{P_{\delta,GR}}=\left(\frac D{D_{GR}}\right)^2,\quad
\frac{P_{\Phi_W}}{P_{\Phi_W,GR}}=\Sigma^2\left(\frac D{D_{GR}}\right)^2,\quad
\frac{P_{\nabla\cdot v}}{P_{\nabla\cdot v,GR}}=\left(\frac{D'}{D'_{GR}}\right)^2.$$

The last expression uses the same aH factors in both models. Define the growth rate f=D'/D. A linear redshift-space model would use P_s(k,ν)=[b(k,a)+f(k,a)ν²]²P_δ, where ν is the line-of-sight cosine and b is tracer bias. These quantities cannot be inferred from galaxy positions without a velocity/bias model.

For lensing, a single-redshift Weyl-power ratio is not an observed shear ratio. In flat geometry and the usual weak-lensing projection,

$$C_\ell^{\kappa\kappa}=\int d\chi\,\frac{W_{GR}(\chi)^2}{\chi^2}
\Sigma^2(k,a)P_\delta(k,a),\qquad k\simeq(\ell+1/2)/\chi,$$

where W_GR includes the laboratory-G normalization, background distances and source redshift distribution. Source distributions, an initial power spectrum, observational covariance and treatment of nonlinear scales are needed before evaluating a survey likelihood. No such data fit is performed here.

A positive real linear transfer preserves each Fourier mode's phase. It can change relative amplitudes and therefore the appearance of a density field, but does not include nonlinear mode coupling, shell crossing, mergers, virialization or baryonic feedback. We have not generated a physical filament/void map or inferred cosmic-web topology from the earlier telescope image.

## 6. The homogeneous matching condition cannot be skipped

Universal conformal coupling also sources homogeneous fields. In an Einstein-frame description, at leading nonrelativistic order,

$$\dot{\bar\rho}_m+3H\bar\rho_m=
\frac\alpha{M_{\rm Pl}}\dot{\bar Q}\bar\rho_m,$$

$$\ddot{\bar Q}+3H\dot{\bar Q}+m_Q^2\bar Q+g\bar X
=-\frac\alpha{M_{\rm Pl}}\bar\rho_m.$$

The scalar energy equation contains the opposite exchange term; these cancel when the matter and field sectors are included together. The example's mean conformal shift |αQ̄/M_Pl| stays below 1.05×10^−9 over the run, supporting neglect of its small mass-variation terms at this order. The estimated present scalar potential energy is only 1.60×10^−13 of the laboratory critical density. Homogeneous kinetic corrections are still smaller in the slow-field regime.

Nevertheless, the change from G_lab to G_* is not small in the same sense. Let ρ_I,ref be whatever effective source produces the prescribed reference H using G_lab and the same matter/radiation densities. To retain that H in the candidate Einstein equation requires

$$\boxed{\rho_{I,required}-\rho_{I,ref}
=\left(\frac1\zeta-1\right)\frac{3H^2}{8\pi G_{\rm lab}}-\rho_{QX}.}$$

Today this is approximately **0.08 ρ_crit,lab**, while the scalar potential energy is negligible. Matching the acceleration equation also requires

$$p_{I,required}-p_{I,ref}=-\left(\frac1\zeta-1\right)\frac{2\dot H+3H^2}{8\pi G_{\rm lab}}-p_{QX}.$$

Since the required density tracks H², this is generally not a constant cosmological-constant offset. Its pressure and perturbations must be specified as well. The compensating source has not been derived from IHD's NETP or clock sector. The growth calculation is therefore a controlled fixed-background comparison, not a self-consistent cosmological completion. One must either supply the missing source/pressure and perturbations or solve for a different background; neither step can be hidden in a normalization change.

## 7. Exact disposition of the open item

| Item | Result |
|---|---|
| Matter sources fields and fields feed back on matter | Derived and solved at linear order using the stated slow-field approximation |
| Independent dynamical check | Exact frozen collective root agrees with the full local evolution matrix |
| Scale-dependent growth, velocity and Weyl response | Implemented with common background and initial-condition controls |
| Strong megaparsec direct effect from the 30 kpc example | Not supported; the explicit kernel suppresses it |
| Physical α and range from IHD | Still undetermined by the supplied action and microscopic source |
| Background/clock completion | Still open; the additional homogeneous matching requirement is now explicit |
| Nonlinear web and halo equilibrium | Not solved by this linear calculation |
| Observational inference | No fit; data, initial spectrum, geometry, bias and covariance still required |

There are 28 passing checks, including the GR limit, Einstein–de Sitter growing solution, matrix/residue identities, collective-mode agreement, numerical convergence, normalization limits and source hashes. Four figures and an executed notebook are supplied. No previous framework revision, cosmography calibration or observed mass estimate is changed. The physical open item remains open with sharper exit criteria.

## References

1. Ma & Bertschinger, *Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges*, ApJ 455, 7 (1995): https://arxiv.org/abs/astro-ph/9506072 . Background for consistently treating density, velocity and metric perturbations; the present calculation omits their full species and relativistic hierarchy.
2. Bertschinger & Zukin, *Distinguishing Modified Gravity from Dark Energy*, PRD 78, 024015 (2008): https://arxiv.org/abs/0801.2431 . Background for joint growth/lensing parameterization and its degeneracies. No claim of unique discrimination follows from the present candidate.

The local coupling and source snapshots are preserved from MAP-002 and SPR-003. The reviewed geometry adapter is preserved byte-for-byte and used only in its validation namespace.
