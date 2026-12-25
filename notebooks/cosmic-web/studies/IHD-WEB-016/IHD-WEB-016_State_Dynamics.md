# IHD-WEB-016 — Change the state dynamics before changing gravity

10 December 2026 (Pacific) · A focused constitutive test

**Decision.** Investigate energy-accounted redistribution of spectral populations and correlations. This changes the state response itself. The finite calculation below shows why the frozen-population compression obstruction from WEB-007 does not extend to every possible state dynamics. It does not select a microscopic IHD interaction, predict the missing mass, or justify adding a new matter species.

## 1. The object that should evolve

Retain the IHD source definition

\[
\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I).
\]

In a consistently identified representation, its variation includes both pieces,

\[
\delta\epsilon_I=
\operatorname{Tr}(\delta\widehat E_A\widehat N_I)
+\operatorname{Tr}(\widehat E_A\delta\widehat N_I).
\]

Any changing trace measure must be incorporated in this identification or included explicitly. The first term concerns the changing energy operator. The second concerns redistribution of the information state. Changing a classical mean mismatch field is not the only way that second moments or occupations can change. In particular, zero mean field does not imply zero variance or zero first-order perturbation of variance.

WEB-012's closed quadratic covariance evolution was a valid conditional calculation. It preserved symplectic invariants and did not describe interacting equilibration. WEB-011's one-way leakage law likewise did not provide an energy-neutral stationary state. A new evolution law must specify interactions or coarse-grained relaxation and its energy budget, rather than identifying it with either earlier dynamics automatically.

The proposed research direction is a state with an internal redistribution variable, whose pressure response depends on whether that variable has time to equilibrate. Slow-state extensions of hydrodynamics are established in other settings [3]; their existence does not identify the IHD microscopic state.

## 2. Derive what redistribution can change

Assume, conditionally, that the spatial state admits a local thermodynamic description with energy density e(n,sigma,xi). Here n is a conserved physical number density, sigma is entropy per carrier, and xi is a dimensionless internal state variable. This n is not yet identified with an IHD conserved charge. Evaluate derivatives at fixed sigma and geometry. Assume a uniform reference state satisfying

\[
e_\xi=0,\qquad e_{\xi\xi}>0,\qquad e_n>0.
\]

For a material internal variable held fixed under compression, the pressure is p=n e_n-e. Its frozen-state bulk modulus is

\[
K_\infty=n^2e_{nn}.
\]

If xi equilibrates, differentiation of e_xi(n,xi_eq)=0 gives

\[
\frac{d\xi_{\rm eq}}{dn}=-\frac{e_{n\xi}}{e_{\xi\xi}}.
\]

The equilibrated modulus is therefore

\[
\boxed{K_0=n^2\left(e_{nn}-\frac{e_{n\xi}^2}{e_{\xi\xi}}\right)
=K_\infty-\Delta K},\qquad
\Delta K=\frac{n^2e_{n\xi}^2}{e_{\xi\xi}}\ge0.
\]

Redistribution softens the response under these assumptions. Stability additionally requires K0>=0; negative K0 is an instability, not successful cold clustering. Zero K0 is marginal in this local compressional sector. If the perfect-fluid closure applies, c_s²/c²=K/(e+p), with e+p=n e_n at this reference state. Otherwise K/(e+p) is a conditional compression derivative, not a complete propagation speed.

No density amplitude is selected by this relation. The equation says which state susceptibilities matter, not what their IHD values are.

## 3. Revisit the actual spectral shape used in the earlier obstruction

At fixed positive H and E*, the native internal energy shape is proportional to sqrt(cosh(2u)). Reuse the earlier physical-compression interpretation only as a diagnostic. Let a narrow occupied shell shift by xi relative to the compression-induced log-momentum displacement:

\[
u=\frac13\ln(n/n_0)+\xi,\qquad
e_{\rm shell}(n,\xi)=nE_0\sqrt{\cosh(2u)}.
\]

E0 is the fixed-geometry energy at the spectral minimum. The coefficient 1/3 is inherited from the earlier assumed three-dimensional carrier compression law; this is not a new proof that internal u is physical momentum.

At n=n0, xi=0, symbolic differentiation gives

\[
e_n=E_0,\quad e_{nn}=\frac{2E_0}{9n_0},\quad
e_{n\xi}=\frac{2E_0}{3},\quad e_{\xi\xi}=2n_0E_0.
\]

Thus

\[
\boxed{q_{\rm frozen}=\frac29,\qquad q_{\rm relaxed}=0}.
\]

The relaxed path is xi_eq=-(1/3)ln(n/n0), which holds the occupied shell at the energy minimum. Along it e_eq=n E0 and p_eq=0. This is a conditional exact counterexample to extrapolating the frozen-state stiffness bound to arbitrary state evolution.

**The physical cost of this cancellation is explicit.** Occupations must actually redistribute so the shell can remain at its minimum while the medium compresses. This is not a coordinate relabeling. Momentum redistribution, interactions, entropy and energy transfer must permit it. A closed zero-temperature shell cannot simply discard excess energy into an unspecified reservoir. The expression above specifies a state path, not an interaction that realizes it. A finite-width, populated, finite-temperature state may retain nonzero relaxed pressure. A microscopic proof would have to establish the accessible state family, not merely minimize this expression.

This calculation uses the canonical spectral energy under a frozen-geometry interpretation. The complete IHD metric stress still needs the derivative terms discussed in WEB-012; the relaxed canonical energy cannot be substituted for it without justification.

## 4. Finite relaxation time is essential

An explicit local coarse-grained law to examine is

\[
D_t\xi=-\Gamma e_\xi,\qquad \Gamma>0.
\]

This is a proposed relaxation form, not an IHD rate derived from microscopic physics. At linear order about the reference state,

\[
\tau\,\delta\dot\xi+\delta\xi
=-\frac{e_{n\xi}}{e_{\xi\xi}}\delta n,
\qquad \tau=(\Gamma e_{\xi\xi})^{-1}.
\]

With exp(-i omega t), the pressure response is

\[
\boxed{K(\omega)=K_\infty-
\frac{\Delta K}{1-i\omega\tau}}.
\]

Rapid forcing sees the frozen state; slow forcing allows readjustment. The pole lies in the lower half-plane. The low-frequency dissipative term corresponds to bulk viscosity zeta=DeltaK tau>=0. A causal relaxation pole alone does not prove subluminal propagation of the full coupled system; that also requires the spatial equations and their characteristics.

For a growing perturbation proportional to exp(growth_rate t), use omega=i growth_rate. In the ideal fully soft shell example,

\[
\boxed{q(\text{growth rate})=
\frac29\frac{\text{growth rate}\,\tau}{1+\text{growth rate}\,\tau}}.
\]

A zero equilibrium modulus is therefore not enough to guarantee cold behavior during finite-rate structure growth. At a chosen spatial scale, the resulting pressure term must also be small compared with gravitational driving. No relaxation time or cosmological growth rate is fitted here.

## 5. Account for the energy rather than deleting it

For a thermodynamic completion with T>0, e_sigma=nT, number balance D_t n+n theta=0, and p=n e_n-e,

\[
D_t e+(e+p)\theta=nT D_t\sigma+e_\xi D_t\xi.
\]

Internal relaxation can conserve this total local energy if its released energy heats the included degrees of freedom:

\[
nT D_t\sigma=\Gamma(e_\xi)^2,\qquad
D_t\xi=-\Gamma e_\xi.
\]

Entropy production is nonnegative. About equilibrium this heating is second order in the perturbation, consistent with using fixed sigma in the linear susceptibility calculation. If the relaxation instead transfers energy to an external sector, its stress and opposite exchange must be included. Geometry-dependent energies introduce additional work terms and require the complete metric/clock variation. The ideal shell example alone is not a complete thermodynamic reservoir model.

## 6. What this settles, and the single next target

The earlier 2/9 shell compression result depends on frozen occupation structure. Changing the state dynamics can remove that particular obstruction in an explicitly stated relaxed limit. Neither the norm-energy operator nor the gravitational field equations had to be replaced to establish this conditional result.

The next target is one microscopic redistribution law for the IHD state: what interaction changes spectral populations/correlations, what quantities it conserves, what equilibrium state it selects, and what relaxation time it predicts. Its energy and momentum moments must close. Its physical mode measure and abundance must be independently determined. The result then has to survive the full metric-source test before predicting lensing.

This is the point to stop the constitutive calculation. Choosing xi_eq or tau from the desired mass deficit would reconstruct the target instead of explaining it. No new mass-density or lensing plot is produced.

## Verification and sources

The accompanying short script differentiates the spectral-shell energy, reproduces the frozen derivative, checks the relaxed cancellation, derives the relaxation modulus and growth-rate response, and verifies the local heating balance algebraically. It does not simulate a microscopic interaction. No normalization or observed data enter these checks.

1. [IHD-WEB-007](https://chatgpt.com/library?file_id=libfile_c0904de55008819195835f92fc11b1df&account_id=personal), section 3: frozen occupation/compression assumptions and spectral minimum. The exact antecedent section is included in this package.
2. [IHD-WEB-011](https://chatgpt.com/library?file_id=libfile_ecbb882cdfc08191b1f9bb2055e27792&account_id=personal) and [IHD-WEB-012](https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal): information trace, leakage energy budget, geometric work and closed Gaussian evolution. Read directly from retained local study files.
3. M. Stephanov and Y. Yin, [Hydro+: hydrodynamics with parametric slowing down and fluctuations near the critical point](https://arxiv.org/pdf/1712.10305), sections II and V: established treatment of additional relaxing state variables and frequency-dependent stiffness, in a different physical setting. No QCD identification or critical point is asserted for IHD. The elementary thermodynamic and shell derivations above are performed independently.

Reproduce with `python state_relaxation.py` (SymPy). The ZIP contains this note, the script, results, and the exact antecedent compression excerpt used in the calculation.
