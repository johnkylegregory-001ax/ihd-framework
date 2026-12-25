# IHD-WEB-010 — Conserved anomaly stress and state modes

Information Horizon Dynamics · 10 December 2026

**Result.** The gravitational trace anomaly of a free massless conformal sector does not automatically provide the clustered IHD component. In an exactly matter-dominated background its conserved homogeneous energy density is a combination of a⁻⁶ and a⁻⁴. A background containing both matter-like and constant terms does produce an a⁻³ cross-term. We derive that exception explicitly: its conventional one-scalar normalization is roughly 125 orders of magnitude below the retained target, and the correct homogeneous scaling does not establish cold clustering or lensing. This is a conditional theoretical test, not an observational fit or a new discovery claim.

## 1. Scope, conventions, and provenance

We use a prescribed, spatially flat FLRW metric, signature (−+++), cosmic time t, H=ȧ/a, and a=1 today. Until the SI normalization section, c=ℏ=1 and ρ denotes energy density. Pressure has the same units. The anomaly coefficients b′ and γ are dimensionless in these units. No prior IHD constants, background fits, or archived derivations are modified.

The starting anomaly and auxiliary-field equations are standard semiclassical-gravity results [1, Eqs. 3.4–3.9 and 3.16]. For the free conformal sector, their state-independent trace is supplemented by state-dependent conserved stress. The coefficient of □R also contains the finite local R² coupling; anomaly data alone do not fix it. The calculations below apply these identities to specified expansion histories and derive the resulting constraints. Massive-field trace terms, interaction beta-function terms, energy exchange, and nonperturbative IHD dynamics are outside this test.

## 2. Conservation fixes the homogeneous density

Write the trace as

\[
\mathcal T=-\rho+3p,\qquad
\dot\rho+3H(\rho+p)=0.
\]

Eliminating pressure gives

\[
\boxed{\dot\rho+4H\rho=-H\mathcal T},\qquad
\rho=a^{-4}\left[C_4-\int^t a^4H\mathcal T\,dt\right].
\]

In flat FLRW the Weyl tensor vanishes. Retaining the gravitational conformal anomaly,

\[
\mathcal T_A=b'E+\gamma\Box R,
\quad E=24(H^4+H^2\dot H),
\quad R=6(2H^2+\dot H),
\quad\Box R=-\ddot R-3H\dot R.
\]

In the common convention \(\mathcal T=bF+b'(E-2\Box R/3)+b''\Box R\), our \(\gamma=b''-2b'/3\). Integrating, or differentiating the expression below, yields

\[
\boxed{\rho_A=-6b'H^4+
\gamma\left(H\dot R+H^2R-\frac{R^2}{12}\right)+C_4a^{-4}}.
\]

The γ term equivalently equals

\[
6\gamma\left(H\ddot H+3H^2\dot H-\frac12\dot H^2\right).
\]

Pressure follows from \(p_A=(\mathcal T_A+\rho_A)/3\). The code symbolically verifies the complete conservation identity for arbitrary differentiable H(t), including □R. An independent numerical conservation integration checks a non-power-law background.

Two homogeneous, isotropic, separately conserved states with the same trace on the same background differ by

\[
\Delta\rho=C_4a^{-4},\qquad\Delta p=\Delta\rho/3.
\]

Thus arbitrary state constants cannot add a pressureless homogeneous component while leaving this trace and conservation law unchanged. This statement does not restrict every spatially inhomogeneous state to a radiation perfect fluid.

## 3. Pure matter-era test

For a∝t²ᐟ³, \(\dot H=-3H^2/2\), so

\[
\rho_A=-\left(6b'+\frac{27}{4}\gamma\right)H^4+C_4a^{-4}
=A_6a^{-6}+C_4a^{-4}.
\]

The local term has effective w=1; the homogeneous traceless state term has w=1/3. Either coefficient can have either sign in this algebra. These effective equations of state do not establish healthy propagating-fluid degrees of freedom or physical sound speeds.

No constant A₆ and C₄ reproduce a nonzero target ρC,0 a⁻³ throughout an interval. As a numerical illustration, the best signed combination over 0.1≤a≤1 has a minimum worst fractional error of approximately 60.7%. Both signs are allowed, making this a permissive comparison. It describes a deliberately prescribed pure matter background over that interval, not the measured late-time expansion.

For comparison, a radiation background gives a local a⁻⁸ term (effective w=5/3); de Sitter gives a constant local term (w=−1). None of these effective w values should be substituted for a perturbative sound speed without deriving the stress response.

## 4. The mixed-background exception

It would be incorrect to extrapolate the pure matter result to every expansion history. Define

\[
H^2=u+v+\ell,\quad
u=H_0^2\Omega_m a^{-3},\quad
v=H_0^2\Omega_r a^{-4},\quad
\ell=H_0^2\Omega_I.
\]

These symbols specify the retained reference expansion, not a derivation of its physical contents. Substitution gives the exact identity

\[
\boxed{\rho_A=-6b'(u+v+\ell)^2+
\gamma\left(-\frac{27}{4}u^2-6uv+12\ell v\right)+C_4a^{-4}}.
\]

When radiation is neglected, this becomes

\[
\rho_A=-\left(6b'+\frac{27}{4}\gamma\right)u^2
-12b'\ell u-6b'\ell^2+C_4a^{-4}.
\]

**The cross-term −12b′ℓu scales exactly as a⁻³.** Its amplitude is independent of γ. If one further sets

\[
\gamma=-\frac89b',\qquad C_4=0,
\]

the u² term cancels, leaving

\[
\rho_A=-12b'\ell u-6b'\ell^2,
\qquad p_A=+6b'\ell^2.
\]

The homogeneous stress then has a dust-plus-constant form on this prescribed radiation-free history. This tuning is a relation involving the finite R² coupling; it is not a free physical prediction obtained by changing renormalization scheme. Moving a counterterm between the gravity and matter sides must leave the full equations unchanged. Changing its physical value is an additional model choice requiring independent justification.

With radiation retained, the tuned expression is

\[
\rho_A=-6b'v^2-\frac{20}{3}b'uv
-\frac{68}{3}b'\ell v-12b'\ell u-6b'\ell^2+C_4a^{-4}.
\]

An appropriate C₄ can cancel the ℓv term, but cannot remove both a⁻⁸ and a⁻⁷ terms. No claim of a full cosmological solution follows from the late-time identity.

Crucially, H² was prescribed. A matter-like term produced by inserting a matter-like background is not yet an independently sourced replacement for that background. A self-consistent Friedmann solution, admissible state, and metric perturbations remain necessary. The response could instead behave as a background-dependent modification of gravitational coupling; its interpretation requires those equations.

## 5. Normalization in SI units

For one real free conformal scalar, \(b'=-1/[360(4\pi)^2]\) [1, Eq. 3.6]. Restore SI units by multiplying the H⁴ expressions by ℏ/c³. Retain WEB-009's **laboratory-G critical-density convention** for the inverse target:

\[
H_0=67.777941\ {\rm km\,s^{-1}\,Mpc^{-1}},\quad
\Omega_m=0.307511457,\quad
\Omega_I=0.692398543,\quad
\Omega_r=0.00009,
\]

\[
\Omega_C=0.2592295073360622,\quad
\epsilon_{C,0}=\Omega_C\frac{3H_0^2c^2}{8\pi G_{\rm lab}}
=2.01038\times10^{-10}\ {\rm J\,m^{-3}}.
\]

This is the existing benchmark, not a newly measured missing-mass density. If the same numerical ΩC is instead defined relative to G*=(25/27)Glab, its physical density becomes 2.17121×10⁻¹⁰ J m⁻³; the code records this alternative explicitly. The two critical-density conventions must not be silently interchanged.

The ordinary local H⁴ term at a=1 is

\[
\epsilon_{H^4,0}=9.61600\times10^{-135}\ {\rm J\,m^{-3}}.
\]

The matter-scaling cross-term is

\[
\epsilon_{A,\mathrm{dust},0}
=-12b'\frac{\hbar H_0^4}{c^3}\Omega_m\Omega_I
=4.09489\times10^{-135}\ {\rm J\,m^{-3}},
\]

or approximately 2.04×10⁻¹²⁵ of the retained target. A formal equal-scalar multiplicity of about 4.91×10¹²⁴ would match that amplitude algebraically; this is not a viable-field-count proposal or a controlled extrapolation of the one-loop theory. At such multiplicity backreaction and validity of the assumed effective description require reanalysis.

Large state constants are not bounded by this one-loop local normalization estimate, but their homogeneous addition here is traceless and scales as a⁻⁴. The estimate does not exclude all nonperturbative vacuum models. The tuned constant-to-dust density ratio at a=1 is ΩI/(2Ωm)=1.12581; that ratio is also conditional, not an independent fit to the two observed sectors.

## 6. Exact auxiliary-field solutions

The conformal fourth-order Paneitz operator is

\[
\Delta_4=\Box^2+2R^{\mu\nu}\nabla_\mu\nabla_\nu
-\frac23R\Box+\frac13(\nabla^\mu R)\nabla_\mu.
\]

For \(g_{\mu\nu}=a^2(\eta)\eta_{\mu\nu}\), conformal covariance gives \(\Delta_4=a^{-4}\Box_\eta^2\) on weight-zero scalar functions. The anomaly auxiliary equations are \(\Delta_4\varphi=(E-2\Box R/3)/2\) and \(\Delta_4\psi=F/2\), where F is Weyl curvature squared. The conformal transformation identity supplies the particular solution \(\varphi_p=2\ln a\); F=0 on the FLRW background. These starting identities follow [1].

For a homogeneous-equation Fourier mode with comoving wavenumber k>0,

\[
(\partial_\eta^2+k^2)^2\varphi_{h,k}=0,
\]

\[
\boxed{\varphi_{h,k}=(A_k+B_k\eta)e^{ik\eta}
+(C_k+D_k\eta)e^{-ik\eta}}.
\]

At k=0, \(\varphi_h=A_0+B_0\eta+C_0\eta^2+D_0\eta^3\). The same homogeneous basis applies to ψ. These constants specify auxiliary initial/boundary data, subject to the quantum-state prescription; they are not automatically independent physical matter abundances. They are unrelated to the earlier growth-equation A and B except in being integration constants.

For a source jₖ(η) after multiplying the curved-space equation by a⁴, the retarded solution is

\[
\varphi_k(\eta)=\varphi_{h,k}(\eta)+
\int_{\eta_i}^{\eta}G_k(\eta-\eta')j_k(\eta')\,d\eta',
\]

\[
\boxed{G_k(\tau)=\Theta(\tau)
\frac{\sin(k\tau)-k\tau\cos(k\tau)}{2k^3}},
\qquad G_0(\tau)=\Theta(\tau)\frac{\tau^3}{6}.
\]

The first three initial values G(0⁺), G′(0⁺), G″(0⁺) vanish; G‴(0⁺)=1 fixes the delta-source normalization. The code verifies this and compares a direct fourth-order integration with the Green convolution for a smooth test source.

An auxiliary mode with a growing envelope is not a derived density-growth solution. Its metric stress, state admissibility, and coupled constraints must be calculated. Published de Sitter linear-response analysis identifies state-dependent horizon-scale modes [2]; it does not establish a cold galactic or cluster component. This notebook does not solve that coupled metric problem.

## 7. The remaining IHD requirement

If the anomaly plus an additional separately conserved response is to supply only the pressureless target, then the missing stress must satisfy

\[
\rho_{\rm new}=\rho_{C,0}a^{-3}-\rho_A,\qquad
p_{\rm new}=-p_A,
\]

\[
\boxed{\mathcal T_{\rm new}=-\rho_{C,0}a^{-3}-\mathcal T_A}.
\]

This is a required trace, obtained by working backwards; it is not a proposed microscopic law. Alternatively, if a sector exchanges energy at rate Q, then

\[
\dot\rho+4H\rho=-H\mathcal T+Q,
\qquad Q_{\rm required}=H(\rho_{C,0}a^{-3}+\mathcal T)
\]

for an imposed matter-like density. The other sector must receive the opposite exchange so total energy-momentum remains conserved. Selecting Q from this equation fits the target by construction until an independent action/state law predicts it.

The next physical calculation must derive the IHD information-state contribution to the metric stress, including its trace, density, momentum, pressure perturbation, and anisotropic stress. It must provide the large mean normalization and a sufficiently cold response, then predict both metric potentials controlling growth and lensing. A background cross-term alone supplies none of that perturbative closure.

## 8. Reproducibility

`anomaly_response.py` performs 19 checks, produces two diagnostic plots, and writes `results.json`. General conservation is checked symbolically; numerical conservation and Green-function checks agree to approximately 2.3×10⁻¹² and 1.8×10⁻¹¹ absolute error in their stated arbitrary units. The minimax curve is checked on a denser independent grid. The executed notebook includes the complete code and plots; the ZIP includes this derivation and a SHA-256 manifest. The checks validate these calculations, not IHD as a physical theory.

## References

1. E. Mottola and R. Vaulin, *Macroscopic Effects of the Quantum Trace Anomaly*, Physical Review D **74**, 064004 (2006). [Primary paper](https://arxiv.org/abs/gr-qc/0604051); [full text](https://arxiv.org/pdf/gr-qc/0604051). Used for anomaly conventions, scalar coefficient, conformal identities, and auxiliary equations. FLRW reductions, comparisons, and numerical tests above are calculated here.
2. P. R. Anderson, C. Molina-París, and E. Mottola, *Cosmological Horizon Modes and Linear Response in de Sitter Spacetime*, Physical Review D **80**, 084005 (2009). [Primary paper](https://arxiv.org/abs/0907.0823); [full text](https://arxiv.org/pdf/0907.0823). Used to distinguish state-dependent horizon modes from an established cold clustered component.
