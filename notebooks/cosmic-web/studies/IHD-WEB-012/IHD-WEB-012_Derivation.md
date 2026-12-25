# IHD-WEB-012 — Geometric work, exchange, and the driven state

Information Horizon Dynamics · 10 December 2026 (Pacific)

**Finite result.** Starting from the previously declared homogeneous IHD lapse action, we derive an exact exchange split between canonical oscillator energy and the metric-dependent stress correction. We then evolve the Gaussian mode state and derive inverse conditions for recovering it from a mode-resolved work history. A covariant scalar-clock Ward identity supplies the general energy-momentum structure, but its identification with a full spatial IHD action remains conditional. No desired mass deficit or fitted production rate enters this calculation.

The numerical example finds nonzero instantaneous occupation from initial mode vacua while oscillator energy decreases. The work and full-stress balances both close. This demonstrates a geometric state-driving mechanism within the tested completion; it does not supply the physical information-energy normalization, a cold clustering channel, or an observational fit.

## 1. Energy-momentum exchange before state selection

Use signature (−+++), c=1 in the covariant equations, and define Tμν by variation with respect to the inverse metric. Let χ(x) be an independently varied scalar clock or external scalar parameter in a covariant matter action S_I[g,ψ,χ]. On the ψ equations, diffeomorphism invariance gives

\[
\boxed{\nabla_\mu T_I^{\mu\nu}=Q^\nu,
\qquad Q^\nu=\mathcal E_\chi\nabla^\nu\chi,
\qquad \mathcal E_\chi=\frac1{\sqrt{-g}}\frac{\delta S_I}{\delta\chi}}.
\]

To derive it, vary the action under a coordinate displacement ξ: the metric term is Tμν∇μξν and the clock term is Eχ ξν∇νχ. Integration by parts gives the displayed identity. It holds for the complete functional derivative, including derivative couplings when present. With a dynamical clock action, its on-shell stress carries the opposite exchange so the total is conserved.

For a local scalar control action

\[
S_\phi=-\frac12\int\sqrt{-g}\,[g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi+M^2(\chi)\phi^2]d^4x,
\]

\[
\mathcal E_\chi=-\tfrac12 M^2_{,\chi}\langle\phi^2\rangle,
\qquad Q^\nu=-\tfrac12 M^2_{,\chi}\langle\phi^2\rangle\nabla^\nu\chi.
\]

This local action is a transparent check of the general identity, not a replacement for the native IHD inverse spectrum. The code independently checks both time and spatial components in flat 1+1 dimensions on the scalar equation of motion.

For uμuμ=−1 and hμν=gμν+uμuν, define energy input and transverse force by

\[
\mathscr Q=-u_\nu Q^\nu=-\mathcal E_\chi\dot\chi,
\qquad f^\alpha=h^\alpha{}_{\nu}Q^\nu=\mathcal E_\chi D^\alpha\chi.
\]

For a homogeneous perfect-fluid sector, its energy equation is dotρ+3H(ρ+p)=Qscript. The force projection identifies what a spatial completion must calculate; it cannot be discarded when predicting motion or lensing.

**Geometric qualification.** If χ is actually a function of the metric and a clock congruence, such as Θ/3, it must not be held independent during the complete metric variation. The chain-rule contributions change the stress tensor. In a closed diffeomorphism-invariant sector the complete stress is conserved on shell. A nonzero Q can then describe a chosen split of that stress rather than energy supplied by a separately observable gravitational fluid. Geometry is not an independently specified reservoir with an arbitrary pumping rate.

## 2. The existing homogeneous action fixes the work law

The controlling IHD-MEM-003 construction is

\[
S_Q=\frac12\sum_q\int dt\,N[(\mathcal DQ_q)^2-F_q(a,H)Q_q^2],
\quad\mathcal D=N^{-1}\partial_t,\quad H=\mathcal D\ln a.
\]

It fixes a canonical mode basis and finite comoving cell. The spatial interpretation, physical continuum measure and covariant completion remain assumptions/open items. Set N=1 only after metric variation and write

\[
X_q=\langle Q_q^2\rangle,\quad
Y_q=\tfrac12\langle Q_qP_q+P_qQ_q\rangle,\quad
Z_q=\langle P_q^2\rangle,\quad V=V_ca^3.
\]

The canonical oscillator energy and its exact work are

\[
U_q=\tfrac12(Z_q+F_qX_q),\qquad
\boxed{\dot U_q=\tfrac12\dot F_qX_q},\qquad
\dot F_q=aHF_{q,a}+\dot HF_{q,H}.
\]

The last equation follows directly from the quadratic Hamiltonian. It describes work due to changing stiffness; it is not a particle-number source inserted by hand.

Separate the explicit scale-factor pressure and expansion-rate conjugate:

\[
\epsilon_{\rm can}=\frac1{2V}\sum_q(Z_q+F_qX_q),
\quad p_a=-\frac1{6V}\sum_q aF_{q,a}X_q,
\quad J_H=\frac1{2V}\sum_qF_{q,H}X_q.
\]

Then

\[
\boxed{\dot\epsilon_{\rm can}+3H(\epsilon_{\rm can}+p_a)
=\mathscr Q_H=J_H\dot H}.
\]

This is the requested homogeneous exchange law under the declared action. Its coefficient is state dependent: geometry and coupling determine its form, while the evolving covariance determines its value. An exchange law can precede state selection without being independent of the state.

The existing metric variation gives

\[
\rho_Q=\epsilon_{\rm can}-HJ_H,
\qquad p_Q=p_a+\frac13\dot J_H+HJ_H.
\]

Consequently the correction has

\[
\rho_{\rm corr}=-HJ_H,\qquad
p_{\rm corr}=\tfrac13\dot J_H+HJ_H,
\]

\[
\boxed{\dot\rho_{\rm corr}+3H(\rho_{\rm corr}+p_{\rm corr})=-J_H\dot H},
\]

and therefore

\[
\boxed{\dot\rho_Q+3H(\rho_Q+p_Q)=0}.
\]

These pieces sum to the single metric stress; they are not two new physical substances and must not be added again to the adopted IHD background. The correction can have negative density. Positivity or stability of a separate correction fluid is not implied or required by this bookkeeping split.

If an independent scalar-clock completion with χ=H and source Eχ=−JH were separately justified, its candidate four-exchange would be Qν=−JH∇νH, giving Qscript=JH dotH and fα=−JH DαH. The homogeneous action alone does not uniquely establish this spatial completion. Keeping H geometrical instead requires all its metric/clock variation terms; these recover conservation of the full stress rather than an extra external source.

## 3. The sign is a test, not an adjustable choice

Retain the previously tested kernel in scaled units,

\[
v_q=(\kappa_q/a)^2,\qquad
F_q=v_q+\frac{e_0^2H^2+rH^4}{v_q},\qquad r=4.
\]

Its clock derivative is

\[
F_{q,H}=\frac{2e_0^2H+4rH^3}{v_q}>0
\]

for H>0, e0²>0, r≥0. Since Xq>0, JH>0. On a decreasing-H background,

\[
\boxed{\dot H<0\ \Longrightarrow\ \mathscr Q_H<0}.
\]

Thus this particular curvature-work channel takes energy out of the canonical sector. It cannot simply be called a positive pump. Total mode work also includes the explicit a dependence, with the sign of dotF determined by both terms. Other backgrounds or independently justified couplings may have different signs.

With SI canonical normalization, F has units s⁻², X has units J s², and JH has units J s m⁻³. Thus HJH is an energy density and JH dotH is power per physical volume, J m⁻³ s⁻¹. Numerical examples below set ℏ=c=Vc=1 and do not assign cosmological SI densities.

## 4. Determine the driven state next

For each zero-mean mode, the quadratic dynamics gives the closed covariance system

\[
\boxed{\dot X=2Y,\qquad\dot Y=Z-FX,\qquad\dot Z=-2FY}.
\]

It preserves XZ−Y², the symplectic covariance invariant. A physical quantum covariance requires X>0, Z>0 and XZ−Y²≥ℏ²/4. An initially pure Gaussian state saturates that inequality and remains pure in this closed model.

Let ω=√F and use the instantaneous oscillator basis. Its occupation and squeezing coherence are

\[
n+\tfrac12=\frac{Z+\omega^2X}{2\hbar\omega},
\quad m=\frac{\omega X-Z/\omega}{2\hbar}+iY/\hbar.
\]

Their equations are

\[
\boxed{\dot n=\frac{\dot\omega}{\omega}\operatorname{Re}m},\qquad
\boxed{\dot m=-2i\omega m+\frac{\dot\omega}{2\omega}(2n+1)}.
\]

The geometry first generates squeezing coherence, which changes instantaneous occupation. A closed equation for n alone generally retains memory or additional state information. Choosing a positive one-way production rate would discard this structure.

In particular, positive instantaneous occupation can coexist with decreasing oscillator energy: the reference energy spacing ℏω is also decreasing. Neither n(t) nor the separation into instantaneous particles is a basis-independent mass density. The occupation need not increase monotonically. The general time-dependent-particle-number ambiguity is discussed in [3]; here the basis is explicitly specified.

An initial vacuum gives X_i=ℏ/(2ω_i), Y_i=0, Z_i=ℏω_i/2. This is a declared preparation, not a state selected uniquely by geometry. Thermal or squeezed initial data produce different work histories. Furthermore, n_q or (n_q+1/2)/V is not automatically the physical NETP operator N_I: the source dictionary, spectral measure and renormalization still require justification. A continuum instantaneous-vacuum prescription also requires ultraviolet/admissibility analysis absent from this finite-mode test.

The pure state has constant von Neumann entropy. Interpreting it as irreversible information loss needs an explicit projection, traced environment or other coarse graining; squeezing alone does not derive the earlier one-way-loss law.

## 5. Reverse inference: work constrains the information state

For a single resolved mode with known canonical power wq(t)=dotUq and dotFq≠0,

\[
\boxed{X_q(t)=\frac{2w_q(t)}{\dot F_q(t)}}.
\]

Equivalently, a resolved curvature exchange QscriptH,q gives Xq=2V QscriptH,q/(Fq,H dotH), when that denominator is nonzero. The remaining covariance is

\[
\boxed{Y=\tfrac12\dot X,\qquad Z=\tfrac12\ddot X+FX}.
\]

Not every chosen work function is admissible. The remaining mode equation demands

\[
\boxed{X^{(3)}+4F\dot X+2\dot F X=0},
\]

together with the quantum positivity conditions above. These are a concrete consistency test on the proposed reverse construction.

At dotF=0 the pointwise inversion is singular; one must use evolution and data from neighboring times, or additional observables. A total power summed over many modes supplies only a weighted moment and does not uniquely identify their individual states. Even a known covariance identifies a state uniquely only within the declared zero-mean Gaussian class; more general states can share second moments.

The reverse construction therefore yields an admissible-state test and, with sufficiently resolved work information, a Gaussian reconstruction. It does not extract a unique state from an expansion history alone, because the power itself contains the covariance.

## 6. Executed example

Use the prescribed matter-era background a=(1+1.5t)²ᐟ³ and H=(1+1.5t)⁻¹ for 0≤t≤6. The scaled inputs are e0²=0.7, r=4, Vc=ℏ=c=1 and κ=(1.5,2.4,4.1). Each mode begins in its instantaneous vacuum. The geometry is prescribed for this exchange/state test; no self-consistent Friedmann solution or cosmological normalization is claimed.

| κ | Initial oscillator energy | Final energy | Integrated work | Final instantaneous n |
|---|---:|---:|---:|---:|
| 1.5 | 1.041500 | 0.227458 | −0.814042 | 0.0432741 |
| 2.4 | 1.282183 | 0.276365 | −1.005818 | 0.00880065 |
| 4.1 | 2.066978 | 0.445348 | −1.621630 | 0.00113975 |

The nonzero n is generated by the time-dependent quadratic dynamics, without an inserted Lindblad pump. It is not an independently predicted dark-matter abundance. The full metric energy differs from the tabulated canonical mode energy and is recorded separately in results.json.

The code evolves three independent representations: real covariances, complex oscillator mode functions, and instantaneous occupation/coherence. It also integrates canonical work and metric pressure work as separate state variables. The largest absolute discrepancies are 2.15×10⁻¹² for oscillator work, 3.81×10⁻¹² for metric pressure work, 4.76×10⁻¹¹ between mode-function and covariance evolution, and 1.52×10⁻¹¹ between occupation/coherence and covariance evolution. Reverse reconstruction from work using spline derivatives agrees to 1.30×10⁻⁵ in the declared units. There are **36 checks**, including the covariant time/spatial identity, sudden-quench controls, quantum invariant, and static-geometry control.

## 7. What is now available for the next stage

The geometric-work route now has an explicit homogeneous exchange law, its compensating metric contribution, state-evolution equations, and a reverse-state consistency test. These replace an arbitrary energy-injection function in this finite completion.

To turn this into an IHD source prediction, the remaining work is to justify the physical state preparation and continuum measure, establish the NETP-to-metric-source dictionary, and choose the spatial covariant completion. A self-consistent background and the pressure/shear response then determine whether any resulting component can cluster and lens appropriately. The present result provides no license to impose a stationary floor, dust pressure or a missing-mass normalization by hand.

## Sources and reproducibility

1. [IHD Observable Registry v11](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), §19 and subsequent closure status: governing homogeneous action and metric stress. The previously retrieved source excerpt is copied into this bundle. The exchange split and inverse-work derivation above are calculated here.
2. [IHD-WEB-011](https://chatgpt.com/library?file_id=libfile_ecbb882cdfc08191b1f9bb2055e27792&account_id=personal): distinction between the primitive trace, state normalization and one-way leakage energy budget. This study uses the inherited canonical-mode completion explicitly rather than silently equating it with that trace.
3. Á. Álvarez-Domínguez, L. J. Garay and M. Martín-Benito, [Generalized quantum Vlasov equation for particle creation and unitary dynamics](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.105.125012), Physical Review D 105, 125012 (2022), [full text](https://journals.aps.org/prd/pdf/10.1103/PhysRevD.105.125012). Primary reference for time-dependent oscillator/particle-number methods and their state/basis dependence; not an IHD identification.
4. B. L. Hu and E. Verdaguer, [Stochastic Gravity: Theory and Applications](https://arxiv.org/abs/0802.0658), Living Reviews in Relativity 11, 3 (2008): broader stress-expectation and backreaction context. The elementary Ward and covariance identities used here are derived and checked explicitly.

Run `python geometric_work.py` with numpy, scipy, sympy and matplotlib. The executed notebook includes the same runnable code and two standalone figures. The ZIP contains sources, numerical results and a SHA-256 manifest. No frozen calibration, earlier file, master ledger or Git repository is modified.
