# IHD-WEB-008 — Particular solutions and the clustered-source target

10 December 2026 · Information Horizon Dynamics

**Finite result:** solve the second-order forced-response problem, integrate the constitutive differential equation from WEB-006, and connect both to the coupled growing mode. A useful exact control explains the scale of WEB-005's low-amplitude zero-seed result: forcing an initially unperturbed pressureless channel does not restore the missing initial total growing amplitude. The constitutive equation also explicitly admits an energy linear in conserved occupation, with an optional constant vacuum-like term. These are conditions and solutions to test against IHD, not an independently derived physical occupation law or amplitude.

## 1. Identify the equations before solving

The earlier WEB-001/002 growth equation is homogeneous:

$$D_{,NN}+P(N)D_{,N}-Q(k,N)D=0,\quad
N=\ln a,\quad P=2+H_{,N}/H.$$

Its growing and decaying solutions were already obtained. A selected growing solution is a particular member of that homogeneous solution space. A forced particular solution appears when a source is retained explicitly:

$$\mathcal L y\equiv y_{,NN}+P y_{,N}+C y=S.$$

The new constitutive equation from WEB-006 is different: its independent variable is physical occupation density n, not time,

$$\boxed{\mathcal E_{,nn}-\frac{q_s(n)}n\mathcal E_{,n}=0,\qquad
q_s=\frac{c_s^2}{c^2}.}$$

This equation presumes a conserved, nondissipative, barotropic occupation-fluid description. Identifying that current in IHD remains an open physical input. WEB-007 tested one such interpretation and found that the frozen native inverse spectrum is too stiff at zero pressure. We therefore solve the equations with their assumptions visible instead of selecting an unphysical favorable constant.

There is also a forced field equation in WEB-003, with s=delta phi_B/M_lab:

$$s_{,NN}+(3+h)s_{,N}+
\left[K^2+\frac{3v_{xx}}{E^2}\right]s
=4x_{,N}\Phi_{,N}-\frac{6v_x}{E^2}\Phi.$$

It belongs to the same mathematical forced-ODE class. Its canonical propagation term K² gives unit rest-frame sound speed; finding a forced field solution does not turn it into the low-pressure occupation channel required by WEB-005. The source depends on the coupled metric, not an independently adjustable drive.

## 2. Exact retarded solution, including initial data

Let y1,y2 solve the homogeneous equation and define

$$W(N)=y_1y_{2,N}-y_{1,N}y_2,\qquad
W(N)=W(N_i)\exp\left[-\int_{N_i}^N P(u)du\right].$$

The normalized retarded Green function is

$$G(N,s)=\Theta(N-s)\frac{y_1(s)y_2(N)-y_2(s)y_1(N)}{W(s)}.$$

It obeys G(s,s)=0 and partial_N G(s+,s)=1. Hence

$$\boxed{y(N)=A y_1(N)+B y_2(N)+
\int_{N_i}^N G(N,s)S(s)\,ds.}$$

The integral has zero initial position and velocity. A and B carry the physical initial state. Changing them is a change of state, not a new response law. For the growth operator P=2+h, Abel's normalization becomes W proportional to 1/(a²H).

For constant coefficients and S=S0 exp(sigma N), an algebraic particular solution is

$$y_p=\frac{S_0e^{\sigma N}}{\sigma^2+P\sigma+C},$$

provided the denominator is nonzero. At a simple resonance,

$$\boxed{y_p=\frac{S_0N e^{\sigma N}}{2\sigma+P}.}$$

At a double root, y_p=(S0/2)N² exp(sigma N). Homogeneous terms must still be added to impose the chosen initial conditions. These expressions are verified symbolically and the variable-coefficient Green integral is independently compared with direct forced integration.

In the actual coupled cosmological system the metric responds to y. The Green representation remains valid as an integral equation; treating its drive as prescribed does not complete gravitational feedback. Constant-coefficient resonance formulas are local controls, not predictions of a cosmological resonance.

## 3. Derive the clustered response equation

In the linear subhorizon, low-background-pressure, negligible-shear approximation, combine the continuity and Euler equations with the gravitational constraint. Set K=ck/(aH), J=q_s K², and

$$B_b=\frac{4\pi G_*\bar\rho_b}{H^2},\qquad
B_C=\frac{4\pi G_*\bar\rho_C}{H^2}.$$

The resulting leading Newtonian equations are

$$\delta_{b,NN}+P\delta_{b,N}=B_b\delta_b+B_C\delta_C,$$
$$\boxed{\delta_{C,NN}+P\delta_{C,N}+(J-B_C)\delta_C=B_b\delta_b.}$$

The second equation has both a baryon-forced particular solution and self-gravity. It is not just a static susceptibility. For nonzero pressure this is a controlled leading approximation: background equation-of-state evolution, relativistic pressure terms, entropy perturbations, and anisotropic stress can require the fuller WEB-005 system or a new constitutive completion. The q_s=0 pressureless equations are the exact Newtonian dust limit used for the analytic result below.

Freeze coefficients and seek delta_b,delta_C proportional to exp(gamma N). With U=gamma²+P gamma, the determinant condition is

$$\boxed{U^2+(J-B_b-B_C)U-B_bJ=0.}$$

The growing branch has

$$U_+=\frac{B_b+B_C-J+
\sqrt{(J-B_b-B_C)^2+4B_bJ}}2,$$
$$\gamma_+=\frac{-P+\sqrt{P^2+4U_+}}2,\qquad
\frac{\delta_C}{\delta_b}=\frac{B_b}{U_++J-B_C}.$$

At J=0, U+=B_b+B_C and delta_C/delta_b=1. For large positive J, U+ approaches B_b and the channel contrast is approximately B_b/J. The four-dimensional evolution-matrix eigenvalues independently reproduce this dispersion relation. These results describe frozen coefficients, not a time-dependent cosmological integration.

## 4. Exact pressureless solutions reveal the amplitude requirement

For two separately conserved pressureless means, define constant fractions

$$f_b=\frac{\bar\rho_b}{\bar\rho_b+\bar\rho_C},\quad f_C=1-f_b,$$
$$\delta_T=f_b\delta_b+f_C\delta_C,\qquad d=\delta_C-\delta_b.$$

Taking the weighted sum and difference gives

$$\boxed{\delta_{T,NN}+P\delta_{T,N}-(B_b+B_C)\delta_T=0,}$$
$$\boxed{d_{,NN}+P d_{,N}=0.}$$

Therefore

$$d(N)=d_i+d_{,N,i}\int_{N_i}^N
\exp\left[-\int_{N_i}^{s}P(u)du\right]ds.$$

The relative velocity decays, but a relative-density offset need not vanish absolutely. Its fraction of a growing total can vanish. Thus eventual relative tracking and recovery of the absolute reference amplitude are different requirements.

With the WEB-005 mean target,

$$f_b=\frac{0.048281949664}{0.307511457}=0.15700862054.$$

Let D_ref solve the total pressureless equation with D_ref(N_i)=1 and the same initial baryon slope. If delta_C=delta_C,N=0 initially, the total initial density and slope are both f_b times the reference. Linearity gives the exact identity in this two-dust system,

$$\boxed{\delta_T(N)=f_bD_{\rm ref}(N).}$$

For identical background geometry and gravity, with these dust sources alone, the Weyl amplitude ratio is also f_b=15.700862%. The channel responds to the baryons, but that response redistributes participation in a growing mode whose total normalization was small from the start.

An explicit matter-era solution makes this transparent. For an Einstein-de Sitter control with P=1/2, B_b+B_C=3/2, let x=a/a_i. Choose delta_b,i=delta_b,N,i=1 and delta_C,i=delta_C,N,i=0. Then

$$\delta_T=f_bx,\qquad d=-3+2x^{-1/2},$$
$$\boxed{\delta_b=f_bx+f_C(3-2x^{-1/2}),\qquad
\delta_C=f_b(x-3+2x^{-1/2}).}$$

Direct four-variable integration verifies both density and velocity solutions. At x=10 the contrasts are 3.56591 and 1.19836 respectively; the reference is 10. These are transfer normalizations, not physically nonlinear initial density amplitudes.

WEB-005's fuller calculation gave approximately 15.69% for its zero-seed Weyl ratio. The exact control explains the scale and mechanism of that result. It is not an exact re-derivation of the fuller number, which includes its actual expansion, other perturbing sources, gauge constraints, and initial-condition conventions. No new integration of that full background is claimed here.

## 5. Solve the constitutive differential equation

Write e(n)=dE/dn. The equation becomes d ln e/d ln n=q_s(n), giving

$$\boxed{e(n)=e_0\exp\left[\int_{n_0}^n q_s(u)\,d\ln u\right],}$$
$$\boxed{\mathcal E(n)=\mathcal E(n_0)+e_0\int_{n_0}^n
\exp\left[\int_{n_0}^{v}q_s(u)\,d\ln u\right]dv.}$$

Here e0 has energy units, n has inverse-volume units, and E is energy per volume. Positive e0 gives positive enthalpy per occupation. The stable barotropic branch additionally requires q_s>=0.

For constant q_s=q other than −1,

$$\boxed{\mathcal E(n)=\mathcal E_0+
\frac{e_0n_0}{1+q}\left(\frac n{n_0}\right)^{1+q},\qquad
P=q\mathcal E-(1+q)\mathcal E_0.}$$

In the cold limit,

$$\boxed{\mathcal E(n)=\mathcal E_0+e_0n,\qquad P=-\mathcal E_0.}$$

The linear part has zero pressure; the constant part has vacuum-like pressure. If C denotes the clustered part alone with exactly zero mean pressure, its additive constant is zero after consistent sector bookkeeping. The constant in this equation must not automatically be equated with the full retained IHD background: the existing source includes geometry-dependent accessibility factors and need not be a constant physical energy density.

This derivation does not predict e0 n0. It shows exactly which two integration constants appear and what they mean physically. A small curvature determines response softness; the energy normalization and initial perturbation amplitude remain separate requirements.

## 6. Turn the solution into an explicit IHD spectral target

The source is still epsilon_I=Tr(E_A N_I). For a conditional transported subspace with physical density operator a^-3 times a comoving occupation operator, write

$$\mathcal E_C(a)=a^{-3}\operatorname{Tr}
[\widehat E_A(a)\widehat{\mathcal N}_C(a)].$$

A dust-like mean requires the following differential constraint:

$$\boxed{\operatorname{Tr}\left[
\widehat E_{A,N}\widehat{\mathcal N}_C+
\widehat E_A\widehat{\mathcal N}_{C,N}\right]=0.}$$

This includes the running scale, accessibility changes, and state evolution within the specified fixed measure/support. If these conventions vary, their derivatives and boundary fluxes must be added.

For one commuting channel the constraint has the explicit solution

$$\boxed{\mathcal N_C(a)=\mathcal N_C(a_i)
\frac{E_A(a_i)}{E_A(a)}.}$$

It keeps the energy-weighted comoving trace fixed. Unless E_A is constant, it changes the occupation number; it therefore does not establish the conserved physical occupation current assumed in the barotropic construction. It is an inverse matching trajectory, not a newly derived IHD kinetic law. Any proposed exchange/transport mechanism must produce this trajectory, its perturbations, and the compensating stresses. The internal spectral energy-flux equation and a physical spacetime conservation equation are not interchangeable without a dictionary between them.

For the desired growth history, an equally explicit inverse condition is

$$S_{\rm required}=\mathcal L_bD_{\rm target},\quad
\mathcal L_b=\partial_N^2+P\partial_N-B_b.$$

If D_target is the reference mode with total coefficient B_b+B_C,

$$\boxed{S_{\rm required}=B_CD_{\rm target}.}$$

This is the missing clustered gravitational source, expressed as a time-dependent drive. Different homogeneous integration constants cannot supply that drive throughout an interval when the operators differ. A complete solution must derive the required density and momentum together, prepare the correct growing-mode amplitude, and satisfy the pressure/shear constraints. Choosing the right particular solution by hand is inverse matching, not an explanation of its physical origin.

## 7. What has been established

The finite calculations close the mathematical solution forms: retarded forced response with initial data; ordinary and resonant particular solutions; the coupled pressureless growing and relative modes; constant and varying-compressibility constitutive solutions; and a single-channel inverse occupation trajectory. **21 checks pass.** Maximum discrepancies are about 2.38e-12 for Green quadrature versus direct forced integration, 1.91e-12 for the exact two-fluid solution, and 7.99e-15 for the collective eigenvalue test.

The next physical target is the actual IHD transport/exchange and metric response that realizes these source conditions without inserting the desired amplitude. In particular, the original frozen inverse-spectrum bound of WEB-007 is not evaded merely by solving another ODE: one must identify the changed transport, geometry response, or channel and recompute its stress consistently. No physical current, unique state, independent mass fraction, or observational success is claimed by these controls.

## Sources and reproduction

Run `python ode_solutions.py`; the notebook includes the same runnable calculation, recorded results, and two individual plots. `source_excerpts.json` retains the bounded source reads used here. Existing sources and frozen calibration are unchanged. Coefficient controls and the matter-era example are explicitly separate from the actual IHD-background integration in WEB-005.

- [WEB-002](https://chatgpt.com/library?file_id=libfile_e5099bbd83d08191902376e7fe656506&account_id=personal): earlier growth ODE, fundamental basis, and canonical background reconstruction.
- [WEB-003](https://chatgpt.com/library?file_id=libfile_23b5995c258c8191a94930d276bde8bf&account_id=personal): driven canonical-field equation and coupled metric constraints.
- [WEB-005](https://chatgpt.com/library?file_id=libfile_a72f93ef4b0c81919824994b53f6cb16&account_id=personal): conserved inverse target, relative-mode identity, and 15.69% zero-seed result.
- [WEB-006](https://chatgpt.com/library?file_id=libfile_ec9559155a9c8191a4f70e8e6e9ceb73&account_id=personal): conditional occupation-fluid action and constitutive curvature.
- [WEB-007](https://chatgpt.com/library?file_id=libfile_c0904de55008819195835f92fc11b1df&account_id=personal): spectral compression bound and limits of identifying canonical energy with metric stress.
- Ma and Bertschinger, [Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges](https://arxiv.org/abs/astro-ph/9506072), ApJ 455, 7 (1995): standard coupled perturbation equations.
- Hu, [Structure Formation with Generalized Dark Matter](https://arxiv.org/abs/astro-ph/9801234), ApJ 506, 485 (1998): why full stress properties, rather than the background equation of state alone, determine clustering. The IHD identification is not a result of these reference papers.
