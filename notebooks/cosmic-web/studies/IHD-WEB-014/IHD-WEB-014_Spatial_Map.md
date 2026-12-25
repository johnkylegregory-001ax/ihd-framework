# IHD-WEB-014 — Recovering the spatial map and separating its physical scales

Information Horizon Dynamics · 10 December 2026 (Pacific)

**Result.** Revision 9.1 already supplies a physical-energy-to-internal-coordinate map. On its photon interpretation this fixes a wavelength map, conditional on the selected coupling branch and reference energy. It does not identify those photon wavelengths with the spatial modes of the IHD stress response. The existing collective mismatch action permits a spatial extension, but its gradient coefficient is independent of the homogeneous equations. A minimal such extension has no linear stress about the exactly matched, stationary mismatch state. These distinctions make the next physical input precise without fitting the missing-mass amplitude.

## 1. Correction of emphasis after WEB-013

WEB-013 correctly required a physical identification before assigning a Fourier mode measure to the IHD internal spectrum. Its discussion was incomplete because it did not carry forward the explicit map in Revision 9.1, sections 7–9. The record does not lack every absolute spectral map. It already has an energy-anchored map; what is not established is its promotion into the spatial state and metric coupling of the information sector.

The recovered statements are:

\[
u=\ln(q/q_*),\qquad s=\ln(E/E_c),\qquad
E_c=\sqrt{E_{\min}E_{\max}},\qquad u=\sigma s,\quad \sigma=\pm1.
\]

Revision 9.1 quotes \(E_c\simeq2.681\,\mathrm{TeV}\) for its thermal/Planck reference construction. The orientation-preserving branch couples through the ordinary internal energy leg; the reflected branch couples through the inverse/geometric leg. The scalar norm alone cannot select the sign. The matching potential and branch selection are minimal closure assumptions in that source, not consequences of a completed nonlinear theory.

The internal balance label is

\[
q_*=a\sqrt{HE_*/(\hbar c^2)},\qquad
q=q_*\left(\frac{E}{E_c}\right)^\sigma.
\]

This explicitly differs from setting internal q equal to a physical photon wavevector.

## 2. The recovered photon wavelength map

For physical photons in a locally measured frame, \(E_\gamma=\hbar ck_\gamma\). Thus at exact spectral matching,

\[
\boxed{k_\gamma(u)=k_c e^{\sigma u},\qquad
k_c=\frac{E_c}{\hbar c}},\qquad
\boxed{\lambda_\gamma(u)=\lambda_c e^{-\sigma u},\quad
\lambda_c=\frac{2\pi\hbar c}{E_c}}.
\]

The quoted reference pivot gives, to its warranted precision,

\[
k_c\simeq1.359\times10^{19}\ \mathrm{m^{-1}},\quad
\lambda_c\simeq4.625\times10^{-19}\ \mathrm m.
\]

The reduced length \(k_c^{-1}\simeq7.360\times10^{-20}\,\mathrm m\) is not the full wavelength; the factor of \(2\pi\) matters. The pivot is a geometric center of a stipulated broad energy interval, not evidence that modes near 2.681 TeV dominate the information state or that the interval is a measured photon population.

Define a branch-dependent mismatch \(\varphi=u-\sigma s\), so the positive branch reproduces Revision 9.1's mismatch field. We use lower-case varphi to avoid confusion with the metric potential Phi. Then

\[
s=\sigma(u-\varphi),\qquad
\boxed{k_\gamma(u,x,t)=k_c(t)e^{\sigma[u-\varphi(u,x,t)]}}.
\]

This is a map of spectral labels. Spatial dependence in this formula does not, by itself, construct a global Fourier basis or a causal field theory. A local wavelength interpretation requires a suitable local mode or eikonal description; global modes require eigenfunctions, phases, boundary conditions and an inner product.

The two energies must also remain distinct:

\[
E_\gamma=E_c e^{\sigma(u-\varphi)},\qquad
E_A(u)=\sqrt{2\hbar HE_*\cosh(2u)}.
\]

The second is the IHD norm energy inherited from Revision 9.1. Replacing one by the other, or combining the photon measure with the IHD norm energy as though that were already a derived particle model, requires a physical state/coupling dictionary. Revision 15.4 continues to define the source as \(\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I)\).

## 3. What the map does to physical mode counting

For physical three-dimensional isotropic Fourier modes with genuine degeneracy g, the per-volume radial measure is \(gk^2dk/(2\pi^2)\). It is exact in the flat continuum limit; on curved bounded spatial domains the leading large-eigenvalue counting is governed by the corresponding Weyl asymptotics [4]. A count of spectral labels alone is not a count of physical modes.

Pulling the flat measure back through the photon map gives

\[
\boxed{\mathcal M_\sigma(u)=\frac{gk_c^3}{2\pi^2}
 e^{3\sigma(u-\varphi)}\left|1-\partial_u\varphi\right|}.
\]

At exact matching, \(\mathcal M_\sigma=gk_c^3e^{3\sigma u}/(2\pi^2)\). For photons g=2; this value must not be silently assigned to the IHD sector. For a small mismatch at fixed pivot, while the map remains monotonic,

\[
\boxed{\delta\ln\mathcal M=-3\sigma\varphi-\partial_u\varphi}.
\]

A varying pivot adds \(3\delta\ln k_c\). At \(\partial_u\varphi=1\) the local map loses invertibility; a one-to-one branch treatment then fails and any multiple preimages require appropriate accounting.

If a physical number density per unit u, \(\nu_I(u)=dn_I/du\), is already supplied by a density-normalized information state, the conditional occupation dictionary is

\[
\nu_I(u)=\mathcal M_\sigma(u)f_I(u).
\]

Multiplying an already normalized density by the mode measure again double counts the volume normalization. Conversely, a log-flat density \(\nu_I\) implies \(f_I\propto e^{-3\sigma u}\) at matching; it is not constant occupation of Fourier modes. A log-flat accessibility weighting is likewise not, without further argument, a physical density of states.

Changing coordinates cannot create energy. When this map is merely a reparameterization, the integration bounds, occupation and energy transform with the Jacobian. The code checks exact integral invariance for both branches with a nonconstant mismatch. A change in the Jacobian alone is not evidence of a density perturbation. A physical mismatch response instead requires a specified state evolution and coupling.

### Time evolution also needs a declared pivot policy

For freely redshifting photons, \(d\ln k_\gamma/dt=-H\). At exact matching,

\[
\dot u=\sigma\left[-H-\frac{d\ln k_c}{dt}\right].
\]

A fixed reference pivot gives \(\dot u=-\sigma H\). If one instead defines a moving pivot from a thermal lower endpoint proportional to a^-1 and a fixed upper endpoint, then \(k_c\propto a^{-1/2}\) and \(\dot u=-\sigma H/2\); the corresponding interval width also changes. That moving-endpoint convention must not be mixed silently with Revision 9.1's fixed global u-support convention. These are conditional transport statements, not a newly selected IHD state law.

## 4. The collective response length is a different object

Revision 9.1, sections 12–14, supplies a homogeneous collective mismatch action, inertia Z_phi and restoring energy density epsilon_I. A minimal local spatial extension to investigate is

\[
S_\varphi=\int dt\,d^3x\,a^3\left[
\frac{Z_\varphi(t)}2\dot\varphi^2
-\frac{Y(t)}{2a^2}|\nabla\varphi|^2
-\epsilon_I(t)(\cosh\varphi-1)+j\varphi\right].
\]

Here x is a comoving length coordinate and a is dimensionless. **This gradient term and source are a proposed control extension, not a derived native IHD spatial action.** The external j is a probe, not an identified matter or metric coupling. Varying this action gives

\[
Z_\varphi\ddot\varphi+(3HZ_\varphi+\dot Z_\varphi)\dot\varphi
-\frac{Y}{a^2}\nabla^2\varphi+\epsilon_I\sinh\varphi=j.
\]

Every spatially homogeneous solution is independent of Y. Consequently, neither the homogeneous ODE nor its exact time histories can select this coefficient. The numerical control compares three distinct positive values of Y with identical homogeneous trajectories.

| Quantity | Meaning | SI units |
|---|---|---|
| varphi | Dimensionless spectral mismatch | 1 |
| Z_phi | Collective kinetic coefficient | J s² m⁻³ |
| Y | Collective spatial-gradient coefficient | J m⁻¹ |
| epsilon_I | Restoring energy density in this reduction | J m⁻³ |
| j | External source conjugate to mismatch | J m⁻³ |
| c_I²=Y/Z_phi | Squared characteristic speed of this local scalar control | m² s⁻² |
| omega_map²=epsilon_I/Z_phi | Homogeneous restoring frequency squared | s⁻² |

On a frozen background, the linearized dispersion and static range are

\[
\omega^2(k)=\omega_{\rm map}^2+c_I^2k^2,
\qquad
\boxed{\ell_{\rm map}=\sqrt{\frac{Y}{\epsilon_I}}
=\frac{c_I}{\omega_{\rm map}}}.
\]

Here k is the collective perturbation's physical wavenumber, not the photon carrier wavevector and not the internal q. Positive Z_phi, Y and epsilon_I give a healthy uncoupled quadratic scalar on the declared background. Requiring its characteristic cone to lie within the metric light cone would additionally impose c_I<=c. This does not establish stability or constraints of a fully coupled gravitational theory.

Assuming a single minimally coupled Lorentz-covariant scalar kinetic term would set \(Y=c^2Z_\varphi\). That is an additional action choice. A clock-dependent medium or information sector can have independent temporal and spatial kinetic terms. Covariance alone does not eliminate that possibility.

For frozen coefficients and a static probe,

\[
\varphi_{\mathbf k}=\frac{j_{\mathbf k}}{\epsilon_I+Yk^2},\qquad
G(r)=\frac{e^{-r/\ell_{\rm map}}}{4\pi Yr},
\qquad \varphi(\mathbf x)=\int d^3x'\,G(|\mathbf x-\mathbf x'|)j(\mathbf x').
\]

The code verifies the radial field equation, point-source flux and integrated normalization \(\int G\,d^3x=1/\epsilon_I\), and compares the real-space convolution with an independent Fourier integral for a smooth source. This is a frozen-background static Green function, not a cosmological quasistatic approximation justified on horizon timescales. If the background changes appreciably during response, use the full time-dependent retarded equation.

## 5. A necessary gravitational-source check

For this minimal added mismatch sector, expand about \(\bar\varphi=0\), \(\dot{\bar\varphi}=0\), with no background probe. Its energy begins as

\[
\rho_\varphi^{(2)}=
\frac{Z_\varphi}{2}(\delta\dot\varphi)^2
+\frac{Y}{2a^2}|\nabla\delta\varphi|^2
+\frac{\epsilon_I}{2}(\delta\varphi)^2.
\]

There is no linear mismatch stress: \(\delta T_{\mu\nu}^{\varphi}=0\) for the minimal completion at this background. The code explicitly checks the vanishing first derivative of the energy and its nonzero quadratic term. Metric-dependent coefficients multiplying these quadratic expressions do not by themselves change that perturbative order about zero mismatch.

This statement does **not** remove the stationary IHD floor or say that every IHD realization has zero linear stress. It says that adding this simple mismatch field to an exactly matched background does not, by itself, supply the desired linear clustered gravitational source. A nontrivial background, a derived mixing/nonminimal coupling, or a separately specified response of the full information stress could change the result. Those alternatives require their own complete action and conservation calculation. Treating j as a gravitational source without deriving that coupling would skip precisely the missing step.

## 6. Executed scope and next physical target

The source map has been recovered rather than replaced. Its photon wavelength scale is explicit. The transformed mode measure, occupation dictionary, and reparameterization invariance have been checked. The collective spatial extension has a derived conditional response length and a verified static Green function, with its free gradient coefficient and lack of linear matched-state stress exposed.

There are **22 checks** in the executed notebook. They are mathematical and numerical controls, not empirical validation. No mass deficit, cosmological normalization, occupation amplitude, or fitted lensing signal enters the computation.

The next physical target is the native finite-spatial-wavevector quadratic action: it must determine the spatial kinetic coefficient and any mixing between mismatch, clock and metric, while supplying the physical mode/state dictionary. Deriving only another homogeneous frequency will not determine those quantities. The earlier failed stand-alone inverse-Laplacian realization remains outside the accepted physical scope.

## Sources and reproduction

1. [Revision 9.1 theoretical addendum](https://chatgpt.com/library?file_id=libfile_74bb7f46b7788191abdad40a84532b9d&account_id=personal), sections 5 and 7–14, pp. 9–16: internal balance, physical-energy map, branch selection and mismatch action. Retrieved source text is bundled. Historical numerical background coefficients in that revision were not imported as current calibration.
2. [Revision 15.4](https://chatgpt.com/library?file_id=libfile_5989e8cde1d88191969e85c635a61cf5&account_id=personal), pp. 3–4: norm-energy operator and primitive information-density trace. The spectral map alone does not set this trace's physical state amplitude.
3. [IHD-WEB-013](https://chatgpt.com/library?file_id=libfile_6ffb33b1716c81919d5209f60c2595ff&account_id=personal): spatial state reconstruction, physical mode measure and exchanging-sector gravitational interface. Section 1 above sharpens its discussion of the missing physical map.
4. V. Ivrii, [100 years of Weyl's law](https://arxiv.org/pdf/1608.03963), introduction, Eq. (1.1.1): leading eigenvalue counting for the spatial Laplacian. This standard result does not establish a spatial embedding for IHD.

Run `python spatial_map.py` with numpy, scipy, sympy and matplotlib. The executed notebook contains the runnable calculation and two separate figures. The ZIP includes source excerpts, this derivation, results and a SHA-256 manifest.
