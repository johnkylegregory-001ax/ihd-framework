# IHD-WEB-019 — Tensor coupling → spectral covariance → scalar curvature

11 December 2026 (Pacific) · Information Horizon Dynamics

**Result.** The tensor calculation sharpens WEB-018: a vanishing first metric vertex is not a vanishing tensor susceptibility. At the native spectral minimum, a second-variation shear contact survives. The recorded shear/curvature invariant also contributes equally to the local tensor time and spatial derivative coefficients in the tested completion. The same covariance moment that controls that tensor contribution enters the scalar lapse-derived density. We evaluate these shared moments for a finite family of noninverted spectral covariance shapes, then derive the scalar lapse vertex with its kinetic term included. No mode-density amplitude, width, mass fraction or lensing fit is claimed as an IHD prediction.

## Scope and assumptions

The order is tensor first, covariance second, scalar last. Continue the explicitly conditional WEB-018 spatial identification D=−Δ_γ; this does not reinstate the earlier rejected stand-alone spatial inverse-Laplacian theory as a causal completion. Use the recorded stiffness in units c=ℏ=1:

\[
F=D+E_*^2D^{-1/2}\Xi_R D^{-1/2},\quad
\Xi_R=\Theta^2/9+{}^{(3)}R/6+\sigma_{\mu\nu}\sigma^{\mu\nu}/6.
\]

E_* is held fixed under the variations here. Running E_* prescribed as a function of geometry would add terms and change several ratios below. On the flat FLRW background,

\[
\lambda=p^2,\quad F(p)=p^2+\frac{E_*^2H^2}{p^2},\quad
E=\sqrt F,\quad X_p=\nu_p/E_p,\quad Z_p=\nu_p E_p.
\]

The covariance state has zero first moments and is initially stationary. A physical mode measure is assumed only inside the diagnostic. For the numerical scan, use the finite excess covariance above a fixed reference so no divergent continuum vacuum energy is silently inserted. Baseline counterterms and reference stress remain fixed. The supplied records still do not select a unique full causal spatial action; the results below are exact consequences of the displayed terms and declared state paths, not proofs that other terms vanish.

## 1. Tensor coupling: go to the second metric variation

Write the spatial metric as γ_ij=a²(e^h)_ij with h traceless and transverse to linear order. Its determinant is a⁶. Set lapse to one and shift to zero for this tensor calculation. The usual quadratic tensor identities, up to spatial boundary terms, are

\[
\Theta=3H,\qquad
\sigma^2=\tfrac14\dot h_{ij}\dot h_{ij}+O(h^3),\qquad
{}^{(3)}R=-\frac1{4a^2}\partial_kh_{ij}\partial_kh_{ij}+O(h^3).
\]

These identities can also be read from the ADM tensor expansion in Gleyzes et al., Appendix B [1]. Here they are independently checked using the exact plus-polarization metric γ=a² diag(e^{h(t,z)},e^{-h(t,z)},1), calculating its spatial Christoffel symbols and Ricci scalar directly. Therefore

\[
\boxed{\Xi_R=H^2+\frac1{24}
\left[\dot h_{ij}^2-a^{-2}(\partial_kh_{ij})^2\right]+O(h^3).}
\]

The linear variation is zero, as in WEB-018. The quadratic variation is not.

### 1a. Geometric tensor derivative contact

For a homogeneous stationary covariance, define the positive moment

\[
\boxed{C_\Xi=\frac{E_*^2}{2V}\operatorname{Tr}(D^{-1}X)
=\frac{E_*^2}{2}\int d\mu(p)\frac{\nu(p)}{p^2E(p)}.}
\]

In the action convention L=kinetic−potential, variation of the potential gives −C_Ξ δΞ_R. The local contact from the displayed invariant is consequently

\[
\boxed{\Delta S_T^{(2)}=-\int dt\,d^3x\,a^3\frac{C_\Xi}{24}
\left[\dot h_{ij}^2-a^{-2}(\partial_kh_{ij})^2\right].}
\]

This is an explicit second-variation term. It does not require a nonzero field mean or a nonzero first tensor vertex. For this tensor parameterization, the ordinary scalar time-kinetic volume factor has no tensor variation; the geometric stiffness term itself contains the hdot² contribution. There can still be other kinetic/clock terms in the complete theory.

If the baseline tensor derivative action is M₀²/8 times the same bracket, this contact alone gives

\[
\boxed{M_{T,\mathrm{contact}}^2=M_0^2-C_\Xi/3.}
\]

It shifts the time- and spatial-derivative coefficients equally, so this term alone leaves c_T²=1. Positivity requires M₀²−C_Ξ/3>0 within this restricted derivative action. This is not a full stability proof or a measured Planck-mass bound: reference renormalization, other operators and the nonlocal state response remain relevant.

If this were the only derivative correction and other tensor stresses were omitted, its equation would contain damping 3H+d ln(M_T²)/dt. Thus an equal kinetic/gradient shift can alter wave normalization or damping without altering the local speed. No numerical propagation prediction is made here.

### 1b. A separate shear contact at the spectral minimum

Now freeze H and consider a homogeneous, volume-preserving plus strain h_ij=diag(h,−h,0). A fixed comoving mode has

\[
\lambda(h)=p_x^2e^{-h}+p_y^2e^h+p_z^2.
\]

At the minimum λ_*=E_*H, F_λ=0, so F_h=0. But

\[
\boxed{F_{hh}\big|_*=
\frac{2}{\lambda_*}(\lambda_h)^2,\qquad
\lambda_h=p_y^2-p_x^2.}
\]

For an isotropic narrow shell, ⟨(n_y²−n_x²)²⟩=4/15. Holding its action weights fixed during an adiabatic homogeneous deformation gives

\[
\boxed{\epsilon(h)=\epsilon_0\left[1+\frac{h^2}{15}+O(h^4)\right],
\qquad \epsilon_{,hh}(0)=\frac{2\epsilon_0}{15}.}
\]

At the minimum the explicit fixed-covariance contact gives the same second derivative, because the first stiffness derivative vanishes. A direct angular integration confirms the coefficient. Hence the conjugate shear force has a nonzero term linear in h despite the vanishing first energy derivative at h=0.

This is a finite shear response of the declared frozen-action state path. It is not a vacuum graviton mass. A constant strain accompanied by the corresponding coordinate transformation of the state is a different comparison and cannot be assigned physical elastic energy from this calculation. Redistribution can also relax the frozen shear response; its long-time value requires the actual memory/state dynamics. At finite wavevector, transitions to modes away from the minimum must be included.

The two contacts above have different origins: the first comes from Ξ_R's derivative terms; the second from D's nonlinear metric dependence at fixed Ξ_R. Neither is captured by looking only at F_h.

### 1c. Why this is not the complete native tensor response

The full tensor response combines second-variation contacts with the causal covariance response to first-order vertices, plus constraints and reference terms. Away from the minimum the first tensor vertex generally contributes. Even a state concentrated near the minimum can couple to off-shell modes at finite spatial wavevector.

Moreover, homogeneous data cannot exclude additional geometric operators A(t)σ²+B(t)R³: these vanish on flat FLRW but shift the tensor derivative action by A hdot²/4−B(∂h)²/(4a²). Their coefficients must be fixed by a spatial action or independent physics. The result here establishes that the recorded term already has a surviving tensor contact; it does not determine all permitted contributions.

## 2. Spectral covariance: identify what the tensor result depends on

For a stationary zero-mean quadratic state with no pair coherence, [E,𝓝₀]=0. This allows diagonal action weights ν(p), but does not fix them. Isotropy reduces their directional dependence. To avoid introducing a mode-weight inversion merely by an arbitrary internal binning, a useful diagnostic family is an excess covariance that decreases with energy:

\[
\boxed{w_\Delta(E)=A_\Delta
\exp\left[-\frac{E/E_{\min}-1}{\Delta}\right],\qquad \Delta>0.}
\]

Δ is a dimensionless spectral-width parameter, not an inferred temperature. The full quantum covariance could be ν_ref+w_Δ with a fixed admissible reference. This family is not derived as the native IHD PSD, an equilibrium distribution, or the outcome of the projected memory equation. It is a noninverted test family used to expose the dependence of all channels on the same weights.

For the calculation, assume the physical radial measure dμ=p²dp/(2π²), set E_*=H=1 and normalize the excess canonical energy to one in arbitrary units. This normalization merely removes a common amplitude when comparing ratios; it does not fit any measured mass or floor.

The same weights determine

\[
\epsilon=\int d\mu\,Ew,\qquad
C_\Xi=\frac{E_*^2}{2}\int d\mu\frac{w}{p^2E}.
\]

They also determine the adiabatic homogeneous shear curvature

\[
\epsilon_{,hh}=\int d\mu\,w
\left[\frac{4\lambda^2}{15}E_{,\lambda\lambda}
+\frac{2\lambda}{3}E_{,\lambda}\right].
\]

For broader distributions, this curvature includes the adiabatic state adjustment. It differs from the explicit frozen-covariance contact, which replaces E_λλ by F_λλ/(2E). Their difference is the negative state-response correction −F_λ²/(4E³) in E_λλ. At the minimum F_λ=0, so the distinction vanishes. No Markovian relaxation or irreversible thermalization is inferred from this adiabatic state path.

### Slow response and equal-energy branches

The WEB-018 slow kernel retains

\[
\delta\mathsf N_{ij}(\omega)=
\frac{(\nu_j-\nu_i)(V_b)_{ij}}
{\omega+i0^+-(E_i-E_j)}h_b(\omega)
\]

in the units used here. A smooth decreasing ν(E) makes the static divided difference [ν(E_i)−ν(E_j)]/(E_i−E_j) nonpositive. This fixes the sign of that state factor, not the complete gravitational susceptibility or all stability properties.

For the native dispersion, reciprocal eigenvalues λ_iλ_j=E_*²H² have equal energies. The chosen ν(E) assigns them equal weights; their slow driving numerator is zero at exact degeneracy. The spatial-gradient stiffness coefficient 1−E_*²H²/(λ_iλ_j) also vanishes. This cancellation is not restricted to both modes individually being at the minimum. Nearby unequal energies can still respond, and the static degenerate limit need not equal the finite-time exactly degenerate result.

An exactly degenerate populated shell therefore has no slow driving among its equal-weight on-shell modes. This does not remove transitions between that shell and off-shell modes. A finite bandwidth supplies additional transitions while changing the tensor and scalar moments together. Increasing bandwidth is not free: it also changes the stress response and the explicit momentum dependence.

## 3. Scalar curvature: include the lapse kinetic term

The inherited homogeneous canonical lapse action is

\[
S_Q=\frac12\sum_p\int dt\left[N^{-1}\dot Q_p^2-NF_p(N)Q_p^2\right].
\]

At fixed spatial geometry, H_proper=H/N. With E_* fixed,

\[
F_p(N)=p^2+\frac{E_*^2H^2}{N^2p^2},\qquad
\mathcal H_p(N)=\frac N2(P_p^2+F_p(N)Q_p^2).
\]

Vary N=1+Ψ. The density vertex is

\[
\boxed{\left.\frac{\partial\mathcal H_p}{\partial\Psi}\right|_0
=\frac12\left[P_p^2+
\left(p^2-\frac{E_*^2H^2}{p^2}\right)Q_p^2\right].}
\]

The P² term matters. Taking the stationary covariance expectation gives

\[
\boxed{\rho_p=\nu_p\frac{p^2}{E_p},\qquad
(V_\Psi)_{pp}=\frac{p^2}{E_p}.}
\]

At the spectral minimum, V_Ψ=E/2: the scalar lapse vertex survives. The mean gravitational density in this homogeneous diagnostic is half the canonical oscillator energy for a state entirely on that shell. This is a consequence of the geometric H dependence and fixed E_* assumption, not a universal IHD mass fraction.

Summing the modes gives a link between the scalar source and the tensor derivative contact:

\[
\boxed{\rho=\epsilon-2H^2C_\Xi,\qquad
M_{T,\mathrm{contact}}^2=M_0^2-\frac{\epsilon-\rho}{6H^2}.}
\]

Here ρ and ε denote the contribution evaluated with the same state/reference prescription. It is inconsistent to choose the tensor coefficient and the scalar normalization independently while claiming both come from this single displayed covariance sector.

### A conditional finite-mode lapse vertex

For a fixed-Hilbert-space continuation with symmetric ordering {N,F}/2 in the Q block, δG_PP=Ψ, δG_QQ={Ψ,F₀}/2+δF_Ξ, and δΞ_R=−2H²Ψ for a pure lapse perturbation. This gives

\[
\boxed{(V_\Psi)_{ij}=
\frac{(E_i+E_j)^2-4B_{ij}}{4\sqrt{E_iE_j}},\qquad
B_{ij}=\frac{E_*^2H^2}{\sqrt{\lambda_i\lambda_j}},}
\]

per matrix element of Ψ. Its diagonal limit is the homogeneous result above. Symmetric ordering here is an explicit spatial diagnostic choice; further allowed gradient/clock terms are not fixed by the homogeneous action.

For the scalar spatial perturbation Φ, the previously derived stiffness contribution remains

\[
\delta F_{+,-}=
\left(1-\frac{E_*^2H^2}{\lambda_+\lambda_-}\right)
\frac{2p^2+K^2}{a^2}\Phi
+\frac{E_*^2}{\sqrt{\lambda_+\lambda_-}}
\left[-2H(\dot\Phi+H\Psi)-\frac{2K^2}{3a^2}\Phi\right].
\]

The corresponding Hamiltonian stiffness vertex is δF/(2√(E_+E_-)). A complete scalar calculation must additionally vary the canonical kinetic/basis terms, shift, measure, clock and constraints, and add the second-variation contacts. The coefficient above is not independently a complete δρ, δp or anisotropic-stress response. In particular, a large K²/H² factor in this one term cannot be declared a gravitational enhancement before solving the coupled constraints.

## 4. Executed spectral comparison

All quantities below are dimensionless ratios of the *same* chosen excess-covariance state. E_*=H=1; no cosmological amplitude is assigned.

| Width Δ | H² C_Ξ / ε | ρ / ε | Adiabatic ε_,hh / ε |
|---:|---:|---:|---:|
| Narrow-shell limit | 0.250000 | 0.500000 | 0.133333 |
| 0.003 | 0.247753 | 0.504493 | 0.134728 |
| 0.010 | 0.242539 | 0.514922 | 0.137944 |
| 0.030 | 0.227880 | 0.544240 | 0.146830 |
| 0.100 | 0.180213 | 0.639573 | 0.174456 |
| 0.300 | 0.085129 | 0.829743 | 0.225428 |
| 1.000 | 0.008789 | 0.982422 | 0.262800 |

Broadening this test family reduces the geometric tensor contact relative to canonical energy and increases the fraction entering the homogeneous lapse density. Its adiabatic shear curvature also increases. The script records an explicit scale-factor pressure diagnostic, but that is not the full p_I=p_a+J_Hdot/3+HJ_H, and it must not be used alone to declare coldness. A small mean pressure would not by itself establish a small compression derivative either, as WEB-007 demonstrated.

## 5. Interpretation and boundary of the result

The tensor-first ordering was useful: it exposed a surviving second-variation response before assigning a new state law. It also produced a shared moment C_Ξ that can be carried consistently through the spectral and scalar calculations.

What is established within the declared diagnostic:

- The vanishing first tensor stiffness vertex does not remove shear response or the geometric tensor derivative contact.
- The recorded Ξ_R term alone shifts both tensor derivative coefficients equally, with a definite sign and a necessary positivity condition.
- One covariance function determines tensor, energy and scalar-density moments together.
- The homogeneous scalar lapse vertex survives at the native minimum after the kinetic term is included.

What remains unselected: the native covariance law, its physical spatial measure and support, the complete causal metric action including running scales if present, the reference/renormalization contribution, and the full retarded scalar stress/constraint solution. The state family here is a diagnostic, not that missing native selection. There is still no derived excess-mass magnitude, density growth curve or lensing fit. No frozen background calibration was changed.

## Verification and reproduction

Run `python tensor_state_scalar.py`. All 34 checks pass. They include a direct spatial Ricci calculation, tensor expansion and shear identities, the second stiffness derivative, independent angular integration of the shear energy, finite spectral quadratures, reciprocal-branch cancellations, the complete homogeneous lapse variation, and the shared tensor/scalar moment identity. The notebook cells were executed through IPython. The figure is a conditional theoretical control, not data. The ZIP includes the report, notebook, script, results, provenance and SHA-256 manifest.

## Sources

1. J. Gleyzes, D. Langlois, F. Piazza and F. Vernizzi, Essential Building Blocks of Dark Energy, arXiv:1304.4840, Appendix B, https://arxiv.org/abs/1304.4840 . Primary source for the ADM tensor-action organization and tensor metric identities. The IHD-specific coefficients and numerical comparisons above are independently derived; this paper does not validate them as a physical IHD completion.
2. IHD-WEB-018, weighted covariance and conditional metric vertices: https://chatgpt.com/library?file_id=libfile_5f6acb5884ec8191a928fd514208c928&account_id=personal .
3. IHD-WEB-017, exact projected covariance memory and slow-channel response: https://chatgpt.com/library?file_id=libfile_3ee0de80ca9c8191ab4f53771d0e03d9&account_id=personal .
4. IHD-WEB-012, homogeneous lapse variation and distinction between canonical energy and metric stress: https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal .
5. IHD-WEB-015, spatial-completion ambiguity: https://chatgpt.com/library?file_id=libfile_983d75ea64b081918bb3fe04358b99aa&account_id=personal .
