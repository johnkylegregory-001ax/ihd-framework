# IHD-WEB-018 — Physical measure, wave energy, and weighted spatial metric response

11 December 2026 (Pacific) · Information Horizon Dynamics

**Question.** What are the physical measure and energy prescription in WEB-017? Does the zero-mean/covariance mechanism apply to gravitational waves? How do covariance weights enter the native spatial metric coupling?

**Result.** Proper-volume mode counting fixes a measure once physical modes are identified; the supplied energy trace does not identify that measure for internal labels by itself. Gravitational waves give an established example of zero-mean fluctuations with nonzero averaged stress in the short-wavelength regime. For the coarse-grained information state, the complete Hermitian action covariance retains momentum coherences omitted by an energy-only trace. Its slow linear response is driven by a commutator of the metric Hamiltonian vertex with the background covariance. We derive that vertex from the quadratic Hamiltonian, distinguish it from the derivative of the square-root spectrum, and evaluate a conditional spatial variation of the recorded accessibility operator. This variation separates tensor shear and scalar curvature response and identifies a cancellation of the tensor stiffness vertex at the spectral minimum. It does not complete the native spatial action or establish a clustered mass amplitude.

## 1. The physical measure means modes per proper volume

Let γ_ij be the metric on a spatial slice and let k_hat denote wavevector components measured in a local orthonormal frame. Proper volume and the equal-time local mode measure are

\[
dV_{\rm prop}=\sqrt\gamma\,d^3x,\qquad
\frac{dN_{\rm modes}}{dV_{\rm prop}}=
\sum_\lambda\frac{d^3k_{\hat\imath}}{(2\pi)^3}.
\]

The polarization/independent-field index λ is summed explicitly. For isotropic modes with actual degeneracy g,

\[
\boxed{d\mu(k)=\frac{gk^2dk}{2\pi^2}
=\frac{gk^3}{2\pi^2}\,d\ln k.}
\]

This is a mode count, not an occupation or variance. The equal-time phase-space count can equivalently be expressed as d³x d³p_cov/(2πℏ)³ = dV_prop d³p_hat/(2πℏ)³. This should not be confused with the different Lorentz-invariant on-shell integration measure used in scattering amplitudes. On bounded/curved domains, use the actual normalized spatial eigenmodes; the local continuum count is the flat or appropriate short-wavelength limit.

For a genuine physical Fourier basis in flat FLRW, 1/(a³V_c) Σ_kc becomes ∫d³k_phys/(2π)³. A real field's paired ±k convention must be counted consistently rather than adding an extra degeneracy. There are two physical tensor polarizations for GR waves in this regime. The information sector's g is not established by calling its fluctuations gravitational.

For a monotonic physical map k=k(u,x,t),

\[
\boxed{d\mu=\mathcal M(u,x,t)du,\quad
\mathcal M=\frac{gk^3}{2\pi^2}
\left|\frac{\partial\ln k}{\partial u}\right|.}
\]

Rev9.1/WEB-014 already supplies the conditional photon map k_gamma=k_c exp(σu), with k_c=E_c/(ℏc) and σ=±1. Its measure is g k_c³ exp(3σu)/(2π²) du. That photon map is not yet a demonstrated mode basis for the IHD information stress. E_gamma=ℏc k_gamma also differs from the native E_A(u). Combining this measure with E_A and its covariance requires that physical identification; it is not implied by the map alone.

If N_I already includes density normalization and mode degeneracy, the trace includes this count. Multiplying it by another mode-density factor would double count. A change of integration coordinate with all quantities transformed does not create a density perturbation.

## 2. The energy prescription specifies which source is being calculated

There are three distinct operations:

1. **Finite-band effective Hamiltonian energy.** Given a canonical action, physical finite measure, state covariance and validity band, ε_can=Tr(E N_cg) is well-defined. It includes whatever reference contribution that Hamiltonian/state prescription retains. A physically motivated band limit differs from a regulator inserted merely to control a divergent integral.
2. **Response about the chosen background.** Keep the specified background information floor and calculate its perturbation, including state, volume and metric-vertex changes. Subtracting the unperturbed value for bookkeeping does not set the physical background source to zero. WEB-017's δU=(Tr(G₀δΣ)+Tr(δGΣ₀))/2 is the canonical version.
3. **Gravitating continuum stress.** Derive the stress from the full covariant effective action, including any required renormalization and finite gravitational counterterms. In a Lorentzian matter-action convention, \(\langle T_{\mu\nu}\rangle_{\rm ren}=-2\,\delta\Gamma_{\rm ren}/(\sqrt{-g}\,\delta g^{\mu\nu})\), with the appropriate in-in/state prescription for causal expectation values. Renormalization conditions are fixed consistently, not readjusted to obtain a desired missing-mass response.

For a flat stationary quantum oscillator, normal ordering can define excitation energy E n relative to its specified vacuum, whereas the raw symmetric covariance gives E(n+1/2). That simple choice is not a generally covariant prescription for a changing geometry. Nor does raw positive zero-point energy by itself predict the renormalized cosmological source. A quantum continuum calculation needs its action, state admissibility, regulator and renormalization conditions stated. A measured classical finite-band PSD need not be relabeled a quantum vacuum calculation.

For this research sequence, retain the existing IHD baseline normalization and derive its additional spatial response with the same action/reference prescription. The frozen cosmological calibration is not changed. The inherited homogeneous trial action already illustrates why metric energy differs from oscillator energy:

\[
\rho_I=\epsilon_{\rm can}-HJ_H,\quad
p_I=p_a+\dot J_H/3+HJ_H.
\]

Thus neither setting the mean field to zero nor choosing a normal-ordering convention supplies the full stress.

## 3. Gravitational waves are a concrete covariance example

For high-frequency transverse-traceless waves on a slowly varying background, choose an averaging scale satisfying λ_GW ≪ L_avg ≪ L_background. Isaacson's leading effective stress is

\[
\boxed{t^{\rm GW}_{\mu\nu}=
\frac{c^4}{32\pi G}
\left\langle\bar\nabla_\mu h^{\rm TT}_{ij}
\bar\nabla_\nu h^{\rm TT}_{ij}\right\rangle,}
\]

where spatial contractions are evaluated in the corresponding local background frame and x⁰=ct. The local energy density becomes

\[
\boxed{\epsilon_{\rm GW}=
\frac{c^2}{32\pi G}\left\langle\dot h^{\rm TT}_{ij}
\dot h^{\rm TT}_{ij}\right\rangle.}
\]

The averaged strain can vanish while the derivative covariance is nonzero. The mean-zero field nevertheless sources background curvature through its averaged quadratic stress [1]. The coefficient and tensor contraction come from GR's action; they are not obtained just by assigning an energy to a scalar noise amplitude. Stein and Yunes [7] formulate the action-variation approach and show why a modified gravitational action requires its own effective wave stress calculation.

To make a PSD prescription unambiguous, define a *contracted* one-sided PSD by \(\langle h_{ij}^{\rm TT}h_{ij}^{\rm TT}\rangle=\int_0^\infty S_h^{\rm contr}(f)df\). For a stationary finite-band signal in the regime above,

\[
\epsilon_{\rm GW}=\frac{c^2}{32\pi G}
\int_0^\infty(2\pi f)^2S_h^{\rm contr}(f)df.
\]

This convention already includes the contraction/polarization factors; it must not be substituted unmodified for a differently defined detector strain PSD. Detector response and angular sensitivity must first be accounted for.

An isotropic freely propagating short-wavelength background has p_GW=ε_GW/3 and ε_GW∝a⁻⁴. This follows from null propagation, isotropic averaging of n_i n_j, and redshift: physical mode density contributes a⁻³ and mode energy a⁻¹. A slowly varying wave envelope alone does not turn this radiation stress into a cold component. The averaging formula also should not be extrapolated to wavelengths comparable to the curvature radius. For quantum vacuum tensor fluctuations, Negro and Patil [2] emphasize covariant renormalization before applying the short-wavelength averaging approximation.

This is the direct analogy relevant to IHD: zero-mean correlations can gravitate. It does not identify the IHD field with ordinary gravitational waves, or establish the IHD pressure and shear.

## 4. Complete the weighted covariance, including momentum coherence

On a frozen background, define canonical complex amplitudes

\[
a=\frac{\Omega^{1/2}Q+i\Omega^{-1/2}P}{\sqrt{2\hbar}},\qquad
\mathsf N_{ij}=\tfrac12\langle a_i a_j^\dagger+a_j^\dagger a_i\rangle.
\]

For a classical stochastic field these are complex mode amplitudes; the corresponding symmetrization is redundant. For quantized modes \(\mathsf N_{ij}=\langle a_j^\dagger a_i\rangle+\delta_{ij}/2\). With C_ij=⟨{Q_i,P_j}⟩/2,

\[
\boxed{\mathsf N=\frac1{2\hbar}\left[
\Omega^{1/2}X\Omega^{1/2}+\Omega^{-1/2}Z\Omega^{-1/2}
+i\left(\Omega^{-1/2}C^T\Omega^{1/2}
-\Omega^{1/2}C\Omega^{-1/2}\right)\right].}
\]

It is Hermitian. WEB-017's energy-equivalent N_cg is Re(𝓝)/V for real canonical covariances. The imaginary, antisymmetric coherence does not contribute to Tr(ℏΩ𝓝) on this diagonal background, but can contribute to momentum-sensitive observables and evolution. An energy-only trace therefore compresses away information relevant to spatial response.

The anomalous covariance

\[
\mathsf M=\langle aa^T\rangle=
\frac1{2\hbar}\left[\Omega^{1/2}X\Omega^{1/2}
-\Omega^{-1/2}Z\Omega^{-1/2}
+i(\Omega^{1/2}C\Omega^{-1/2}+\Omega^{-1/2}C^T\Omega^{1/2})\right]
\]

retains the pair/squeezing channel. A complete covariance description includes both 𝓝 and 𝓜. The following slow-channel result assumes a stationary background 𝓝₀=diag(ν_i), 𝓜₀=0 and a frozen canonical basis. A changing basis adds connection/squeezing terms as in WEB-012.

## 5. Derive the spatial Hamiltonian vertex before weighting it

For z=(Q,P), write z=W a+W* a† with

\[
W=\sqrt{\hbar/2}\begin{pmatrix}\Omega^{-1/2}\\-i\Omega^{1/2}\end{pmatrix}.
\]

If a metric component h_b changes the quadratic Hamiltonian by zᵀG_b z h_b/2, the action-preserving and pair coefficients are

\[
\boxed{V_b=W^\dagger G_b W,\qquad B_b=W^T G_b W.}
\]

The first multiplies a†V_b a (plus its reference constant); the second multiplies aa and its conjugate. These coefficients include kinetic, stiffness, and mixed canonical contributions when present. Lapse, shift, spatial scalar and tensor variations generally have different G_b. A spatial eigenvalue derivative alone is not their full substitute.

For a pure stiffness perturbation δF=δK_A/ℏ²,

\[
\boxed{(V_{\rm stiff})_{ij}=
\frac{\hbar\,\delta F_{ij}}{2\sqrt{\omega_i\omega_j}}
=\frac{\delta K_{A,ij}}{2\sqrt{E_iE_j}}.}
\]

On the other hand, differentiating the energy operator E=√K_A gives the Sylvester equation

\[
E\,\delta E+\delta E\,E=\delta K_A,
\qquad
\boxed{\delta E_{ij}=\frac{\delta K_{A,ij}}{E_i+E_j}.}
\]

The ratio is (E_i+E_j)/(2√(E_iE_j)). The two agree for equal energies, and differ at second order in a small relative splitting. They are not interchangeable for general off-diagonal response. Changing to an instantaneous normal-mode basis also changes the state/basis and cannot erase the missing dynamical terms.

The stationary action covariance then has the first-order slow equation

\[
\boxed{i\hbar\,\delta\dot{\mathsf N}=[E,\delta\mathsf N]
+\sum_b[V_b,\mathsf N_0]h_b.}
\]

It is exact in the number-conserving quadratic sector. For the full quadratic perturbation about 𝓜₀=0, it is also the first-order equation for this channel; the pair covariance has its own first-order response and contributes separately to the full stress. With h_b∝exp(−iω_ext t),

\[
\boxed{\delta\mathsf N_{ij}(\omega_{\rm ext})=
\sum_b\frac{(\nu_j-\nu_i)(V_b)_{ij}}
{\hbar(\omega_{\rm ext}+i0^+)-(E_i-E_j)}h_b.}
\]

For a generalized source with vertex V_a,

\[
\boxed{\chi^{\rm slow}_{ab}(\omega_{\rm ext})=
\frac1V\sum_{ij}
\frac{(\nu_j-\nu_i)(V_a)_{ji}(V_b)_{ij}}
{\hbar(\omega_{\rm ext}+i0^+)-(E_i-E_j)}.}
\]

The explicit metric contact, pair channel, volume response and constraints must be added. For finite spatial wavevector K, the mode pairs are selected by the vertex, usually p±K/2 in a physical translation-invariant basis. The sum becomes the correctly normalized physical mode integral. The numerator is the requested weighted covariance–metric coupling: a difference in state weights multiplied by the two relevant source vertices.

If ν_i is the same for all coupled modes, [V_b,𝓝₀]=0 and this slow channel vanishes. The half-quantum identity matrix commutes with every V_b; this cancellation is specific to this channel, not a statement that the full vacuum stress response vanishes. Diagonal weights also have no first-order production from a stationary state in this equation; off-diagonal correlations can respond while the diagonal trace is unchanged.

## 6. Vary the recorded accessibility operator in a conditional spatial realization

To identify which piece of the native operator could supply V_b, make an explicit diagnostic assumption: identify the positive accessibility Laplacian with a spatial operator D=−Δ_γ and represent it in a fixed Hilbert inner product. This assumption is not established by the photon map and does not rehabilitate the acausal stand-alone spatial trial from SPR-002. We calculate its operator vertex, not a complete causal field theory.

Set c=ℏ=1 in this section, hold E_* fixed, and write the recorded stiffness

\[
K_A=D+E_*^2D^{-1/2}\Xi_R D^{-1/2},\qquad
\Xi_R=\Theta^2/9+{}^{(3)}R/6+\sigma_{\mu\nu}\sigma^{\mu\nu}/6.
\]

On spatially flat FLRW, Ξ_R=H² and D|i⟩=λ_i|i⟩, so E_i²=λ_i+E_*²H²/λ_i. Vary both D and Ξ_R. The inverse-operator derivative gives

\[
\boxed{\delta K_{A,ij}=
\left(1-\frac{E_*^2H^2}{\lambda_i\lambda_j}\right)\delta D_{ij}
+\frac{E_*^2}{\sqrt{\lambda_i\lambda_j}}\delta\Xi_{R,ij}.}
\]

This remains valid for noncommuting perturbations on the homogeneous background; replacing every matrix entry by a diagonal derivative would miss that fact. The two pieces identify a spatial-gradient channel and a geometric-expansion/curvature channel. A variable E_* adds its own variations and cannot be discarded if that scale is dynamical.

Combining with the Hamiltonian result gives the *stiffness contribution* to the metric vertex:

\[
\boxed{(V_b^{\rm stiff})_{ij}=\frac1{2\sqrt{E_iE_j}}
\left[\left(1-\frac{E_*^2H^2}{\lambda_i\lambda_j}\right)(D_{,b})_{ij}
+\frac{E_*^2}{\sqrt{\lambda_i\lambda_j}}(\Xi_{R,b})_{ij}\right].}
\]

Lapse/kinetic, shift, evolving basis, clock and constraint contributions still have to be derived from the same spatial action. In particular, substituting this vertex for the entire energy-density source would be incorrect. Because Ξ_R contains metric time derivatives, the complete source also requires integration by parts and the corresponding contact terms.

### Explicit scalar and tensor spatial variations

Let γ_ij=a²(δ_ij+s_ij), s=δ^ij s_ij, and use the half-density transformation to a fixed coordinate L² inner product: D_tilde=γ^(1/4)(−Δ_γ)γ^(−1/4). Its first variation is

\[
\delta\widetilde D=\frac1{a^2}\left[\partial_i(s_{ij}\partial_j)+\tfrac14\nabla^2s\right].
\]

Between plane-wave modes p_±=p±K/2,

\[
\boxed{\delta\widetilde D_{+,-}=
-\frac1{a^2}\left[p_{+i}s_{ij}(K)p_{-j}+\frac{K^2}{4}s(K)\right].}
\]

The trace term is needed because the spatial inner product changes with the metric. For a tensor TT perturbation, s=0 and K_i s_ij=0, giving δD_TT=−p_i s_ij p_j/a². For a scalar spatial perturbation s_ij=−2Φδ_ij,

\[
\delta D_{+,-}=\frac{2p^2+K^2}{a^2}\Phi(K).
\]

For lapse N=1+Ψ, zero shift and the hypersurface-normal congruence, the scalar variation of Ξ_R on flat FLRW is

\[
\boxed{\delta\Xi_R=-2H(\dot\Phi+H\Psi)
-\frac{2K^2}{3a^2}\Phi.}
\]

It follows from δΘ=−3(Φdot+HΨ), δR³=−4K²Φ/a², and zero background shear. A pure TT perturbation instead has δΘ=δR³=δ(σ²)=0 at linear order, hence δΞ_R=0. Tensor response can still receive other action terms; this statement identifies the variation of the displayed scalar invariant.

### A nontrivial cancellation at the native minimum

The native energy has its minimum at λ_*=E_*H for positive H. If both coupled modes lie at that minimum,

\[
1-\frac{E_*^2H^2}{\lambda_i\lambda_j}=0.
\]

Thus the displayed TT stiffness vertex vanishes there. A small group velocity at the spectral minimum does not automatically give a strong tensor coupling. The scalar δΞ_R coefficient, however, stays nonzero at that same point. The full scalar source is not proved nonzero or sufficient until its other terms and constraints are included. This separation is a reason to calculate scalar growth/lensing and tensor-wave response as distinct projections of one action.

In the long-wavelength diagonal limit, with E(p)=√(p²+M⁴/p²), a tensor strain along the carrier direction gives V_TT=−p(dE/dp)/2 per unit strain. Therefore V_TT/E=−(p⁴−M⁴)/(2(p⁴+M⁴)), which crosses zero at p=M. The plot shows this conditional stiffness contribution only.

## 7. Weighting must be specified together with the measure

If a mode covariance ν(u) has a physical measure M(u), its energy per logarithmic/internal bin is

\[
\boxed{\mathcal W_\epsilon(u)=\mathcal M(u)E_A(u)\nu(u).}
\]

Equal ν, equal variance per u and equal energy per u are different state choices. For the conditional map M∝exp(3σu) and native E_A∝√cosh(2u), constant energy per u would require

\[
\nu(u)\propto\frac{e^{-3\sigma u}}{\sqrt{\cosh(2u)}},\qquad
\frac{d\ln\nu}{du}=-3\sigma-\tanh(2u).
\]

This is an algebraic conversion between weight conventions, not a selected physical IHD state. The map, support, amplitude, positivity/quantum admissibility and dynamical stability must still be supplied. In particular, a weight monotonic in u need not be monotonic in E_A because E_A has two branches. A convenient log-flat binning cannot be used as a physical population/variance law without justification.

Once ν and the complete vertices are known, χ_slow above becomes calculable with the physical measure. It can then enter the density, pressure, momentum and shear equations already derived in WEB-013/017. The equal-energy counterexample from WEB-017 explains why the background floor cannot determine these spectral differences by itself.

## 8. What this step establishes

The work fixes the meaning of physical measure and energy prescription; demonstrates the GR-wave analogy within its actual domain; restores the full complex covariance; derives the weighted retarded response; and computes scalar/tensor stiffness contributions for an explicitly conditional spatial identification of the native operator. The spectral-minimum tensor cancellation is a property of that displayed stiffness contribution. It is not a global no-go theorem for IHD.

The next substantive inputs are the native PSD/covariance law and a complete spatial metric action fixing the additional vertices and contacts. No microscopic particle identity is required to formulate those effective inputs. Neither is fixed just by a mean-zero condition, a floor amplitude or a mode-counting Jacobian. The current study makes their role explicit rather than fitting their values to the desired mass deficit.

## Verification and reproduction

Run `python weighted_metric.py`. All 27 checks pass. The independent controls check the measure Jacobian, full covariance positivity and energy trace, passive-response formula against real canonical covariance evolution, noncommuting accessibility and square-root derivatives by central differences, the distinction between Hamiltonian and spectral vertices, scalar/tensor spatial algebra, the spatial half-density derivative against a direct periodic metric operator, the native-minimum cancellation, the radiation stress/redshift limit and weight conversion. Exact numerical errors are in results.json. Numerical settings are arbitrary dimensionless controls and are not a cosmological calibration.

The notebook contains the derivation, executed code and figure. The ZIP includes the script, notebook, results, provenance and SHA-256 manifest. The previous studies are unchanged.

## Sources

1. R. A. Isaacson, Gravitational Radiation in the Limit of High Frequency. II. Nonlinear Terms and the Effective Stress Tensor, Phys. Rev. 166, 1272 (1968), https://doi.org/10.1103/PhysRev.166.1272 . Primary PDF read: https://www.math.tecnico.ulisboa.pt/~jnatar/nonarxivpapers/Isaacson1968.pdf . Supports the high-frequency averaged wave stress; not the new IHD operator calculation.
2. A. Negro and S. P. Patil, Hadamard Regularization of the Graviton Stress Tensor, arXiv:2403.16806, https://arxiv.org/abs/2403.16806 . Full PDF consulted, especially the effective-action and averaging discussion. Supports the distinction between quantum renormalization and high-frequency averaging.
3. IHD-WEB-017, coarse-grained covariance, memory and slow-channel control: https://chatgpt.com/library?file_id=libfile_3ee0de80ca9c8191ab4f53771d0e03d9&account_id=personal .
4. IHD-WEB-014, recovered photon map and its limits: https://chatgpt.com/library?file_id=libfile_b249340099a48191b3d265d7e1601cfd&account_id=personal .
5. IHD Revision 9.1, the accessibility operator and stiffness action (PDF pages 7–8): https://chatgpt.com/library?file_id=libfile_74bb7f46b7788191abdad40a84532b9d&account_id=personal . Source read earlier in this derivation sequence; WEB-014/017 preserve its definitions.
6. IHD-WEB-012/013, action-derived homogeneous stress and spatial conservation conventions: https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal ; https://chatgpt.com/library?file_id=libfile_6ffb33b1716c81919d5209f60c2595ff&account_id=personal .
7. L. C. Stein and N. Yunes, Effective Gravitational Wave Stress-energy Tensor in Alternative Theories of Gravity, arXiv:1012.3144, https://arxiv.org/abs/1012.3144 . Supports the action-variation method and its theory dependence; it does not establish the IHD vertices derived conditionally here.
