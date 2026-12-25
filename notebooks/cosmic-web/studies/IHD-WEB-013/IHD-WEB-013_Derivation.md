# IHD-WEB-013 — From exchange to a spatially normalized state

Information Horizon Dynamics · 10 December 2026 (Pacific)

**Scope.** Continue WEB-012 in the requested order: exchange-to-state reconstruction, physical mode density, and spatial gravitational coupling. We establish an identifiability criterion and execute a two-mode reconstruction; derive the physical density-of-states Jacobian and verify its normalization; and extend the scalar gravitational interface to an exchanging sector. A local scalar action supplies an independently checked metric-coupling control. The full causal spatial IHD action and absolute physical state remain unselected. No calibrated mass deficit enters the calculation.

## 1. Preserve the earlier spatial results and their boundaries

The retrieved SPR-001 and SPR-002 reports already contain matrix covariance response, conditional spatial vertices, and canonical continuum normalization. SPR-002 also finds immediate spatial tails when its inverse-Laplacian oscillator is promoted to a stand-alone physical scalar, and its canonical trial state fails the stationary-floor identification. Those findings remain in force. Reusing its vertices cannot turn that tested realization into a completed causal source.

This study therefore does not repeat those computations or present a new choice of state amplitude as a prediction. It adds a finite reconstruction test, makes the physical-map normalization dependence explicit, and derives the transfer terms needed after WEB-012's energy exchange is admitted. The homogeneous action can remain useful as a conditional diagnostic without certifying its spatial promotion.

## 2. Exchange determines the state only through observable combinations

For m real canonical modes, write z=(Q1,…,Qm,P1,…,Pm), [zi,zj]=iℏ Jij and H=½ zᵀG(t)z. A zero-mean Gaussian state is specified by its symmetric covariance Σ, subject to Σ+iℏJ/2 being positive semidefinite. Its covariance and energy satisfy

\[
\dot\Sigma=JG\Sigma+\Sigma(JG)^T,
\qquad U=\tfrac12\operatorname{Tr}(G\Sigma),
\qquad\dot U=\tfrac12\operatorname{Tr}(\dot G\Sigma).
\]

These inherited quadratic identities determine evolution after state preparation. For a known propagator S(t,ti), Σ(t)=SΣiSᵀ. A resolved work or source channel with known quadratic vertex Va(t) supplies

\[
y_a(t)=\tfrac12\operatorname{Tr}[V_a(t)S(t,t_i)\Sigma_iS^T(t,t_i)].
\]

Choose an orthonormal basis Bj of symmetric matrices and write Σi=Σj cj Bj. The reconstruction problem is linear:

\[
\boxed{y_a(t)=\sum_j\mathcal O_{aj}(t)c_j},
\qquad
\mathcal O_{aj}(t)=\tfrac12\operatorname{Tr}[V_a(t)S B_jS^T].
\]

The initial covariance is uniquely recoverable from these noiseless channels precisely when their assembled design matrix has full column rank. A large condition number would additionally make recovery sensitive to noise. Gaussianity, zero first moments, known vertices, and known geometry are assumptions; higher moments of a general non-Gaussian state are not identified by this construction.

### Executed two-mode result

We use the two prior diagnostic stiffnesses with κ=(1.5,2.4), e0²=0.7, r=4, and the prescribed expansion a=(1+1.5t)²ᐟ³ for 0≤t≤8. The initial covariance has ten independent real entries.

Two resolved homogeneous channels, equivalent to X1(t) and X2(t) after the WEB-012 work inversion where nonsingular, determine six entries. They leave the four cross-mode correlations unresolved. Adding the known generalized coupling δH=h(t)Q1Q2 makes its conjugate channel ⟨Q1Q2⟩ available and raises the rank to ten.

| Supplied channels | Rank | Unresolved covariance directions |
|---|---:|---:|
| Two resolved homogeneous channels | 6 | 4 |
| Those channels plus one mixing channel over time | 10 | 0 |

The added coupling is a declared quadratic probe illustrating what a finite-spatial-wavevector interaction can access; it is not claimed to be an observed gravitational channel or the unique IHD metric vertex. Degenerate frequencies, inadequate time sampling, or different allowed vertices can change the rank.

Two explicitly quantum-admissible states differing only in initial X12=+0.04 versus −0.04 have identical homogeneous channel histories but different mixing-channel histories. The full noiseless reconstruction error is 2.30×10⁻¹⁵ in the chosen covariance units, with condition number about 21.04. This is numerical identification of synthetic states, not observational precision.

**Consequence:** work histories must constrain spatial correlations as well as occupations before they specify a spatial source. The missing information is measurable in principle through suitable vertices; it is not repaired by changing an overall density coefficient.

## 3. Physical mode-density normalization

Once modes are genuine physical spatial Fourier modes, a periodic box fixes the measure. For comoving box volume Vc and physical volume a³Vc,

\[
\frac1{a^3V_c}\sum_{\mathbf k_c}
\longrightarrow\int\frac{d^3k_{\rm phys}}{(2\pi)^3}.
\]

For one real scalar, the full paired ±k lattice already has the usual counting; no extra factor of two is inserted. A genuine polarization/species degeneracy g is included separately. The isotropic density per d ln kphys is

\[
\boxed{\frac{dN_{\rm modes}}{V\,d\ln k_{\rm phys}}
=\frac{g\,k_{\rm phys}^3}{2\pi^2}}.
\]

This fixes modes per physical volume after the field and physical wavevector are identified. It does not fix occupation numbers, the vacuum subtraction, or the map from an internal accessibility coordinate.

For a monotonic physical map kphys=kphys(u,t), the measure pulled back to the internal coordinate is

\[
\boxed{\mathcal M(u,t)=\frac{g}{2\pi^2}
k_{\rm phys}^3\left|\frac{\partial\ln k_{\rm phys}}{\partial u}\right|}.
\]

Multiple branches are summed if the map is not one-to-one. Under a specified state dictionary, an excitation-energy contribution would then be

\[
\epsilon_{\rm exc}=\int du\,\mathcal M(u,t)E(u,t)f(u,t).
\]

Here f is dimensionless occupation, E is energy per mode and M has units m⁻³ per dimensionless u. The integral has units J m⁻³. The physical NETP density operator must incorporate the appropriate measure; an occupation f alone is not a density operator. The canonical energy is also not automatically the metric-derived density, as WEB-012 and SPR-002 establish.

For a hypothetical logarithmic map kphys=k* exp(u), the measure contains k*³. A fixed internal interval width therefore cannot determine the absolute spatial density. Comparing different physical mappings k*→λk* of the same internal energy/state profile gives εexc→λ³ εexc. Doubling k* gives eight times the density in that comparison. These are different physical identifications, not coordinate relabelings of an already fixed physical theory. A genuine change of integration variables with all quantities transformed leaves the density unchanged.

Rev9.1 explicitly distinguishes the internal q from an ordinary photon wavevector. Choosing k*=q*/a without a physical spatial derivation would restore an assumption already withdrawn by that revision.

### Independent normalization control

For an ordinary physical scalar with g=1, ℏ=c=1, f(k)=exp(−k²/k0²), k0=1.3 and m=0.8, the normal-ordered excitation number and energy are

\[
n=\frac{k_0^3}{8\pi^{3/2}}=0.0493191134,
\quad
\epsilon=\frac1{2\pi^2}\int_0^\infty k^2\sqrt{k^2+m^2}f(k)dk
=0.0838324359.
\]

Finite boxes of side 4, 8 and 16 approach the continuum energy with relative errors 0.03096, 8.05×10⁻⁵ and 1.66×10⁻⁸. This verifies the measure without fitting its amplitude. The example has no vacuum half-quantum term and is not an evaluation of the IHD floor; a vacuum contribution needs a consistent renormalization prescription.

## 4. A spatial metric coupling must supply all source channels

As an established local control, use a scalar field with M²(χ) coupled to an independent scalar clock. Its ADM Hamiltonian is

\[
H_\phi=\frac12\int d^3x\,N\left[rac{\pi^2}{\sqrt h}
+\sqrt h(h^{ij}\partial_i\phi\partial_j\phi+M^2\phi^2)\right]
+\int d^3x\,N^i\pi\partial_i\phi.
\]

At fixed canonical variables, N=1+Ψ and hij=a²(1−2Φ)δij give the linear metric vertex

\[
\boxed{\delta H_\phi=\frac12\int d^3x\left[
a^{-3}(\Psi+3\Phi)\pi^2
+a(\Psi-\Phi)(\nabla\phi)^2
+a^3(\Psi-3\Phi)M^2\phi^2\right]
+\int d^3x\,N^i\pi\partial_i\phi}.
\]

The lapse, spatial metric and shift respectively probe energy, stress and momentum. They are linked by one action. A clock perturbation also contributes δHχ=½∫a³ M²,χ δχ φ². Metric dependence of χ itself would add the terms emphasized in WEB-012.

At finite external comoving wavevector K, the density gradient vertex couples p−K/2 to p+K/2 with coefficient

\[
M^2+\frac{(\mathbf p-\mathbf K/2)\cdot(\mathbf p+\mathbf K/2)}{a^2}
=M^2+\frac{p^2-K^2/4}{a^2}.
\]

It therefore samples cross-mode covariances. Occupation numbers alone do not specify its general response. The code differentiates the ADM Hamiltonian and checks this finite-K identity. This control has a different operator from native IHD; it establishes the required calculation, not a completed native coupling or cold mode.

The full response also includes metric contact terms from second variation, the changing state, measure, clock and any constraints. SPR-002 already demonstrates the numerical importance of its contacts. We do not discard them or infer a full stress response from the single mixing probe used in the reconstruction test.

## 5. Spatial conservation when the sector exchanges energy-momentum

Use conformal Newtonian gauge

\[
ds^2=a^2[-(1+2\Psi)d\eta^2+(1-2\Phi)d\mathbf x^2],
\quad\mathcal H=a'/a,
\]

and the same scalar conventions as SPR-001:

\[
r_I=\bar\rho_I+\bar p_I,\quad
\delta T^0{}_i=-ik_iU_I,\quad
\delta T^i{}_j=\delta p_I\delta^i_j
-\frac32\Pi_I(\hat k^i\hat k_j-\delta^i_j/3).
\]

Define the background proper-time energy input Qscript by

\[
\bar\rho_I'+3\mathcal H r_I=a\bar{\mathscr Q}_I,
\]

and parameterize the perturbed covariant spatial exchange by δQi=−ik_i a Qm. With δQscript the perturbation of −uνQν, the exact linear scalar balance equations are

\[
\boxed{\delta\rho_I'+3\mathcal H(\delta\rho_I+\delta p_I)
=3r_I\Phi'-k^2U_I+a(\delta\mathscr Q_I+\bar{\mathscr Q}_I\Psi)},
\]

\[
\boxed{U_I'+4\mathcal H U_I
=\delta p_I+r_I\Psi-\Pi_I+a\mathcal Q_m}.
\]

The code independently constructs the four-dimensional first-order Christoffel variation and mixed-index covariant divergence, including background-stress connection terms, to verify both left-hand sides. For transfer parallel to the sector velocity, Qm=Qscript U_I/r_I; the extra term cancels the background-transfer contribution when converting the dust momentum equation to its velocity equation, as required.

For WEB-012's independently varied scalar clock,

\[
Q^\nu=\mathcal E_\chi\nabla^\nu\chi,
\quad\bar{\mathscr Q}_I=-\bar{\mathcal E}_\chi\bar\chi'/a,
\]

\[
\boxed{a(\delta\mathscr Q_I+\bar{\mathscr Q}_I\Psi)
=-\bar\chi'\delta\mathcal E_\chi-\bar{\mathcal E}_\chi\delta\chi'},
\qquad
\boxed{a\mathcal Q_m=-\bar{\mathcal E}_\chi\delta\chi}.
\]

Thus energy and momentum transfer come from the same clock response, rather than independently chosen source functions. In the local scalar control Eχ=−½M²,χ⟨φ²⟩; its perturbation includes both the state covariance and the M²,χχ contact. Identifying χ with a geometric invariant still requires its complete variation and the clock/gravity equations, not just substitution into these external-clock formulas.

### Required correction to the density used in a lensing calculation

Under the time-shift convention η̃=η+α,

\[
\widetilde{\delta\rho_I}=\delta\rho_I-\bar\rho_I'\alpha,
\qquad\widetilde U_I=U_I-r_I\alpha.
\]

For rI≠0, the sector-comoving gauge-invariant density is therefore

\[
\boxed{\mathscr D_I^{\rm com}
=\delta\rho_I-\frac{\bar\rho_I'}{r_I}U_I
=\delta\rho_I+\left(3\mathcal H-\frac{a\bar{\mathscr Q}_I}{r_I}\right)U_I}.
\]

The old combination δρI+3ℋUI is gauge invariant for a separately conserved sector. In an exchanging split it transforms by −a QscriptI α and cannot be used as though nothing changed. At rI=0 the divided expression is undefined; retain the original stress equations and choose other regular variables.

For a fully conserved total stress with opposite exchanges included, the Einstein constraint in the assumed Einstein–Hilbert completion remains

\[
-k^2\Phi=4\pi G a^2\left[\sum_I\delta\rho_I+3\mathcal H\sum_I U_I\right].
\]

The bracket is gauge invariant because the total exchange vanishes. The associated slip equation is k²(Φ−Ψ)=12πGa²ΣΠI in these conventions. One must not substitute ΣDI,com for the constraint bracket without restoring the exchange-dependent difference. The needed pressure, shear and clock state responses remain action-derived inputs, not supplied by conservation alone. These conventions reduce to the standard conserved perturbation framework [4].

## 6. What has advanced and what remains physical input

The completed calculation connects three requirements quantitatively:

1. Resolved work histories plus sufficient mixing channels can identify a Gaussian covariance; homogeneous channels alone can leave spatial correlations unconstrained.
2. Physical Fourier modes carry an absolute volume measure. Mapping an internal spectrum into that measure requires a physical length scale and state dictionary, not merely a log-width or a chosen cell.
3. An exchanging spatial source must carry linked energy and momentum transfer, with the corrected sector-comoving density and the full conserved source entering gravity.

There are **20 checks** after adding the independent four-dimensional divergence calculation. They validate these mathematical results and controls. A causal native IHD spatial completion, physical map scale, state preparation and vacuum renormalization remain unselected; no missing-mass normalization or lensing fit is claimed. The previously rejected stand-alone inverse-Laplacian promotion remains rejected within its tested scope. Existing revisions, calibration and Git files are unchanged.

## References and reproduction

1. [IHD-WEB-012](https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal), exchange law and single-mode work reconstruction.
2. [IHD-SPR-001](https://chatgpt.com/library?file_id=libfile_83bd178a3bb08191be80734232624600&account_id=personal) and [IHD-SPR-002](https://chatgpt.com/library?file_id=libfile_6139292946c88191b5c053c98d42ae64&account_id=personal), reread bounded excerpts: existing spatial interfaces, canonical normalization and failed physical acceptance tests. Excerpts and retrieval metadata are included.
3. C. Weedbrook et al., [Gaussian Quantum Information](https://arxiv.org/abs/1110.3234), Reviews of Modern Physics 84, 621 (2012): Gaussian covariance and symplectic framework; our convention is [Q,P]=iℏ. The observability test and synthetic reconstruction here are calculated independently.
4. C.-P. Ma and E. Bertschinger, [Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges](https://arxiv.org/abs/astro-ph/9506072), Astrophysical Journal 455, 7 (1995): conserved scalar perturbation and anisotropic-stress conventions. The exchange extension and gauge correction above are derived here.

Run `python spatial_state_chain.py` with numpy, scipy, sympy and matplotlib. The executed notebook contains the full code and figures. The bundle includes the report, numerical results, source excerpts and SHA-256 manifest.
