# IHD-WEB-031 — Spectral normalization with the stationary contribution retained

13 December 2026, Pacific · Information Horizon Dynamics · One finite task

**Result.** The recovered coarse canonical description gives an exact, basis-consistent map from its full phase-space spectrum to the covariance-density operator in the NETP. This fixes the normalization *conditional on the action, state and physical mode measure*. It does not determine those physical inputs. A separate source-noise normalization must retain the stationary zero-frequency contribution: a conserved source can fluctuate even when its diagonal retarded response is identically zero. The familiar response-to-noise conversion determines the nonzero-frequency part under KMS equilibrium, not an independent conserved covariance.

This develops WEB-018's equal-time matrix map and makes explicit the constant energy noise already noted in WEB-028/030. It is an application of established spectral identities, not a new fluctuation–dissipation theorem. It does not select a physical IHD amplitude, restore a rejected source candidate, or close the continuum ultraviolet gate.

## 1. Declare which spectrum is being normalized

Freeze a specified stable canonical reference, with independent real modes counted once:

\[
z=(Q,P)^T,\quad [z_a,z_b]=i\hbar J_{ab},\quad
H_0=\tfrac12(P^TP+Q^T\Omega^2Q),\quad \Omega>0.
\]

The unit kinetic matrix is a canonical convention. A nonunit physical inertia must be included in the action and canonical transformation; calling the inertia one cannot set an unknown physical source coupling. Means are zero in this control. Define

\[
C_z(t)_{ab}=\tfrac12\langle\{z_a(t),z_b(0)\}\rangle,
\quad S_z(\omega)=\int_{-\infty}^{\infty}dt\,e^{i\omega t}C_z(t),
\quad\int\frac{d\omega}{2\pi}S_z(\omega)=\Sigma.
\]

For a stationary state this is the full matrix symmetrized spectrum. Frequencies are angular frequencies in proper time. Let

\[
L=\frac1{\sqrt{2\hbar}}
\begin{pmatrix}\Omega^{1/2}&i\Omega^{-1/2}\end{pmatrix},
\qquad a=Lz.
\]

The exact spectral lift of WEB-018 is

\[
\boxed{S_I^{\rm can}(\omega)=\frac1V L S_z(\omega)L^\dagger,
\qquad N_I^{\rm can}=\int\frac{d\omega}{2\pi}S_I^{\rm can}
=\frac{\mathsf N}{V},\quad\mathsf N=L\Sigma L^\dagger.}
\]

Consequently,

\[
\boxed{\epsilon_{\rm can}=\operatorname{Tr}(\hbar\Omega N_I^{\rm can})
=\frac{1}{2V}\operatorname{Tr}(G\Sigma),\qquad
G=\operatorname{diag}(\Omega^2,I).}
\]

The matrix expansion is

\[
S_I^{\rm can}=\frac1{2\hbar V}\left[
\Omega^{1/2}S_{QQ}\Omega^{1/2}
+\Omega^{-1/2}S_{PP}\Omega^{-1/2}
+i\left(\Omega^{-1/2}S_{PQ}\Omega^{1/2}
-\Omega^{1/2}S_{QP}\Omega^{-1/2}\right)\right].
\]

Thus a coordinate PSD alone is generally insufficient. Its normalization depends on the canonical action and the momentum/cross spectra. Under a real canonical change of variables \(z'=Tz\), use \(\Sigma'=T\Sigma T^T\) and \(L'=LT^{-1}\); then \(L'\Sigma'L'^\dagger=L\Sigma L^\dagger\). Arbitrarily rescaling one coordinate cannot change the physical information-energy trace when its conjugate quantities are transformed consistently.

Full normal and pair matrices remain necessary: \(\mathsf N=L\Sigma L^\dagger\), \(\mathsf M=L\Sigma L^T\). The scalar reduction is used only in the explicit one-mode control below. An evolving squeezed state requires its actual two-time covariance and evolving basis; stationarity or a single-temperature KMS condition is not inferred from positivity.

## 2. Physical measure and units

In this finite-cell realization, \([N_I]={\rm m}^{-3}\), \([S_I]={\rm s\,m}^{-3}\), and \([\epsilon_{\rm can}]={\rm J\,m}^{-3}\). The dimensionless matrix \(\mathsf N\) is a covariance/action weight, not a trace-one density operator. The partition function normalizes the density operator on Fock space; it does not determine modes per proper volume.

For identified physical spatial modes on the appropriate flat/local continuum,

\[
\frac1V\sum_j\longrightarrow\sum_\lambda\int\frac{d^3k_{\rm phys}}{(2\pi)^3},
\quad n_I=\sum_\lambda\int\frac{d^3k_{\rm phys}}{(2\pi)^3}\nu_\lambda(k),
\quad\epsilon_{\rm can}=\sum_\lambda\int\frac{d^3k_{\rm phys}}{(2\pi)^3}E_\lambda(k)\nu_\lambda(k).
\]

This measure is included once. An internal accessibility label has not thereby become a physical wavevector. Use actual eigenmode counting on other domains. No additional accessibility projector is applied to the unprojected floor here. The canonical energy above is not automatically the complete metric stress; the metric-dependent vertices, contacts and reference prescription remain those of the same action.

For a Gibbs oscillator, \(\nu_j=\tfrac12\coth(\beta E_j/2)\); this is already derived in WEB-026 and is not a new state-selection law. Once the action and state are declared, no arbitrary scalar multiplier may be attached to the PSD. The missing physical selection of that state and spatial density is a separate problem.

## 3. Source noise is a different observable

Let \(O_B=z^TBz/2\) be an extensive quadratic source with a fixed real symmetric vertex \(B\), and subtract its mean in connected correlations. Gaussian Wick contraction gives

\[
\boxed{\operatorname{Var}(O_B)
=\tfrac12\operatorname{Tr}(B\Sigma B\Sigma)
+\tfrac{\hbar^2}{8}\operatorname{Tr}(BJBJ).}
\]

The second term is the quantum commutator contribution. It cannot be dropped while retaining quantum half-unit weights. The formula follows by inserting \(W=\Sigma+i\hbar J/2\) into WEB-028's ordered contraction \(\operatorname{Tr}(BWBW^T)/2\). It preserves all covariance blocks.

For an energy source, its noise spectrum has units \({\rm J}^2\,{m s}\). For the cell-averaged energy density \(H/V\), the units are \({\rm J}^2\,{m m}^{-6}\,{m s}\). Neither is the NETP spectrum, whose units are \({\rm s\,m}^{-3}\). A spatially Fourier-normalized stress spectrum has its own additional volume convention. These quantities must not be substituted for one another.

For a stationary independent Gaussian reference,

\[
\langle H_0\rangle=\sum_jE_j\nu_j,
\qquad \operatorname{Var}(H_0)=\sum_jE_j^2(\nu_j^2-1/4).
\]

The vacuum illustrates the distinction: retained mean oscillator energy is \(\sum E_j/2\), while the variance of its conserved total Hamiltonian is zero. This statement concerns a finite canonical reference, not a prediction of renormalized gravitational vacuum energy.

## 4. Normalize both stationary and dynamical spectral weight

Take a Hermitian centered observable \(A\), source convention \(\delta H=-fA\), and retarded response
\(\chi_A^R(t)=(i/\hbar)\Theta(t)\langle[A(t),A(0)]\rangle\).
For Gibbs weights \(p_n\), write \(\omega_{mn}=(E_m-E_n)/\hbar\). The two Lehmann sums are

\[
S_A^{\rm sym}(\omega)=\pi\sum_{nm}(p_n+p_m)|A_{nm}|^2\delta(\omega-\omega_{mn}),
\]
\[
\chi_A''(\omega)=\frac\pi\hbar\sum_{nm}(p_n-p_m)|A_{nm}|^2\delta(\omega-\omega_{mn}).
\]

Equal-energy transitions cancel from the commutator. Define their nonnegative weight, including degenerate subspaces,

\[
C_A^{(0)}=\sum_{E_n=E_m}p_n|A_{nm}|^2.
\]

Detailed balance fixes the remaining lines. The complete relation is

\[
\boxed{S_A^{\rm sym}(\omega)=2\pi C_A^{(0)}\delta(\omega)
+\hbar\coth\!\left(\frac{\beta\hbar\omega}{2}\right)\chi_A''(\omega)\big|_{\rm reg}.}
\]

Here “reg” excludes the singular stationary contribution; it may still contain nonzero-frequency delta lines. Multiplying an identically zero commutator spectrum by a singular coth factor cannot recover an unspecified delta weight. This is the known static-versus-isolated-response distinction, documented by Kubo [1] and explicitly developed in [2].

Provided the required moments converge, the canonical and symmetric zeroth moments are respectively

\[
\boxed{G_K=C_A^{(0)}+\frac{\chi_A^R(0)}\beta,
\qquad \chi_T=\beta G_K=\chi_A^R(0)+\beta C_A^{(0)},}
\]
\[
\boxed{\langle A^2\rangle=C_A^{(0)}+
\int\frac{d\omega}{2\pi}\hbar\coth(\beta\hbar\omega/2)\chi_A''(\omega)\big|_{\rm reg}.}
\]

Thus the earlier normalization note's \(G_K=\chi(0)/\beta\) uses the **isothermal** susceptibility for the full covariance, or assumes the conserved contribution vanishes if \(\chi\) denotes the isolated retarded limit. This qualification does not alter the verified regular Lorentzian calculation.

The related first moment is

\[
\frac2\pi\int_0^\infty d\omega\,\omega\chi_A''(\omega)
=\frac1{\hbar^2}\langle[A,[H_0,A]]\rangle.
\]

It is a useful normalization check, but cannot fix the zero-frequency covariance because its frequency weight removes that contribution. No equilibrium FDT is imposed on a non-KMS state or an evolving squeezed history.

The susceptibility here is the fixed-operator commutator response. Explicit metric contacts belong in the complete metric response and must not be mistaken for a covariance contribution when using a static susceptibility identity.

## 5. Exact executed control

Use one dimensionless quadrature \(x=(a+a^\dagger)/\sqrt2\), \(H=\hbar\omega_0(n+1/2)\), and \(A=x^2-\langle x^2\rangle\). For \(\nu=\tfrac12\coth(\beta\hbar\omega_0/2)\),

\[
C_A^{(0)}=\nu^2-\tfrac14,\quad
\int\frac{d\omega}{2\pi}S_{A,\rm reg}^{\rm sym}=\nu^2+\tfrac14,
\quad \operatorname{Var}(A)=2\nu^2.
\]

The static line is at zero; the pair lines are at \(\pm2\omega_0\). Omitting the static line loses the fraction

\[
\boxed{\frac{C_A^{(0)}}{\operatorname{Var}(A)}
=\frac12\operatorname{sech}^2(\beta\hbar\omega_0/2).}
\]

At \(\beta\hbar\omega_0=1\), the directly evaluated Fock sums give:

| Quantity | Value |
|---|---:|
| Stationary integrated weight | 0.920673594208 |
| Sum of nonzero-frequency weights | 1.420673594208 |
| Full variance | 2.341347188416 |
| Fraction omitted without the stationary line | 39.32238665% |

These are dimensionless oscillator-control numbers, **not cosmological fractions**. No linewidth is added, and the plotted heights are integrated line weights rather than finite delta-function heights.

![Exact spectral line weights and omitted variance](01_static_spectral_weight.png)

Four inverse-temperature controls, finite Fock cutoffs of 80 and 100, five symbolic identities and forty admissible matrix-state controls are executed in the accompanying code. The latter retain nonzero pair matrices and test canonical invariance without assuming equilibrium. Direct variances, spectral sums, double commutators and a finite-difference isothermal derivative provide different checks. Detailed tolerances and actual residuals are in `results.json`.

## 6. Apply the distinction to the inherited IHD reference

Using the recorded WEB-028 reference unchanged, in its historical scaled units,

\[
\operatorname{Tr}N_I^{\rm can}=3.013875758648,\qquad
\epsilon_{\rm can}=7.638230837960,
\]
\[
C_H^{(0)}=14.562881937894,\qquad \chi^R_{HH}(\omega)=0.
\]

WEB-028 already recorded this energy variance. Here its identification as the full stationary spectral weight is checked independently against the time-domain Gaussian contraction, with maximum absolute error \(2.09\times10^{-12}\). This is the conserved source direction used by WEB-030; its nonzero variance does not supply a missing compression response or another contribution to \(N_I\).

There is also a measurable scope restriction on equilibrium FDT. The individual inverse temperatures inferred from the existing weights and current mode energies are

\[
\beta_j=E_j^{-1}\ln[(\nu_j+1/2)/(\nu_j-1/2)]
=(0.430732355053,\;0.431731380172,\;0.432698348590).
\]

Their range is 0.4554% of their mean. They are not one exact Gibbs temperature for this Hamiltonian. The reference is stationary but not globally KMS; its direct covariance and commutator calculations remain valid. This spread is not an error estimate for an IHD prediction and is not compared with the separate Branch-A precision budget. No thermal reset has been performed.

These values reproduce the historical WEB-028 state, not a newly migrated cosmology. Its failed background-source identification remains failed. No old-band number has been silently retuned and no cosmological abundance was used to determine these spectral weights.

## 7. Precisely what remains open

The finite normalization map, full spectral-area accounting and source-noise distinction are established for the declared coarse realization. A physical IHD amplitude still requires the independently selected state and physical mode measure. Merely normalizing a spectral shape, a partition function, or a retarded response does not supply those inputs.

The remaining amplitude can be displayed without fitting it. If an unresolved physical measure is written as \(d\mu=\mathcal D\,d\widetilde\mu\), with a declared dimensionless label measure, then

\[
\epsilon_{\rm can}=\mathcal D\int d\widetilde\mu\,E\nu,
\qquad n_I=\mathcal D\int d\widetilde\mu\,\nu.
\]

Per-mode state normalization and normalized spectral shapes do not select \(\mathcal D\), whose units are inverse volume. This exhibits the unresolved physical normalization; it is not permission to fit it to the cosmological target. Once actual spatial modes are identified, their count fixes the measure and this freedom is no longer available.

The ultraviolet obstruction also remains: for the older Lorentzian response, \(\chi''\sim\chi_0\gamma/\omega\), hence its symmetrized variance grows as \((\hbar\chi_0\gamma/\pi)\ln\Omega_{\max}\). The zero-frequency correction cannot fix that separate tail. A physical finite spectral completion or a consistent renormalized prescription, with a convergent spatial trace, is still required. Finite-mode convergence in this notebook is not proof of continuum convergence.

The next continuation should use this normalization map to test a physically specified mode/state density against the inherited energy and stress prescription. No arbitrary normalization is promoted to a prediction, and no additional shear, lensing or growth calculation is started here.

## Sources and reproducibility

Internal inputs: accepted 16.3 reconciliation; `analysis/PSD_NORMALIZATION.md`; WEB-018 §§1,4; WEB-026 §§1–3; WEB-028 §§2–4 and its unchanged `results.json`; WEB-030 §3. Provenance records include paths, snapshot and SHA-256 hashes. Only the compact WEB-028 result input is copied into this self-contained computation.

1. R. Kubo, *Statistical-Mechanical Theory of Irreversible Processes. I*, J. Phys. Soc. Jpn. **12**, 570–586 (1957), [DOI](https://doi.org/10.1143/JPSJ.12.570), §§3–4; [author-paper copy](https://courses.physics.ucsd.edu/2020/Fall/physics210b/Kubo_Linear%20Response%20Theory.pdf). Standard response conventions and distinction between isothermal and isolated static response.
2. C. Watzenböck, M. Fellinger, K. Held and A. Toschi, *Long-term memory magnetic correlations in the Hubbard model: A dynamical mean-field theory analysis*, SciPost Phys. **12**, 184 (2022), [arXiv:2112.02903v2](https://arxiv.org/abs/2112.02903v2), §§2.1–2.2. Used only for the general conserved-covariance/susceptibility distinction, not as cosmological evidence or a microscopic IHD model.

Run `python spectral_normalization.py` in this folder. `build_notebook.py` executes its notebook code cells sequentially in CPython, captures real standard output and attaches the generated figure. The notebook is valid nbformat-4 JSON; no Jupyter-kernel or Mathematica execution is claimed. Research calculations and drafting were assisted by OpenAI Codex; interpretation remains conditional on the stated model.
