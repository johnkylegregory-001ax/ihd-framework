# IHD-WEB-032 — Horizon information and spectral normalization

13 December 2026, Pacific · Information Horizon Dynamics · One finite task

**Result.** Revision 16.1 already relates horizon information to an energy-equivalent volume count. Restoring that relation resolves a notation ambiguity: on the bare branch it gives the weighted quantity **X = n_I M_(1/2)**, conditional on the floor expansion rate, rather than independently selecting the physical number of modes. Substitution into the Branch-A floor equation is an identity and supplies no new absolute scale.

There is also a sharp conditional exclusion. If the same positive canonical oscillators are required to carry both the entire horizon entropy and the floor's energy, their retained half-quantum energy permits at most 7.6587% of that entropy in the bare floor-reference case. Full entropy would require at least 13.0570 times the available floor energy. This holds for every state of that specified oscillator system, including correlated and non-Gaussian states. It is stronger than failure of one chosen Gibbs state.

**Scope.** The joint identification is a hypothesis tested here, not an established IHD axiom. Horizon entropy need not equal the von Neumann entropy of the retained coarse modes; canonical energy need not equal complete metric energy. The result does not disprove IHD, derive a new cosmological coefficient, or select a replacement state. It narrows the missing horizon-to-state dictionary while leaving physical spectral normalization and continuum convergence open.

## 1. Restore the inherited horizon normalization

Use Revision 16.1 §10, with its stated convention zeta_I = 1. Write the entropy in dimensionless nats explicitly as I_epsilon = S_therm/k_B, to avoid confusing it with an entropy measured in J/K. The floor's own de Sitter reference has

\[
H_\epsilon^2=\frac{8\pi G\epsilon_I}{3c^2},\qquad
R_\epsilon=\frac{c}{H_\epsilon},\qquad
A_\epsilon=4\pi R_\epsilon^2,\qquad
V_\epsilon=\frac{4\pi}{3}R_\epsilon^3.
\]

Here V_epsilon is the volume used by the inherited homogeneous energy accounting. It is the ball volume on a flat FLRW spatial slice, also the areal-volume convention; it is not the different proper volume of a static-patch spatial slice. We retain that convention throughout.

With ell_P² = hbar G/c³,

\[
\mathcal I_\epsilon=\frac{A_\epsilon}{4\ell_P^2},\qquad
E_0\equiv E_*^0=2\hbar H_\epsilon,\qquad
k_BT_\epsilon=\frac{\hbar H_\epsilon}{2\pi},\qquad
U_\epsilon=\epsilon_I V_\epsilon.
\]

The area entropy and cosmological horizon temperature are inherited gravitational thermodynamics, not new oscillator-state derivations [1]. Revision 16.1 §6 itself leaves the state count behind the area coefficient open. Direct algebra gives

\[
\boxed{E_0=4\pi k_BT_\epsilon,\qquad
\frac{U_\epsilon}{E_0}=\frac{\mathcal I_\epsilon}{4\pi},\qquad
\frac{U_\epsilon}{\mathcal I_\epsilon}=k_BT_\epsilon.}
\]

These statements concern the floor's reference geometry. They do not identify the actual H(t) of a universe containing other components with H_epsilon, nor claim a time-dependent horizon is in exact de Sitter equilibrium.

## 2. Identify which count the formula fixes

The bare-branch energy trace inherited from Revision 15.3 is

\[
\epsilon_I=E_0 n_I M_{1/2},\qquad
n_I=\operatorname{Tr}N_I,\qquad
M_{1/2}=\frac{\operatorname{Tr}[(\widehat E_A/E_0)N_I]}{\operatorname{Tr}N_I}.
\]

Thus the energy-equivalent count implied by the horizon relation is

\[
\boxed{X_H\equiv\frac{\epsilon_I}{E_0}
=n_I M_{1/2}
=\frac{\mathcal I_\epsilon}{4\pi V_\epsilon}
=\frac{3H_\epsilon}{16\pi c\ell_P^2}.}
\]

Revision 16.1 calls its last expression n_I. In the more general spectral notation it is X_H; it equals the unweighted trace n_I when M_(1/2) = 1, or when the symbol n_I has been defined as an energy-equivalent count. This is a reconciliation of meanings, not an error in the source's horizon arithmetic.

| Object | Meaning | Units |
|---|---|---|
| m/V | Number of independent retained modes per volume | m⁻³ |
| n_I = Tr N_I | Covariance/action weight per volume; for the centered canonical realization, sum_j nu_j/V | m⁻³ |
| X_H = n_I M_(1/2) | Energy-weighted count in units of E_0 | m⁻³ |
| I_epsilon | Horizon entropy divided by k_B | dimensionless nats |
| S(rho) = −Tr rho ln rho | Entropy of a specified coarse quantum state | dimensionless nats |

None of these counts is generally interchangeable. A normalized density operator has Tr rho = 1; this neither fixes m/V nor makes Tr N_I equal to one. Horizon entropy counts logarithmic state information, not independently identified oscillators.

There is an immediate closure check. Branch A gives, conditional on independently known X,

\[
\epsilon_I=\frac{32\pi G\hbar^2}{3c^2}X^2.
\]

Inserting X_H yields exactly

\[
\frac{32\pi G\hbar^2}{3c^2}
\left(\frac{3H_\epsilon}{16\pi c\ell_P^2}\right)^2
=\frac{3c^2H_\epsilon^2}{8\pi G}=\epsilon_I.
\]

It holds for every positive H_epsilon. The horizon relation supplies a consistency condition, not a second independent equation selecting H_epsilon. No fitted Hubble value or observed matter fraction is used in this study.

## 3. Test a definite entropy–energy dictionary

To ask whether entropy could supply the missing mode count, test the following additional identifications:

\[
\boxed{S(\rho)=\mathcal I_\epsilon,\qquad
U\equiv\operatorname{Tr}(\rho H_{\rm can})=U_\epsilon.}
\]

Use the same type of finite quantum canonical realization as WEB-026/031:

\[
H_{\rm can}=\sum_{j=1}^{m}E_j\left(\hat n_j+\tfrac12\right),
\qquad E_j\ge E_{\rm gap}>0.
\]

E_gap is a lower bound on the one-quantum normal-mode energies, not the many-mode ground energy. Independent normal modes are counted once. The +1/2 reference energy is retained; no subtraction, extra entropy degeneracy or gravitational counterterm is silently added. Any stable quadratic couplings already absorbed into these normal modes are covered by the same argument. New interacting or constrained sectors need their own Hamiltonian and state space.

The comparison below permits any density operator of these modes with finite mean energy and entropy. It does not assume equilibrium, Gaussianity, absence of squeezing, zero first moments, or absence of correlations. In particular it covers the centered states of the prior studies. Nonzero means contribute their actual energy; they are not hidden from the energy budget.

### 3.1 The one-mode optimum

A Gibbs oscillator with action weight nu = mean(n) + 1/2 has entropy in nats

\[
s(\nu)=(\nu+\tfrac12)\ln(\nu+\tfrac12)
-(\nu-\tfrac12)\ln(\nu-\tfrac12),\quad \nu\ge\tfrac12.
\]

Its entropy per action weight obeys

\[
\frac{d}{d\nu}\frac{s(\nu)}\nu
=-\frac{\ln(\nu^2-1/4)}{2\nu^2}.
\]

The ratio vanishes at nu = 1/2 and in the infinite-occupation limit. Its unique maximum occurs at

\[
\nu_c=\frac{\sqrt5}{2},\qquad
\boxed{x_c\equiv\max_{\nu\ge1/2}\frac{s(\nu)}\nu
=2\operatorname{asinh}(1/2)
=0.962423650119207.}
\]

The equivalent expression 2 ln[(1 + sqrt(5))/2] is an elementary oscillator optimization constant. It is not a newly selected gravitational coefficient.

### 3.2 Proof for all states, including correlations

Take a comparison Gibbs state at beta_c = x_c/E_gap. Its partition function factors because the Hamiltonian is a sum of independent normal modes:

\[
Z_c=\prod_j\frac1{2\sinh(\beta_cE_j/2)}\le1,
\]

since 2 sinh(x_c/2) = 1 and E_j >= E_gap. Positivity of quantum relative entropy gives

\[
D(\rho\Vert\rho_c)
=-S(\rho)+\beta_cU+\ln Z_c\ge0.
\]

Consequently,

\[
\boxed{S(\rho)\le\beta_c U+\ln Z_c
\le\frac{x_c}{E_{\rm gap}}U.}
\]

The second inequality is sharp for equal-gap modes in their product Gibbs state at beta_c. Other spectra can make the bound stricter. The proof uses a comparison state, not a claim that the physical IHD state thermalizes to it. Correlation, squeezing and non-Gaussian state choices cannot evade the bound for this Hamiltonian. Increasing mode multiplicity scales both energy and maximum entropy; the same inequality still applies.

This is a finite-mode result. It can be carried to a limit only when energy, entropy and the comparison partition function remain controlled. It does not establish a finite continuum vacuum trace or close PSD-8. The proof's ingredients are the same Gibbs normalization and relative-entropy inequality already used in WEB-026; their application to the horizon ratio is the new diagnostic here.

## 4. Compare with the inherited IHD spectrum

The joint dictionary would require U/S = E_0/(4pi). Combining this with the bound yields the necessary condition

\[
\boxed{\frac{E_{\rm gap}}{E_0}\le\frac{x_c}{4\pi}
=0.0765872406325083.}
\]

Equivalently, E_gap/hbar <= 0.153174481265017 H_epsilon. This is a constraint on any proposed oscillator realization carrying the full entropy and energy under these assumptions. It is not a prediction of a new soft mode, and satisfying it would not prove the rest of the source dictionary.

WEB-014 recovers the native norm energy

\[
E_A(u)^2=2\hbar H E_*\cosh(2u).
\]

If these norm energies are used as the canonical oscillator quantum energies, their minimum satisfies E_gap >= sqrt(2 hbar H E_*); the lower bound is attained when the retained support includes u = 0. Restricting the support away from u = 0 only strengthens the entropy obstruction.

At the floor's own reference H = H_epsilon, two explicitly labelled substitutions give:

| Choice of E_* in the norm spectrum | Minimum E_gap/E_0 | Maximum I_epsilon fraction at U_epsilon | Lower bound on U/U_epsilon for full I_epsilon |
|---|---:|---:|---:|
| Bare: E_* = E_0 | 1 | 0.07658724063 | 13.05700521 |
| Running: E_* = 2 hbar sqrt(H_epsilon² + H²) | 2^(1/4) = 1.189207115 | 0.06440193610 | 15.52748350 |

The running relation follows the Revision 15.3 bridge. The second row is a separate, conditional comparison; it is not a change to the bare Branch-A derivation above. E_0 remains the inherited horizon energy unit in both rows. In the running energy trace, epsilon_I/E_* differs from epsilon_I/E_0 and must not be substituted for it.

**Conditional verdict:** the native-gapped, positive-canonical-energy realization cannot simultaneously be the full horizon entropy carrier and the assigned floor energy. This excludes that combined dictionary for every state of those modes; it does not exclude the covariance formalism, the horizon area law, or an IHD action with different energy and entropy identifications.

![Conditional horizon entropy and energy test](01_horizon_entropy_energy_bound.png)

The colored bars are lower bounds for carrying the entire specified horizon entropy, not fitted energies or measured dark-sector fractions. A nonuniform native spectrum need not attain these bounds. The gray bar is the inherited floor energy available under the tested identification.

## 5. Executed checks and their limits

The accompanying [executed notebook](IHD-WEB-032_Executed.ipynb) and [code](horizon_normalization.py) perform:

- Seven exact symbolic identities, including the horizon count, the Branch-A substitution and the entropy-ratio derivative.
- An independent numerical maximum of s(nu)/nu: nu = 1.118033988866, compared with sqrt(5)/2 = 1.118033988750.
- Four direct Fock-sum controls at cutoffs 80 and 100 for mode-energy ratios 1 and 1.7. The two cutoff outputs agree to stored double precision; the maximum partition-function residual against the analytic answer is 1.12e-16.
- Thirty-two finite density-matrix controls, including coherent/correlated states and an entangled pure state. The relative-entropy certificate has maximum residual 3.56e-15. These are representative checks of the analytic proof, not an exhaustive numerical proof over all states.
- Four multiplicity controls from one to one million equal-gap modes, verifying that multiplicity does not repair the entropy-to-energy ratio.

The Fock cutoff is a computational convergence check on a convergent oscillator sum. It is not a physical ultraviolet regulator for IHD. All inputs are algebraic or synthetic; no cosmological abundance, observed H value, photon pivot or old-band calibration enters these ratios.

## 6. The remaining physical step

The restored horizon formula supplies the normalization target **conditional on H_epsilon**. A physical realization still needs an independent state/mode prescription and a map from its information to the metric source.

To use horizon information as that missing prescription, the next finite derivation must specify **which entropy belongs to the retained coarse sector and which energy the same effective action couples to the metric**. The gravitational boundary entropy can differ from the retained state's entropy; metric energy can contain terms absent from raw positive oscillator energy. Either distinction must be derived with its normalization and reference convention, rather than introduced as an adjustable factor that makes the table agree.

A subtraction of oscillator ground energy would change the inequality's assumptions and the energy dictionary. Adding softer modes would change the physical spectrum and its measure. Neither is supplied here as an automatic repair. The earlier background-pressure and compression-response failures remain recorded in WEB-026/030. A consistent dictionary must also satisfy those source constraints.

| Item | Status after WEB-032 |
|---|---|
| Horizon information → energy-equivalent count | Restored exactly, conditional on H_epsilon and zeta_I = 1 |
| X versus n_I versus literal mode count | Reconciled explicitly |
| Horizon count as independent Branch-A closure | Insufficient: substitution is an identity |
| Full horizon entropy = coarse oscillator entropy and floor energy = retained canonical energy | Excluded for the stated native-gapped floor-reference realization |
| Physical state density and absolute spectral amplitude | Open |
| Boundary entropy / coarse-state / metric-energy dictionary | Open, with the compatibility constraint above |
| Continuum convergence, PSD-8 | Open |

## Sources and reproducibility

Internal source commit: b63496b3178085fbf4c5cd4fce52e1c95a10879f. Exact source paths and Git blob hashes are recorded in [provenance.json](provenance.json).

- Revision 16.1, §§6 and 10: area entropy, E_0 = 4pi k_B T_epsilon, and horizon/volume count. Its explicit open state-count qualification is retained.
- Revision 15.3, §§1 and 3: bare/running distinction, the bridge, and the energy-weighted spectral normalization.
- [PSD normalization note](../../../PSD_NORMALIZATION.md), §§4–5: Branch-A conditional closure and its independent-input requirement.
- [WEB-014](../IHD-WEB-014/IHD-WEB-014_Spatial_Map.md), §§2–3: native norm energy and the distinction between an internal label and physical mode counting.
- [WEB-026](../IHD-WEB-026/IHD-WEB-026_Coarse_Physical_State_and_Source_Test.md), §§1–2: finite canonical state, retained half-quanta, Gibbs partition and relative entropy.
- [WEB-031](../IHD-WEB-031/IHD-WEB-031_Spectral_Normalization.md), §§1–2: canonical covariance normalization and remaining physical measure.
- [Revision 17 / accepted 16.3 reconciliation](../../../revision/rev17/reconciliation/IHD_Revision_17_Reconciliation_with_16_3.md): current reading conventions; no archival outputs are recalibrated here.

[1] G. W. Gibbons and S. W. Hawking, *Cosmological event horizons, thermodynamics, and particle creation*, Physical Review D **15**, 2738–2751 (1977), [doi:10.1103/PhysRevD.15.2738](https://doi.org/10.1103/PhysRevD.15.2738). Primary-source context for cosmological horizon entropy and temperature. The precise IHD energy/count identities used here come from Revision 16.1, not from an attribution of the oscillator dictionary to that paper.

Reproduce from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python analysis/web/studies/IHD-WEB-032/build_notebook.py
```

The builder executes its displayed code cells sequentially in CPython and captures their real outputs. The notebook includes the generated figure as a Markdown attachment. This is not a claim of execution by a Jupyter kernel. The manifest hashes every included study file except the manifest itself. Python, NumPy, SciPy, SymPy and Matplotlib versions are recorded in environment.json.

Prepared with OpenAI Codex assistance. This working continuation preserves the accepted revision sources and the frozen WEB-001–030 archive.
