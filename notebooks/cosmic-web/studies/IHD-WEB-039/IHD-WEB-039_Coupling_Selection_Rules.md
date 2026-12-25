# IHD-WEB-039 — Coupling selection rules

Information Horizon Dynamics · 17 December 2026, Pacific · Continuation of WEB-038

**Result.** The inherited homogeneous dispersion supplies a differential diagonal lapse vertex. Two branches can have the same instantaneous oscillator energy while coupling differently to the lapse. That is the source contrast required by WEB-038's internally conserved population response.

This contrast is necessary but insufficient. The frozen quadratic action has no population exchange between its independent normal modes. A relaxing channel must connect the contrasting modes, respect the relevant conserved quantities, and have nonzero state weight. A positive quartic pair-exchange candidate passes frozen energy and conditional momentum selection, but its coefficient, full metric completion and coarse relaxation law remain to be derived.

## 1. Differentiate the inherited action at fixed canonical labels

Use the conditional homogeneous canonical action of MEM-005 and WEB-025:

$$
S_Q=\frac12\sum_{\kappa}\int dt\,N
\left[(D Q_\kappa)^2-F_\kappa(a,H)Q_\kappa^2\right],
\qquad D=N^{-1}\partial_t,\quad H=D\ln a,\quad V=V_ca^3.
$$

There is no volume multiplier in the canonical kinetic term. The finite mode count is declared; it is not a derived spatial density. Let

$$
p=\kappa/a,\qquad F_p=p^2+\frac{W(H)}{p^2},
\qquad W(H)=A H^2+B H^4,\quad A>0,\ B\ge0,\ H>0.
$$

Here A and B rename MEM-005's independent coefficients e0 squared and r. They are held fixed in the metric variation. No historical fitted alpha or matter fraction fixes them in this study. In c=1 frequency units, p and H have units of inverse time, A has units of inverse time squared, and B is dimensionless. Numerical examples additionally set hbar and k_B to one and use scaled units.

At fixed coordinate expansion H_c = partial_t ln(a), a lapse change gives H = H_c/N. Hold the canonical label kappa and a fixed, hence p fixed. The coordinate-time one-quantum energy is

$$
\varepsilon_p(N)=N\hbar\sqrt{F_p(a,H_c/N)}.
$$

Its dimensionless diagonal lapse coefficient is

$$
\boxed{
d_p=\frac{\partial_N\varepsilon_p|_{N=1}}{\hbar\omega_p}
=1-\frac{H F_{p,H}}{2F_p}
=\frac{p^4-BH^4}{p^4+W},
\qquad \omega_p=\sqrt{F_p}.}
$$

The full source operator, obtained before taking an expectation value, is

$$
B_{N,p}=\frac12[P_p^2+(F_p-HF_{p,H})Q_p^2]
=\hbar\omega_p\left[
d_p(n_p+\tfrac12)-\frac{1-d_p}{2}(a_p^2+a_p^{\dagger2})
\right].
$$

Thus the diagonal coefficient does not replace the full metric vertex. The pair channel remains, as do second metric derivatives and the stress/constraint equations of a complete action. This homogeneous source vertex alone is not a gauge-invariant gravitational observable.

For B > 0, d_p can be negative at small p even though F_p > 0 and the canonical oscillator energy is positive. This is a metric-source sign, not a proof of a dynamical ghost and not permission to equate positive oscillator energy with gravitational mass. MEM-005's failed stationary-floor identification is not repaired by this algebra.

## 2. Equal energies can have different metric couplings

Introduce a logarithmic spectral position, distinct from MEM-005's squared-frequency variable:

$$
u=\ln\frac{p}{W^{1/4}},\qquad
\eta=\frac{H W_H}{2W}=\frac{A+2BH^2}{A+BH^2}.
$$

Then

$$
\omega(u)=W^{1/4}\sqrt{2\cosh 2u},\qquad
\boxed{d(u)=1-\frac{\eta}{1+e^{4u}}.}
$$

The mirror branches satisfy

$$
\boxed{\omega(u)=\omega(-u),\qquad
d(u)-d(-u)=\eta\tanh 2u,}
\qquad d(u)+d(-u)=2-\eta.
$$

For the declared positive coefficients, 1 <= eta < 2, with 2 reached as a limiting case. The contrast vanishes at the spectral minimum u=0 and is nonzero away from it.

This result uses the off-background dependence W(H), not an on-shell replacement of H by a fitted cosmological solution. A different off-background completion can change the metric vertex.

There is a consequential coordinate trap. Holding u fixed while varying the lapse moves the physical spectral label:

$$
p(N)=W(H_c/N)^{1/4}e^u.
$$

That derivative instead gives

$$
d_{\rm moving}=1-\eta/2.
$$

It is independent of u because it follows the moving minimum. It is a different variation. WEB-035's logarithmic representation does not authorize replacing the fixed-label metric derivative by this moving-label derivative. Merely changing coordinates cannot erase a physical source contrast.

![Fixed-label lapse coupling and the different moving-label variation](01_native_lapse_selection.png)

The plot uses A=B=H=1, hence eta=1.5. These are scaled controls, not cosmological parameters.

## 3. Project all conserved directions, not only total energy

WEB-038 projected the total-energy direction for a declared internally equilibrating reduction. Whether such equilibration occurs depends on the coupling. In the frozen, diagonal quadratic action, every normal-mode occupation is conserved. That model has no internally relaxing population sector even when d(u) varies.

For a conditional thermal reduction, let x_i be changes in additive sector energies, T the reference temperature and C_i > 0 the heat capacities. Define

$$
D=\operatorname{diag}(T C_i),\qquad
\mathcal A(x,h)=\frac12x^TD^{-1}x+h\,d^Tx,\qquad h=\delta N.
$$

Let a declared symmetric positive-semidefinite exchange generator L produce

$$
\dot x=-L(D^{-1}x+d h).
$$

In this convention D has energy units and L has energy per time units. Let the columns of Q span ker(L). The charges Q^T x are then conserved. For initially vanishing charge perturbations, the static population susceptibility is

$$
\boxed{
\chi_{\rm pop}(0)=d^TD_\perp d,\qquad
D_\perp=D-DQ(Q^TDQ)^{-1}Q^TD.}
$$

The sign convention is delta<B_d>_pop = -chi_pop h. The susceptibility is nonnegative. Explicit metric work and metric contacts are separate from this population contribution.

For a graph Laplacian with positive edge conductances,

$$
\boxed{\chi_{\rm pop}(0)>0\quad\Longleftrightarrow\quad Ld\ne0.}
$$

Equivalently, d must vary within at least one connected exchange component. Distinct couplings on components that cannot exchange energy do not help. This assumes D is positive; an empty or zero-temperature population sector requires its limiting treatment.

At finite probe frequency,

$$
\chi_{\rm pop}(\omega)
=d^T(LD^{-1}-i\omega I)^{-1}L d
=\sum_{\gamma_\alpha>0}
|\langle e_\alpha,D^{1/2}d\rangle|^2
\frac{\gamma_\alpha}{\gamma_\alpha-i\omega},
$$

where e_alpha and gamma_alpha are eigenvectors and eigenvalues of D^(-1/2) L D^(-1/2). The zero modes are projected out before the static limit. Taking a zero-rate limit at fixed nonzero frequency removes the response; taking the static limit first presumes arbitrarily long relaxation time.

The graph examples test this declared coarse law, not native IHD rates. Equal-and-opposite exchange noise or a projected memory kernel would also have to preserve its charges. The slow-variable/conserved-density organization is consistent with the general partial-equilibrium logic discussed in Hydro+ [1]; the vertex and graph selection equations here are independently derived.

## 4. The state must give the selected channel weight

For two degenerate mirror modes in a Gibbs comparison, their single-mode heat capacities are equal:

$$
C(u,T)=\left(\frac{\hbar\omega(u)}{T}\right)^2
n_B(\omega)[n_B(\omega)+1],\qquad k_B=1.
$$

If these modes can internally equilibrate with only their summed energy constrained, WEB-038 becomes

$$
\boxed{\Delta\chi_{\rm mirror}
=\frac{T C(u,T)}2\,\eta^2\tanh^2(2u).}
$$

Near u=0 this scales as 2 T C(0,T) eta squared u squared. At large absolute u and fixed finite T, thermal population weight is suppressed as the mode energy grows. At T=0 this thermal population term vanishes. The pair/coherence response of the full source need not vanish with it.

This is a conditional thermodynamic susceptibility, not a thermal reset of IHD's inherited non-KMS normal and pair matrices. It is also not the equilibrium susceptibility of the quartic interacting Hamiltonian introduced below. Equal stationary mode weights can suppress a coherent difference-frequency response, as in WEB-018, even where a thermodynamic re-equilibration comparison is nonzero. These refer to different state protocols and dynamical channels.

![Conditional mirror susceptibility at three scaled temperatures](02_mirror_population_weight.png)

The finite Gibbs check changes the source and independently adjusts temperature to preserve entropy. Its first-order population energy change is zero; the explicit work from shifting the levels is retained. It does not identify a finite microcanonical covariance with a Gaussian conditional covariance.

The plotted per-mode comparison also presumes both branches are actually present. A finite spectral support, a retained/unresolved gate, unequal degeneracies or unequal coarse capacities changes the available pairs and weights. General sectors use T C_R C_U/(C_R+C_U) times the squared coupling contrast. No equality of physical branch measures or continuum amplitude is inferred from omega(u)=omega(-u).

## 5. A homogeneous bilinear faces a momentum selection rule

The inherited homogeneous labels are not yet derived spatial momenta. If that identification is made, translation invariance imposes a further condition.

A homogeneous, number-conserving bilinear a_p^dagger a_q carries momentum p-q, so it requires p=q unless another degree of freedom or an inhomogeneous source carries the difference. Mirror branches have different magnitudes away from the minimum. A bare homogeneous bilinear cannot directly exchange their populations while conserving momentum.

A finite-wavenumber source or a dynamical driver can carry the missing momentum and energy, but its stress and exchange must then be included as in WEB-038. Even without a physical momentum identification, the inherited diagonal quadratic Hamiltonian contains no interbranch exchange term on its own.

## 6. An explicit positive quartic candidate passes the frozen kinematic test

For an illustrative spatial interpretation, take collinear opposite-momentum pairs with magnitudes p and q satisfying

$$
pq=\sqrt W,\qquad \omega(p)=\omega(q).
$$

Define four canonical annihilation operators and pair amplitudes

$$
A_R=a_{+p}a_{-p},\qquad A_U=a_{+q}a_{-q}.
$$

These are amplitudes of the coarse canonical modes, not a claim of a new microscopic particle species. Consider the declared interaction

$$
\boxed{H_{\rm int}=\lambda(A_R-A_U)^\dagger(A_R-A_U),\qquad \lambda\ge0.}
$$

Lambda has energy units with dimensionless annihilation operators. The diagonal quartic terms are retained; the candidate is positive by construction. It is not just an isolated cross term whose lower bound has been ignored.

At the frozen resonant background, with free energy H0, total physical momentum P and total oscillator excitation number N_exc,

$$
[H_0,H_{\rm int}]=[P,H_{\rm int}]=[N_{\rm exc},H_{\rm int}]=0.
$$

But the diagonal lapse source is sensitive to the exchange:

$$
[B_d,H_{\rm int}]\ne0
\quad\hbox{if}\quad d(p)\ne d(q).
$$

A transfer of one opposite-momentum pair changes the diagonal source by

$$
\Delta B_d=2\hbar\omega[d(q)-d(p)]
$$

while preserving the free oscillator energy. Thus energy conservation does not require the lapse source to be proportional to that energy.

For A=B=H=1 and the mirror coordinates u=+-0.6, the scaled values are

| Quantity | Value |
|---|---:|
| Inner label p | 0.652650702439 |
| Outer label q | 2.166876641805 |
| Common frequency | 2.263030561038 |
| Inner diagonal lapse coefficient | -0.375240955259 |
| Outer diagonal lapse coefficient | 0.875240955259 |
| Pair source contrast, hbar=1 | 5.659757559056 |

The operator tests use complete fixed-total-excitation sectors of 2, 3 and 4 quanta. These finite-dimensional sectors are invariant under this candidate, so no occupation-boundary truncation contaminates their commutators.

Detuning the outer free frequency removes commutation with H0. This excludes exact resonant free-energy exchange; it is not a violation of total energy conservation under a time-independent full Hamiltonian H0+H_int. In an expanding background, fixed canonical labels need not remain on resonance, so bandwidth, detuning and geometric work must enter the eventual dynamics.

The candidate preserves parity and total excitation number. Initial states invariant under either the corresponding global phase symmetry or total parity keep zero first moments. Zero mean by itself is not a sufficient condition for an arbitrary non-Gaussian state to retain zero mean under nonlinear dynamics.

### An allowed operator can still be silent in the chosen state

For the exactly degenerate free modes, a free Gibbs state is proportional to the identity within each fixed-number sector. It commutes with both the candidate interaction and B_d. Driving only the diagonal source then leaves this state unchanged: its coherent population response is exactly zero. The nonzero commutator of the two operators is not sufficient without state weight.

The two-state, zero-momentum sector spanned by one R pair and one U pair makes this explicit. After dropping the common free energy,

$$
H_{\rm int}=\lambda
\begin{pmatrix}1&-1\\-1&1\end{pmatrix},
\qquad
B_d=\begin{pmatrix}b_R&0\\0&b_U\end{pmatrix}.
$$

In a separately prepared Gibbs state of this interacting Hamiltonian, the static coherent susceptibility instead is

$$
\chi_{\rm pair}^{\rm interacting}(0)
=\frac{(b_U-b_R)^2}{4\lambda}\tanh\frac{\lambda}{T},
\qquad\lambda>0.
$$

The excitation gap is 2 lambda and the finite response has coherent poles at probe frequencies +-2 lambda/hbar. It is not a Markov relaxation pole. Nine independently diagonalized source controls verify the static formula. The free Gibbs preparation and this interacting Gibbs preparation are physically distinct; neither is assigned to IHD without justification. The limit lambda -> 0 after the static limit must not be mistaken for a nonzero real-time response of the uncoupled model.

## 7. The next state variable is a fourth-order correlation

The exchange current is

$$
\boxed{\frac d{dt}\langle n_{R+}\rangle
=-\frac{2\lambda}{\hbar}
\operatorname{Im}\langle A_R^\dagger A_U\rangle.}
$$

The same current changes n_R-; the U pair changes oppositely. This is a fourth-order mode correlation. A quartic Hamiltonian generally drives the state away from Gaussianity, so the closed quadratic covariance equations do not determine it. A factorized Gaussian state with no interbranch correlations can have zero instantaneous current even though the interaction subsequently generates the needed fourth moment.

This leaves a concrete next calculation: retain the connected fourth-order correlations, or derive and justify a projected kinetic/memory closure, while keeping all relevant conserved quantities and preparation terms. A finite Hamiltonian can exchange energy coherently and recur. It does not establish an irreversible positive conductance merely because it is coarse grained.

The candidate is only a mode-space construction. Its lambda dependence on geometry, interaction contribution to the metric source and contacts, rotational/spatial completion, and relation to the inherited information state remain open. In particular, [B_d,H_int] tests the inherited quadratic part of the source; it is not the variation of the unknown complete interacting action. The inverse-label dispersion is not promoted to an independently validated causal spatial theory.

## 8. Executed verification and disposition

The executed notebook runs the supplied source in three sequential local CPython cells. It records actual output and embeds the two plots individually. It does not claim a Jupyter-kernel or Mathematica run.

| Independent check | Executed result |
|---|---:|
| Symbolic identities | 7, all residuals exactly zero |
| Fixed-label and moving-label finite derivatives | 75 cases; maximum error 1.24e-12 |
| Full single-mode lapse operator, including pair terms | maximum error 2.85e-14 |
| Declared exchange graphs | no exchange, two components, connected control |
| Random dynamic inverse versus modal response | 30 cases; maximum error 1.07e-14 |
| Independently adjusted constant-entropy Gibbs pairs | 12 cases; maximum error 1.83e-10 |
| Quartic free-energy and number commutators | zero in all three tested invariant sectors |
| Quartic momentum commutator | maximum norm 2.18e-15 |
| Fourth-moment current identity | checked directly with Fock matrices |
| Two-state interacting Gibbs source check | 9 cases, analytic formula versus independent level perturbations |

The two connected-graph examples happen to have equal static susceptibility because each mirror component has the same capacity-weighted mean coupling. That equality is a symmetry of this control, not a generic independence from graph topology.

| Selection question | Disposition |
|---|---|
| Does the inherited homogeneous spectrum supply source contrast? | Yes, under its stated off-background action |
| Does its free quadratic dynamics exchange normal-mode populations? | No at frozen geometry |
| Can an arbitrary different coefficient be inserted as a native coupling? | No; the vertex must come from metric variation |
| Can resonant opposite-momentum pair exchange pass the frozen constraints? | Yes, for the explicitly declared positive quartic candidate |
| Is an irreversible exchange rate or actual state weight determined? | No |
| Is the interaction part of a fully varied spatial IHD action? | Not yet |

The accepted Revision 16.3 calibration, expansion-first baseline and previous studies are preserved. No shear/curvature/friction branch is reinstated, no microscopic vacuum-particle account is claimed, and no abundance or lensing amplitude is inferred. Physical state, mode measure, independent normalization, finite-k gravitational response and continuum PSD-8 remain open.

## Sources and ancestry

- [WEB-017: projected coarse covariance closure](../IHD-WEB-017/IHD-WEB-017_Coarse_Grained_Closure.md).
- [WEB-018: weighted covariance and conditional metric vertices](../IHD-WEB-018/IHD-WEB-018_Weighted_Covariance_and_Metric.md).
- [MEM-005: inherited homogeneous action, independent coefficients and source-matching obstruction](../IHD-WEB-025/inputs/IHD-MEM-005_Causal_Stress_Addendum_2026-11-28.md).
- [WEB-025: full covariance transport and metric stress](../IHD-WEB-025/IHD-WEB-025_Covariance_Transport_and_Moving_Accessibility.md).
- [WEB-035: logarithmic spectral representation](../IHD-WEB-035/IHD-WEB-035_Logarithmic_Spectral_Measure.md).
- [WEB-036: full metric derivatives and source contacts](../IHD-WEB-036/IHD-WEB-036_Metric_Completion_and_Compression.md).
- [WEB-037: state protocols and pair response](../IHD-WEB-037/IHD-WEB-037_State_Dependence_and_Metric_Response.md).
- [WEB-038: conserved exchange and coupling](../IHD-WEB-038/IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.md).
- [Current research baseline](../../../../corpus/CURRENT_STATUS.md).

[1] M. Stephanov and Y. Yin, *Hydro+: hydrodynamics with parametric slowing down and fluctuations*, Physical Review D 98, 036006 (2018), [arXiv:1712.10305](https://arxiv.org/abs/1712.10305). Background for partial equilibrium with conserved densities and additional slow variables; not evidence for the proposed IHD interaction.

Prepared with OpenAI Codex assistance. The new selection derivation and numerical controls are research calculations under the stated assumptions, not observational validation.
