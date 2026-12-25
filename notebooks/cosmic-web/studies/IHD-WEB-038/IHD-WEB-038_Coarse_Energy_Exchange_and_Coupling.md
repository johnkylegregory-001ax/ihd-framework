# IHD-WEB-038 — Coarse energy exchange and coupling

Information Horizon Dynamics · 17 December 2026, Pacific · Continuation of WEB-037

**Result.** The coarse exchange law can be closed with a declared coupling and a dynamical energy partner, while retaining zero mean information fluctuations and their complete covariance. The coupling force, power transfer and metric continuity equation follow from the same action.

A further constraint sharpens WEB-037: internal redistribution cannot relax the conserved total-energy direction. In a two-sector thermal reduction, the additional lapse susceptibility is

$$
\boxed{\Delta\chi_{NN}^{\rm internal}
=T\,\frac{C_R C_U}{C_R+C_U}(d_R-d_U)^2.}
$$

Here $d_R,d_U$ are the diagonal lapse-coupling coefficients, not interaction rates. Identical coefficients give zero response in this homogeneous population channel even when energy is exchanged internally. WEB-037's fixed-temperature correction requires an external thermal preparation or reservoir; it cannot simply be assigned to redistribution inside a closed system.

The finite calculations below verify the energy accounting and this constrained response. They do not derive IHD's native coupling, irreversible conductance, mode density or gravitational amplitude.

## 1. Reuse the exchange law already present in the framework

WEB-017 derived projected covariance memory. WEB-022 derived the retained–unresolved exchange term, and WEB-025 retained both the normal and pair matrices and the interaction-energy current. Those results are the starting point, not new closures discovered here.

For fixed canonical retained variables $r$ and unresolved variables $u$, write

$$
\Sigma=\begin{pmatrix}\Sigma_R&C\\C^T&\Sigma_U\end{pmatrix},
\qquad H=\frac12z^TGz,\qquad A=JG.
$$

For a specified quadratic action,

$$
\dot\Sigma_R=A_{RR}\Sigma_R+\Sigma_RA_{RR}^T+\mathcal J_R,
\qquad
\boxed{\mathcal J_R=A_{RU}C^T+CA_{RU}^T.}
$$

The cross-covariance itself obeys

$$
\dot C=A_{RR}C+A_{RU}\Sigma_U+\Sigma_RA_{UR}^T+CA_{UU}^T.
$$

Thus the exchange is determined by a coupling and correlations. It is not a free source assigned to diagonal populations. All first moments may remain zero.

For $H_R=r^TG_Rr/2$ in a cell of proper volume $V$,

$$
\mathcal Q_R=\frac1{2V}\operatorname{Tr}(G_R\mathcal J_R).
$$

The interaction energy is $E_{\rm int}=\operatorname{Tr}(G_{RU}C^T)$. At fixed geometry and fixed Hamiltonian,

$$
\dot E_R+\dot E_U+\dot E_{\rm int}=0.
$$

Consequently $\mathcal Q_R=-\mathcal Q_U$ is generally false if interaction energy is omitted. Eliminating unresolved variables retains WEB-017's memory and initial-state terms. A changing projection also contributes its derivative. No Markov rate follows just from calling the description coarse grained.

## 2. Make the coupling and its conjugate force explicit

Use the complete finite bath of WEB-033 and let a dimensionless coarse variable $\xi$ control its coupling:

$$
H_Q=\frac12(P^2+\Omega^2Q^2)
+\frac12\sum_j\left[p_j^2+\omega_j^2
\left(x_j-\frac{g_j(\xi)}{\omega_j^2}Q\right)^2\right].
$$

At fixed proper $\Omega,\omega_j$, differentiation gives

$$
\boxed{\mathcal F_\xi\equiv\langle H_{Q,\xi}\rangle
=\sum_jg_j'(\xi)
\left[\frac{g_j(\xi)}{\omega_j^2}\langle Q^2\rangle
-\langle Qx_j\rangle\right].}
$$

The first contribution comes from the counterterm and cannot be discarded. The second is a retained–unresolved correlation. Both have a physical role even for $\langle Q\rangle=\langle x_j\rangle=0$. With dimensionless $\xi$, $\mathcal F_\xi$ has energy units and $\dot\xi\mathcal F_\xi$ has power units.

For one explicit energy allocation, include the counterterm in the retained energy:

$$
E_R=\frac12\left[\langle P^2\rangle+
\left(\Omega^2+\sum_jg_j^2/\omega_j^2\right)\langle Q^2\rangle\right],
$$
$$
E_U=\frac12\sum_j\left(\langle p_j^2\rangle+\omega_j^2\langle x_j^2\rangle\right),
\qquad E_{\rm int}=-\sum_jg_j\langle Qx_j\rangle.
$$

Their fixed-volume evolution is

$$
\dot E_R=\sum_jg_j\langle Px_j\rangle+
\dot\xi\sum_j\frac{g_jg_j'}{\omega_j^2}\langle Q^2\rangle,
\qquad
\dot E_U=\sum_jg_j\langle Qp_j\rangle,
$$
$$
\dot E_{\rm int}=-\sum_jg_j
\left(\langle Px_j\rangle+\langle Qp_j\rangle\right)
-\dot\xi\sum_jg_j'\langle Qx_j\rangle.
$$

Adding them gives the complete work law

$$
\boxed{\dot E_Q=\dot\xi\,\mathcal F_\xi.}
$$

This identity separates internal transfer from work done by a changing physical coupling. The partition of interaction energy is a declared accounting convention; it does not independently define a local gravitational stress.

## 3. Give the coarse driver its compensating energy and stress

An externally specified $\xi(t)$ supplies or removes work without accounting for its origin. To close that part of the model, use the inherited homogeneous canonical action with a declared dynamical driver:

$$
S=\int dt\,N\left\{
\frac12\left[(Dq)^T(Dq)-q^TF(a,H,\xi)q\right]
+V\left[\frac{\kappa_\xi}{2}(D\xi)^2-W(\xi)\right]\right\},
$$
$$
D=N^{-1}\partial_t,\qquad H=D\ln a,\qquad V=V_ca^3,
\qquad \kappa_\xi>0.
$$

There is no volume factor in the canonical mode kinetic term; this is WEB-025's convention. The physical interpretation of its mode measure remains conditional. It is not silently identified with WEB-037's fixed proper multiplicity, nor with a three-dimensional particle gas. The driver is a coarse variable, not a proposed microscopic constituent.

Set $N=1$ after variation. For a deterministic driver coupled to the expected mode force,

$$
\boxed{\kappa_\xi(\ddot\xi+3H\dot\xi)+W_\xi
=-\frac1{2V}\operatorname{Tr}(F_\xi\Sigma_{qq}).}
$$

The complete mode covariance still satisfies

$$
\dot\Sigma=A\Sigma+\Sigma A^T,\qquad
A=\begin{pmatrix}0&\mathbf1\\-F&0\end{pmatrix}.
$$

This is a conservative mean-force coupling to a classical coarse coordinate. It is exact for the mode covariance along its specified trajectory; it is not a solution for quantum fluctuations of the driver itself.

The same action gives the inherited mode metric source

$$
\rho_Q=\frac1{2V}\operatorname{Tr}
\left[\Sigma_{pp}+(F-HF_H)\Sigma_{qq}\right],
$$
$$
p_Q=\frac1{6V}\left[
-\operatorname{Tr}(aF_a\Sigma_{qq})
+\frac d{dt}\operatorname{Tr}(F_H\Sigma_{qq})\right].
$$

For the driver,

$$
\rho_\xi=\frac{\kappa_\xi}{2}\dot\xi^2+W,\qquad
p_\xi=\frac{\kappa_\xi}{2}\dot\xi^2-W.
$$

Direct differentiation, using the mode and driver equations, yields

$$
\boxed{\dot\rho_Q+3H(\rho_Q+p_Q)
=\mathcal Q_\xi,\qquad
\dot\rho_\xi+3H(\rho_\xi+p_\xi)=-\mathcal Q_\xi,}
$$
$$
\boxed{\mathcal Q_\xi=
\frac{\dot\xi}{2V}\operatorname{Tr}(F_\xi\Sigma_{qq}).}
$$

Thus the combined source is conserved on this prescribed homogeneous geometry. Geometric work is already included and must not be added again as an unexplained energy supply. If a later reduction adds covariance forcing, it must also retain the corresponding source terms identified in WEB-022.

For a clock-dependent stiffness $F(X,\xi)$, the same principle requires its first and second metric vertices and its mixed $X,\xi$ derivative. In the clock gauge $X=N^{-2}$, the first lapse vertex is $B_N=H-2H_X$. This is different from the exchange force $H_\xi$. Energy balance does not determine either function $g_j(\xi)$ or $g_j(X,\xi)$ uniquely.

### Executed conservative control

Use $\Omega=1$, $\omega_j=(2,3.5)$,

$$
g_j(\xi)=(1.1,0.65)_j[1+(0.8,-0.35)_j\xi],
\quad\kappa_\xi=3,\quad W=\frac12\kappa_\xi(0.25)^2\xi^2.
$$

The initial driver is $(\xi,\dot\xi)=(0.12,0.16)$. The initial factorized mode covariance uses the instantaneous diagonal stiffness frequencies and temperatures $(1.1,0.3,0.45)$ in scaled units. This is a specified non-global-KMS control, not a replacement for the inherited IHD state.

Two trajectories are executed: fixed volume, and prescribed expansion

$$
a(t)=e^{0.03t-0.00025t^2},\qquad
F(a,H,\xi)=a^{-0.4}(1+0.3H^2)K(\xi).
$$

These are synthetic coupling/geometry controls, not the calibrated IHD cosmology. Full covariance and normal/pair snapshots are recorded. The fixed-volume combined energy changes by less than $6.8\times10^{-14}$. Separate mode and driver continuity equations agree with independent time differences within $1.6\times10^{-11}$.

![Conserved coarse energy budget](01_coarse_energy_budget.png)

The energy of the mode sectors alone can change substantially while interaction energy compensates it. The finite conservative dynamics shows exchange and recurrence; it does not establish irreversible thermalization.

## 4. Project out the conserved energy before assigning thermal redistribution

Let $B_d$ be the stationary, energy-diagonal part of a specified lapse vertex. In a Gibbs reference, a small source $h=\delta N$ changes the populations by

$$
\delta p_\alpha=-p_\alpha
\left[\beta(b_\alpha-\langle B_d\rangle)h
+(E_\alpha-\langle H\rangle)\delta\beta\right].
$$

For internal redistribution at linear order, the population part carries no net total-energy input:

$$
\sum_\alpha E_\alpha\delta p_\alpha=0.
$$

This is also the first-order fixed-entropy condition. It does not set the total energy variation to zero: explicit metric work $\langle B_d\rangle h$ remains. It determines

$$
\delta\beta=-\beta
\frac{\operatorname{Cov}(H,B_d)}{\operatorname{Var}(H)}h.
$$

Hence the additional population susceptibility is

$$
\boxed{\Delta\chi_{BB}^{\rm internal}
=\beta\left[
\operatorname{Var}(B_d)-
\frac{\operatorname{Cov}(B_d,H)^2}{\operatorname{Var}(H)}
\right]\ge0.}
$$

This is a linear thermodynamic projection, not an assertion that a finite system's exact microcanonical covariance equals a Gaussian conditional covariance. The finite-state check independently adjusts Gibbs temperatures to preserve entropy after small level perturbations. Additional conserved charges would require further projections. At zero energy variance, the thermal population formula needs its limiting treatment rather than division by zero.

For common spectral scaling in WEB-037, $B_d=(1-2s_X)H$. The projected expression therefore vanishes exactly. Internal equilibration cannot activate the total-energy covariance as though an external fixed-temperature reservoir were present.

The result concerns this homogeneous population contribution. Pair/coherence response, explicit metric contacts, driver backreaction and spatial energy transport can still contribute. It is not a statement that all gravitational response vanishes, or that global energy conservation prevents local clustering.

## 5. A coarse exchange law with coupling, conservation and noise

To exhibit a usable reduction, declare two positive thermodynamic sectors with heat capacities $C_R,C_U>0$ at a shared reference temperature $T$. Their additive energy assignment and exchange variables are additional assumptions. The strongly coupled finite example above is not automatically reduced to this thermal model.

Let $x_R,x_U$ denote energy changes caused by redistribution, with $x_R+x_U=0$. Let the diagonal metric source be

$$
B_d=d_RE_R+d_UE_U.
$$

For sector-specific common clock scalings, $d_i=1-2s_{i,X}(1)$. These coefficients must come from metric variation of the complete action. Assigning different coefficients to obtain a desired response would not derive a physical IHD coupling.

At linear order the thermodynamic availability is

$$
\mathcal A_{\rm th}=
\frac{x_R^2}{2TC_R}+\frac{x_U^2}{2TC_U}
+h(d_Rx_R+d_Ux_U).
$$

With conductance $\mathcal G\ge0$, its dissipative gradient gives

$$
\boxed{\dot x_R=-\dot x_U
=-\mathcal G\left[\frac{x_R}{C_R}-\frac{x_U}{C_U}
+T(d_R-d_U)h\right]+\zeta.}
$$

At $h=0$, the deterministic entropy production is

$$
\dot S_{\rm prod}
=\frac{\mathcal G}{T^2}
\left(\frac{x_R}{C_R}-\frac{x_U}{C_U}\right)^2\ge0.
$$

Define

$$
C_{\rm eff}=\frac{C_RC_U}{C_R+C_U},\qquad
\Gamma_{\rm ex}=\mathcal G\left(\frac1{C_R}+\frac1{C_U}\right).
$$

Then $\dot x_R=-\Gamma_{\rm ex}x_R-\mathcal GT(d_R-d_U)h+\zeta$. With $e^{-i\omega t}$, the population response is

$$
\boxed{\Delta\chi_{NN}(\omega)
=TC_{\rm eff}(d_R-d_U)^2
\frac{\Gamma_{\rm ex}}{\Gamma_{\rm ex}-i\omega}.}
$$

Divide by $V$ for the corresponding density response of a single cell. This is an addition to the complete isolated source/contact response, not its replacement.

The result is the explicit two-sector version of the projected covariance:

$$
T(C_Rd_R^2+C_Ud_U^2)
-T\frac{(C_Rd_R+C_Ud_U)^2}{C_R+C_U}
=TC_{\rm eff}(d_R-d_U)^2.
$$

If $d_R=d_U$, the added response is zero at every frequency. If $d_U=0$ and $C_U\to\infty$, it approaches the retained sector's external-reservoir result $TC_Rd_R^2$. A physical gravitating reservoir cannot be assigned $d_U=0$ without justification; its stress must be accounted for.

In SI units, $\mathcal G$ has units J s$^{-1}$ K$^{-1}$, $C_i$ have units J K$^{-1}$, and $\Gamma_{\rm ex}$ has units s$^{-1}$. The equations above use $k_B=1$ for entropy and the numerical controls. The low-frequency classical equilibrium noise is

$$
\langle\zeta(t)\zeta(t')\rangle
=2k_BT^2\mathcal G\,\delta(t-t'),
\qquad \zeta_U=-\zeta_R.
$$

It gives $\operatorname{Var}(x_R)=k_BT^2C_{\rm eff}$ and opposite cross-covariance. Independent white noise in both sectors would violate the closed energy budget. Quantum/high-frequency or non-KMS states need their appropriate colored noise; this formula is not imposed on the historical IHD state.

The use of relaxing coarse variables alongside conserved densities is consistent with the established partial-equilibrium framework in [E1]. The coupling and response formulas here are derived for the declared two-sector model; they do not identify IHD with that paper's physical application.

### Numerical illustration

For $T=0.7$, $(C_R,C_U)=(2,5)$, $(d_R,d_U)=(1.2,0.4)$ and $\mathcal G=0.3$,

$$
\Gamma_{\rm ex}=0.21,\qquad
\Delta\chi_{NN}(0)=0.64.
$$

The fixed-temperature value would be $2.576$; the conserved-direction subtraction is $1.936$. These are synthetic scaled values, not observational fractions or fitted IHD parameters. Direct forced time evolution agrees with the response function within $6.6\times10^{-11}$.

![Population response to a difference in metric couplings](02_conserved_metric_response.png)

## 6. What would determine the conductance

The conductance is not selected by positivity or conservation. Starting from the exact coupling and full state, use WEB-017's projection to retain the exchange coordinate and all conserved quantities. The omitted initial data and projected current correlation then determine the memory and noise together.

For a stationary classical equilibrium reduction with exchange variance $C_x=k_BT^2C_{\rm eff}$ and projected fluctuating current $\eta_J$, the scalar Mori form is

$$
\dot x(t)=-\int_0^tM(t-s)x(s)\,ds+\eta_J(t),
\qquad
M(t)=\frac{\langle\eta_J(t)\eta_J(0)\rangle}{C_x}.
$$

If that projected correlation decays sufficiently rapidly and its integral exists, the controlled Markov limit gives

$$
\Gamma_{\rm ex}=\int_0^\infty M(t)\,dt,\qquad
\boxed{\mathcal G=\frac1{k_BT^2}
\int_0^\infty\langle\eta_J(t)\eta_J(0)\rangle\,dt.}
$$

The current is evolved by the orthogonal/projected dynamics, with conserved directions removed. Substituting an unprojected finite-system current correlation can give a different or nonconvergent integral. The projection/memory context and its conditions are discussed in [E2]. For quantum equilibrium the appropriate canonical correlation is required; arbitrary symmetrized noise cannot replace it. A nonstationary IHD state needs the corresponding two-time construction.

The finite conservative controls do not supply such a decaying kernel. No $\mathcal G$ is inferred from them, from $3H$, from the gapped-bath strength, or from a decoherence survival fraction.

## 7. Verification, limits and next target

| Executed check | Coverage | Largest absolute residual |
|---|---:|---:|
| Exchange, counterterm force and thermal projection identities | 7 symbolic identities | exactly zero |
| Coupling force versus independent parameter differences | 24 covariance cases | below $6.3\times10^{-12}$ |
| Mode and driver continuity versus time differences | 61 times on each of two geometries | below $1.6\times10^{-11}$ |
| Fixed-volume combined energy | 241 recorded times | below $6.8\times10^{-14}$ |
| Projected susceptibility versus constant-entropy Gibbs states | 24 finite spectra | below $1.7\times10^{-9}$ |
| Frequency response versus direct forced evolution | Two-sector control | below $6.6\times10^{-11}$ |
| Noise covariance/Lyapunov identity | Conserved two-sector control | below $5.6\times10^{-17}$ |

The propagated quantum covariance remains admissible in both driver controls. Full symmetric normal and pair snapshots are recorded; neither matrix is replaced by a diagonal population vector. The notebook records actual sequential CPython execution, not a claimed Jupyter-kernel run.

This study closes the energy accounting for declared coarse couplings and identifies the part of the metric vertex that internal exchange can affect. A physical completion still needs the native coupling and its metric derivatives, the actual initial covariance and measure, and a derived memory kernel. Those inputs must be matched before assigning an irreversible rate or predicting a gravitational amplitude.

The next focused task is to evaluate the native metric vertex after projecting out conserved energy and determine whether a nonzero differential-coupling channel survives. If it does, the same coupling must supply its current memory and noise. Lensing, finite-spatial-wave-number transport and shear remain later tasks.

## Sources and provenance

- [WEB-017](../IHD-WEB-017/IHD-WEB-017_Coarse_Grained_Closure.md): exact covariance projection, memory and initial-state terms.
- [WEB-022](../IHD-WEB-022/IHD-WEB-022_State_Source_Balance.md): resolved/unresolved exchange and interaction-energy accounting.
- [WEB-025](../IHD-WEB-025/IHD-WEB-025_Covariance_Transport_and_Moving_Accessibility.md): full matrix transport and metric continuity with an external driver.
- [WEB-033](../IHD-WEB-033/IHD-WEB-033_Coarse_State_and_Metric_Energy.md): counterterm-complete finite bath.
- [WEB-036](../IHD-WEB-036/IHD-WEB-036_Metric_Completion_and_Compression.md) and [WEB-037](../IHD-WEB-037/IHD-WEB-037_State_Dependence_and_Metric_Response.md): clock/lapse vertices, contacts and state-protocol dependence.
- **[E1]** M. Stephanov and Y. Yin, *Hydro+: hydrodynamics with parametric slowing down and fluctuations near the critical point*, Phys. Rev. D 98, 036006 (2018), [arXiv:1712.10305](https://arxiv.org/abs/1712.10305), sections II and IV.A. Context for coarse relaxing variables with conserved densities, not an IHD mechanism.
- **[E2]** C. Widder, J. Zimmer and T. Schilling, *On the generalized Langevin equation and the Mori projection operator technique*, [arXiv:2503.20457v6](https://arxiv.org/abs/2503.20457v6). Context for projected memory and fluctuating forces; the finite identities and controls above are independently calculated.

Historical WEB-017–025 numerical calibrations are not imported into the new controls. The accepted Revision 16.1/16.3 reading and earlier retired-branch decisions remain in force. Input identities and the repository base are in [provenance.json](provenance.json). Developed with OpenAI Codex assistance at the author's request; finite consistency is not observational validation.
