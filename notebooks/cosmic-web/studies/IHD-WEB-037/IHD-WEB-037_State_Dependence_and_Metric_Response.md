# IHD-WEB-037 — State dependence and metric response

Information Horizon Dynamics · 17 December 2026, Pacific · Continuation of WEB-036

**Result.** The response to geometry depends on how the coarse state is allowed to change. For the common spectral scaling already declared in WEB-036, isolated adiabatic populations and a re-equilibrated Gibbs state give different static lapse responses:

$$
\boxed{R_{NN}^{\rm eq}(0)-R_{NN}^{\rm iso}(0)
=\mathfrak n_*T C_V(1-2a)^2
=\mathfrak n_*\beta C_{NN}^{(0)},\qquad a=s_X(1).}
$$

The extra term is the conserved source covariance retained in WEB-031. It is absent from the isolated retarded response even when the initial state is thermal. A stationary thermal metric calculation must use the free energy and the local temperature's lapse dependence. It cannot obtain stress by substituting the temperature-dependent mean energy into the ground-state action.

This identifies what state redistribution contributes for specified protocols. It does not select IHD's actual state, metric coupling, physical mode density or population-relaxation rate. The thermal branch below is a controlled comparison; the inherited non-KMS WEB-028 state is not reset to Gibbs.

## 1. Conventions and the inherited model

Retain signature $(-+++)$ and

$$
X=-g^{\mu\nu}\partial_\mu\tau\partial_\nu\tau,\qquad X_{\rm ref}=1.
$$

There is no factor of one half. In the homogeneous clock gauge $\tau=t$, $X=N^{-2}$, where $N>0$ is the lapse. The proper-volume multiplicity $\mathfrak n_*$ is held fixed as a conditional matching assumption. It is not a derived IHD mode count; WEB-036's conserved-count alternative remains distinct.

Use the finite, zero-mean Gaussian Hamiltonian from WEB-033:

$$
H=\frac12z^TGz,\quad z=(q,p)^T,\quad
G=\begin{pmatrix}\mathsf K&0\\0&\mathbf1\end{pmatrix},
$$
$$
\mathsf K=
\begin{pmatrix}
\Omega^2+\sum_jg_j^2/\omega_j^2&-g_j\\
-g_i&\delta_{ij}\omega_j^2
\end{pmatrix}.
$$

The counterterm is included throughout. The physical common scaling is

$$
\Omega,\omega_j\longmapsto s(X)(\Omega_0,\omega_{j0}),
\qquad g_j\longmapsto s(X)^2g_{j0},
\qquad \mathsf K(X)=s(X)^2\mathsf K_0.
$$

Set $s(1)=1$, $a=s_X(1)$ and $b=s_{XX}(1)$. These derivatives are not the cosmological scale factor or a temperature. Changing a logarithmic frequency coordinate does not generate them.

Analytical thermal formulas use $k_B=1$, with temperature measured in energy units and entropy in nats. The numerical controls also set $\hbar=\Omega_0=1$. Thus $F,E,TC_V$ are per-system energies, $\mathfrak n_*$ has inverse-volume units, and $R_{NN}$ is an energy density for a dimensionless lapse. Physical temperature can be restored using $\operatorname{Var}H=k_BT^2C_V$ and $\beta=1/(k_BT)$.

For the complete coupled spectrum $\{\omega_r\}$,

$$
F(T)=\sum_r\left[\frac{\hbar\omega_r}{2}
+T\ln(1-e^{-\hbar\omega_r/T})\right],\quad
E=F+TS,\quad S=-F_T,\quad C_V=E_T.
$$

The coupling-induced reference difference is

$$
F_\Delta=F_{\rm total}-F_B-F_S^{(0)},
$$

and likewise for $E,S,C_V$. It differs from the bath excess $F_{\rm total}-F_B$, which retains the bare system. Reference-sector stress must be restored or counted elsewhere once in a total gravitational source.

## 2. A state derivative is part of the calculation

For an arbitrary source-dependent state,

$$
\partial_X\langle H\rangle
=\operatorname{Tr}(\rho H_X)+\operatorname{Tr}(H\rho_X).
$$

The second term cannot be inferred from the spectrum alone. Under isolated adiabatic evolution, the populations in the transported eigenbasis remain fixed. They need not be thermal. Every level scales by $s$, giving

$$
E_{\rm ad}(X)=s(X)E_0,\qquad
\partial_XE_{\rm ad}|_1=aE_0,\qquad
\partial_X^2E_{\rm ad}|_1=bE_0.
$$

Holding the covariance fixed in the original coordinates is not this adiabatic prescription. Under adiabatic common scaling, the normal-mode coordinate and momentum variances scale inversely: $\Sigma_{qq}\propto s^{-1}$ and $\Sigma_{pp}\propto s$. The contact alone is $(a^2+b)E_0$; the isolated static susceptibility cancels $a^2E_0$, as in WEB-036.

If the system instead re-equilibrates at fixed proper temperature, the mechanical potential is the free energy:

$$
F(T,s)=sF_0(T/s),\qquad
F_X|_T=\langle H_X\rangle,
$$
$$
\boxed{F_X|_{1,T}=aE,\qquad
F_{XX}|_{1,T}=bE-a^2TC_V.}
$$

The last term measures population redistribution. A mean-energy derivative along that same thermal path also includes heat exchange and is not the same mechanical source.

## 3. The lapse also changes the equilibrium temperature

For a stationary equilibrium ensemble at fixed coordinate temperature $T_0$, the local proper temperature is $T_{\rm loc}=T_0/N$. The stationary thermal generating-functional construction and its local temperature are described in [E1, equations (1.1)–(1.5)]. Here this is an auxiliary stationary source experiment, not an assumption of global equilibrium during cosmological expansion.

In the chosen clock gauge,

$$
T_{\rm loc}=T_0\sqrt X.
$$

At fixed proper multiplicity, the restricted hydrostatic free-energy function is

$$
U_{\rm hs}(X)=\mathfrak n_*F(T_0\sqrt X,s(X))
=\mathfrak n_*s(X)F_0\!\left(\frac{T_0\sqrt X}{s(X)}\right).
$$

Write $F,E,S,C_V,T$ for the baseline values at $X=1$. Differentiating both the physical spectrum and the local temperature gives

$$
\boxed{\frac{U_X}{\mathfrak n_*}=aE-\frac12TS,}
$$
$$
\boxed{\frac{U_{XX}}{\mathfrak n_*}
=bE-TC_V\left(a-\frac12\right)^2+\frac14TS.}
$$

For this restricted fixed-density functional, WEB-036's source identity then gives

$$
\rho_{\rm hs}=\mathfrak n_*(1-2a)E,\qquad
p_{\rm hs}=-\mathfrak n_*F.
$$

Its formal local derivatives are

$$
\mathcal K_{\rm hs}=\mathfrak n_*(-aE+TS/2),
$$
$$
\mathcal C_{2,\rm hs}
=\mathfrak n_*\left[-bE+TC_V(a-\tfrac12)^2-TS/4\right],
$$
$$
\boxed{\mathcal A_{\rm hs}
=\mathfrak n_*\left[-(a+2b)E+2TC_V(a-\tfrac12)^2\right].}
$$

The explicit entropy terms cancel in $\mathcal A=-U_X-2U_{XX}$. The zero-temperature expressions reduce to WEB-036.

**Scope of these coefficients.** A hydrostatic generating function describes stationary responses. Its Hessian is not automatically a real-time clock kinetic coefficient or a spatial compression law. Promoting this restricted function to a standalone instantaneous $P(X)$ model requires a physical preparation/exchange prescription, a controlled local limit and treatment of the thermal variables. A stationary Gibbs comparison alone does not justify that promotion.

## 4. Recover the conserved covariance from the lapse response

The coordinate Hamiltonian is $H_N=N H(N^{-2})$. Its eigenenergies scale by

$$
r(N)=N s(N^{-2}),\quad
r'(1)=1-2a,\quad r''(1)=2a+4b.
$$

The coordinate free energy is

$$
F_{\rm coord}(N)=r(N)F_0(T_0/r(N)).
$$

At $r=1$, $\partial_rF_{\rm coord}=E$ and $\partial_r^2F_{\rm coord}=-TC_V$. Define the response with the action-source sign used in WEB-036:

$$
R_{NN}=-\mathfrak n_*\partial_N^2F_{\rm coord}|_1.
$$

For the fixed-population static limit, replace the thermal free energy by the transported average coordinate energy $r(N)E$ in this second derivative. Therefore

$$
R_{NN}^{\rm iso}(0)=-2\mathfrak n_*(a+2b)E,
$$
$$
\boxed{R_{NN}^{\rm eq}(0)
=-2\mathfrak n_*(a+2b)E
+\mathfrak n_*TC_V(1-2a)^2.}
$$

The full first lapse vertex is $B_N=H-2H_X$; the second contact is $2H_X+4H_{XX}$. In the normal-energy basis the diagonal part of $B_N$ is $(1-2a)H_0$. Its conserved connected covariance is consequently

$$
C_{NN}^{(0)}=(1-2a)^2\operatorname{Var}(H_0),
\qquad \operatorname{Var}(H_0)=T^2C_V.
$$

Thus $R_{NN}^{\rm eq}-R_{NN}^{\rm iso}=\mathfrak n_*\beta C_{NN}^{(0)}$. This is WEB-031's stationary-weight correction in the metric channel, including the explicit lapse contacts. The complete Gibbs system has nonnegative $C_{NN}^{(0)}$. A reference difference of such covariances is signed; it is not itself necessarily the covariance of a separate positive state.

The exact law $s(X)=\sqrt X$ is a useful diagnostic. Then $r(N)=1$ for every positive lapse, so the coordinate free energy is lapse independent at every temperature:

$$
\rho_{\rm hs}=0,\qquad R_{NN}^{\rm eq}=R_{NN}^{\rm iso}=0.
$$

Thermal population selection does not restore a positive density for this particular clock-locked coupling. This statement is about the declared completion, not a no-go theorem for all IHD metric couplings.

## 5. Keep the full covariance for states that are not Gibbs

The inherited WEB-028 reference has mode-dependent effective inverse temperatures. Neither a single-temperature FDT formula nor the preceding Gibbs free energy is imposed on it.

For a zero-mean Gaussian state of the finite Hamiltonian, the full symmetric covariance obeys

$$
\dot\Sigma=A\Sigma+\Sigma A^T,\qquad A=JG.
$$

A time-dependent source perturbation gives

$$
\delta\dot\Sigma=A_0\delta\Sigma+\delta\Sigma A_0^T
+\delta A\,\Sigma_0+\Sigma_0\delta A^T,
$$
$$
\delta\langle H_X\rangle
=\frac12\operatorname{Tr}(G_{XX}\Sigma_0)\delta X
+\frac12\operatorname{Tr}(G_X\delta\Sigma).
$$

Here $\Sigma_0$ may itself evolve. The controls prepare a fixed initial state, so $\delta\Sigma(t_0)=0$. A source-dependent preparation would add its own initial covariance response.

All $qq$, $pp$ and $qp$ blocks are retained. The output includes the complete symmetric normal and pair matrices $L\Sigma L^\dagger$ and $L\Sigma L^T$, with real and imaginary parts. The symmetric normal matrix includes half-quanta; it is not the normally ordered occupation matrix. No diagonal-state approximation is imposed on the transported covariance.

The executed finite controls use $(\Omega,\omega_B,g)=(1,2,3)$, $a=-0.1$, $b=-0.02$, and three explicit preparations:

| Preparation | Specification | Role |
|---|---|---|
| Initially thermal | $T=0.7$, then isolated | Gibbs preparation without re-equilibration |
| Stationary, non-KMS | Normal symmetric weights $\nu=(0.9,1.2)$ | Synthetic nonthermal control, not a substitution for WEB-028 |
| Squeezed, nonstationary | Thermal covariance with normal squeezes $(0.18,-0.12)$ | Full phase-sensitive state response |

A direct linearized covariance ODE is compared with independently propagated exact positive and negative finite source steps. For either stationary preparation the closed result is

$$
\partial_X\langle H_X(t)\rangle
=bE+a^2\sum_r E_r\cos(2\omega_rt).
$$

The oscillatory terms retain the pair frequencies; their low-frequency static limit agrees with the fixed-population curvature. In a finite closed system the oscillations need not decay. The growing envelope of the squeezed state's *derivative* records phase sensitivity to a small frequency change over time; it does not demonstrate exponential growth or an instability of its bounded exact covariance.

![Full covariance response and independent finite-step controls](02_full_covariance_response.png)

## 6. Dephasing does not by itself supply population redistribution

Pure dephasing in the energy basis has the form

$$
\rho_{mn}(t)=e^{-\kappa(E_m-E_n)^2t}\rho_{mn}(0).
$$

Every diagonal population, and hence the mean energy and its variance, is unchanged. The finite-state control reduces the off-diagonal norm from $0.8514693183$ to $0.0877074193$ while leaving the energy variance $1.14$ unchanged. This is a dephasing example, not a statement that every decoherence mechanism lacks relaxation.

If a separate population-relaxation channel is supplied, a one-rate Markov model would read

$$
\delta\dot n=-\Gamma_{\rm rel}(\delta n-\delta n_{\rm eq}).
$$

With perturbations proportional to $e^{-i\omega t}$,

$$
\delta n(\omega)=
\frac{\Gamma_{\rm rel}}{\Gamma_{\rm rel}-i\omega}\delta n_{\rm eq}(\omega).
$$

Its conditional low-probe-frequency contribution would interpolate between the two responses:

$$
R_{NN}(\omega)=R_{NN}^{\rm iso}(\omega)
+\mathfrak n_*\beta C_{NN}^{(0)}
\frac{\Gamma_{\rm rel}}{\Gamma_{\rm rel}-i\omega}.
$$

This formula describes the added diagonal population channel only. It neither replaces the pair-pole response nor specifies the required exchange partner, noise or more general memory kernel. The limits $\omega\to0$ and $\Gamma_{\rm rel}\to0$ do not commute. A multi-mode or non-Markovian state need not have a single relaxation rate.

WEB-034's gapped linear bath does not already select the undamped bound-sector populations. No value of $\Gamma_{\rm rel}$ is inferred from the bath strength $\gamma_B$, geometric $3H$, or an inherited decoherence fraction. Relating any of those to population transport requires a concrete coarse redistribution law.

## 7. An excess is not automatically a separate positive fluid

The coupled control has normal frequencies $0.7756631643$ and $2.5784388020$. Its coupling-induced ground shift is $0.1770509831$ in scaled energy units. The excess heat capacity changes sign at

$$
T/(\hbar\Omega_0)=0.4274916528.
$$

The complete coupled Gibbs system has positive heat capacity. The sign change belongs to $C_\Delta=C_{\rm total}-C_B-C_S^{(0)}$.

For this counterterm-complete Hamiltonian, $\det\mathsf K=\Omega^2\prod_j\omega_j^2$. The leading classical logarithms cancel in the reference difference. Expanding each oscillator free energy at high temperature gives, for the one-bath-mode control,

$$
F_\Delta=\frac{\hbar^2g^2}{24\omega_B^2T}+O(T^{-3}),
$$
$$
E_\Delta=\frac{\hbar^2g^2}{12\omega_B^2T}+O(T^{-3}),\qquad
C_\Delta=-\frac{\hbar^2g^2}{12\omega_B^2T^2}+O(T^{-4}).
$$

With $\hbar=1$, $g=3$ and $\omega_B=2$, the coefficients are $0.09375$, $0.1875$ and $-0.1875$. At $T=20$, the computed products $TF_\Delta=0.0937260821$, $TE_\Delta=0.1874043442$ and $T^2C_\Delta=-0.1872131272$ approach those limits.

| Sector at $a=-0.1$, $b=-0.02$ | $T$ | $R_{NN}^{\rm iso}/\mathfrak n_*$ | $R_{NN}^{\rm eq}/\mathfrak n_*$ |
|---|---:|---:|---:|
| Complete system | 0.5 | 0.5321756241 | 1.2351873611 |
| Coupling-induced excess | 0.5 | 0.0579025623 | 0.0206470335 |
| Complete system | 2.0 | 1.2024988017 | 6.5588532693 |
| Coupling-induced excess | 2.0 | 0.0249735027 | -0.0909546051 |

These values have scaled energy units per multiplicity. No cosmological temperature or matter fraction is assigned.

![State-protocol dependence of the complete and excess responses](01_state_protocol_and_lapse_response.png)

A negative excess susceptibility or hydrostatic Hessian is not, by itself, a ghost of the full dynamical system. The reference sectors and their correlations must be included when assessing positivity and real-time stability. Conversely, promoting the excess alone to an independent positive thermal fluid would need justification that this calculation does not supply.

## 8. Executed verification

The notebook executes the Python cells in order in a local CPython namespace and captures their actual outputs. It records this method explicitly; a Jupyter kernel was not used.

| Check | Coverage | Largest absolute residual |
|---|---:|---:|
| Symbolic thermal, lapse and relaxation identities | 9 identities | exactly zero |
| Thermal derivatives and metric-source finite differences | 108 cases across six finite models | $2.85\times10^{-9}$ |
| Energy variance from full matrix covariance versus populations | 18 cases | $2.85\times10^{-14}$ |
| Exact square-root coupling and lapse independence | 54 cases | below $2\times10^{-11}$ |
| Linear covariance response versus exact finite steps | Three preparations, 161 times each | $2.02\times10^{-9}$ |
| Stationary closed form versus covariance ODE | Two preparations, 161 times each | $5.39\times10^{-10}$ |
| Symplectic propagation | All three trajectories | $1.12\times10^{-15}$ |

The full covariance energy variance is calculated independently as

$$
\operatorname{Var}(H)
=\tfrac12\operatorname{Tr}(G\Sigma G\Sigma)
+\tfrac{\hbar^2}{8}\operatorname{Tr}(GJGJ).
$$

The second term has the displayed plus sign; its trace is negative for an oscillator, ensuring zero ground-state energy variance. The random finite-model seed is 37017. Exact parameters and outputs are in the script and tables. These controls test the derivation and finite implementation, not observational agreement or continuum convergence.

## 9. Consequence for the next physical calculation

The missing state input is now more specific: IHD needs a coarse population/energy-exchange law, together with its initial full covariance, to decide which part of the stationary covariance participates at a given probing rate. That can be formulated at the coarse level without claiming a microscopic origin.

The next focused calculation is to derive or constrain that redistribution kernel from the inherited information/energy exchange law, preserve its conserved part, and test it against the bound-sector preparation. It must conserve the combined energy, supply consistent source noise and recover the isolated limit when exchange is absent.

The actual $s(X)$ or more general $G[g]$, physical mode measure, independent amplitude, finite-wave-number gravitational response and continuum PSD-8 remain open. No lensing map, clustered mass fraction or new cosmological fit follows from the present finite controls. The accepted expansion-only closure and earlier retired-branch decisions are unchanged.

## Sources and provenance

- [WEB-031](../IHD-WEB-031/IHD-WEB-031_Spectral_Normalization.md): stationary covariance, source-noise convention and the non-KMS qualification.
- [WEB-033](../IHD-WEB-033/IHD-WEB-033_Coarse_State_and_Metric_Energy.md): complete Gaussian bath, thermodynamic reference prescriptions and metric-source dictionary.
- [WEB-034](../IHD-WEB-034/README.md): bound modes, the gap and the distinction between geometric damping and bath relaxation.
- [WEB-035](../IHD-WEB-035/README.md): logarithmic representation and its invariant weights.
- [WEB-036](../IHD-WEB-036/IHD-WEB-036_Metric_Completion_and_Compression.md): declared metric completion, contacts and common physical scaling.
- **[E1]** N. Banerjee, J. Bhattacharya, S. Bhattacharyya, S. Jain, S. Minwalla and T. Sharma, *Constraints on Fluid Dynamics from Equilibrium Partition Functions*, JHEP 09 (2012) 046, [arXiv:1203.3544](https://arxiv.org/abs/1203.3544), [DOI](https://doi.org/10.1007/JHEP09(2012)046). Used for the stationary thermal generating-functional context and local temperature in equations (1.1)–(1.5), not as an IHD state-selection mechanism.

Repository base, input blob hashes, scope and execution environment are recorded in [provenance.json](provenance.json). This continuation was developed with OpenAI Codex assistance at the author's request. Mathematical controls and external context are distinguished from a physical identification of IHD's state.
