# IHD-WEB-025 — Covariance transport and moving accessibility

**Information Horizon Dynamics · 11 December 2026, Pacific**

## Result

The missing transport step can be written explicitly for the recovered conditional quadratic dynamics. The complete normal and pair covariances determine an antisymmetric **action current**. A specified allocation of interaction energy also gives an antisymmetric **canonical energy current**. Neither current is supplied by the geometric accessibility fraction alone.

For the homogeneous diagonal action, both inter-mode currents vanish identically. Expansion nevertheless changes the accessible energy share through changing mode energies, squeezing, and motion of the accessibility boundary. The running spectral minimum changes direction at **z = 0.86872** on the retained background. A finite internal-label state probe changes its accessible energy share from **0.0360962 to 0.1593643**, from z = 3 to 0, with **zero inter-mode transfer** throughout. These numbers are diagnostic spectral shares, not cosmological density fractions.

This closes the transport identity under its stated action and state assumptions. It does not supply a native interaction, select the physical information state, or establish a universal 2/3 abundance.

## 1. Inherited definitions and scope

The source remains the upstream NETP of Rev15.4, as recovered in MEM-005 and WEB-024. We extend the WEB-017/018 covariance equations and retain the active running-scale background without recalibration. Expansion is treated before shear. Rev16.3 has not been incorporated.

The conditional MEM canonical action is

\[
S_Q=\frac12\int dt\,\mathcal L
\left[(\mathcal DQ)^T(\mathcal DQ)-Q^TF(a,H,\xi)Q\right],
\quad \mathcal D=\mathcal L^{-1}\partial_t,
\quad H=\mathcal D\ln a.
\]

Here \(\mathcal L\) denotes the lapse, \(P=\mathcal DQ\), and \(V=V_ca^3\). There is **no a³ factor in this canonical kinetic term**. The different local-field completion examined in WEB-023 must not be substituted silently. Independent real canonical modes are counted once.

The numerical continuation uses \(\hbar=c=H_0=V_c=1\),

\[
F_q=(q/a)^2+\frac{W(H)}{(q/a)^2},\quad
W(H)=4\alpha H^2+4H^4,
\quad \alpha=0.7057919938836978.
\]

This is the running-scale parameter identification already used in WEB-022/024; it is not the independent parameter example in the original MEM-005 benchmark. The inherited background has \(\Omega_{m0}=0.307546469\), \(\Omega_{r0}=0.00009\), and \(L=73.947406464\). The covariance probes evolve on this prescribed background; their stress is not substituted into a newly solved Friedmann equation.

The continuum diagnostic below uses a declared finite **internal-label** measure \(d\ln q\). It is not identified with a physical three-dimensional mode density. No absolute mass density, vacuum renormalization, or cluster amplitude is inferred from its normalization.

## 2. Evolve the full covariance, retaining the pair channel

In a fixed mode basis write \(F=\Omega^2+\delta F\), with positive diagonal \(\Omega=\operatorname{diag}(\omega_i)\) and real symmetric \(\delta F\). Define

\[
\hat a=\frac{\Omega^{1/2}Q+i\Omega^{-1/2}P}{\sqrt{2\hbar}},
\quad
\mathsf N_{ij}=\tfrac12\langle \hat a_i\hat a_j^\dagger+\hat a_j^\dagger\hat a_i\rangle,
\quad
\mathsf M_{ij}=\langle\hat a_i\hat a_j\rangle.
\]

\(\mathsf N\) is Hermitian, \(\mathsf M\) is symmetric. For a quantum oscillator \(\nu_i=\mathsf N_{ii}=n_i+1/2\); in the coarse classical description these are covariance weights. They are not, by definition, a census of particles appearing and disappearing.

Using \(\dot Q=P\), \(\dot P=-FQ\), including the derivative of the frequency-dependent definition of \(\hat a\), gives

\[
B=\frac12\Omega^{-1/2}\delta F\Omega^{-1/2},\qquad
h=\Omega+B,\qquad
\Gamma=\tfrac12\Omega^{-1}\dot\Omega,\qquad
\lambda=\Gamma-iB,
\]

\[
\boxed{\dot{\hat a}=-ih\hat a+\lambda\hat a^\dagger.}
\]

The resulting closed second-moment equations are

\[
\boxed{\dot{\mathsf N}=-i[h,\mathsf N]
+\lambda\mathsf M^\dagger+\mathsf M\lambda^\dagger,}
\]

\[
\boxed{\dot{\mathsf M}=-i(h\mathsf M+\mathsf M h^T)
+\lambda\mathsf N^T+\mathsf N\lambda^T.}
\]

The two half-identity commutator terms cancel in the second equation because \(\lambda=\lambda^T\). These equations are exact for second moments of this quadratic Hamiltonian, not a Gaussian factorization approximation. Gaussian initial states make the covariance a complete state description [1]. The changing-frequency pair term is the familiar oscillator Bogoliubov mechanism [2]; its value here follows from the declared IHD dispersion, not from an added source term.

The recovered real covariance \(\Sigma=\begin{pmatrix}X&C\\C^T&Z\end{pmatrix}\) supplies an independent representation:

\[
\mathsf N=\frac1{2\hbar}\left[
\sqrt\Omega X\sqrt\Omega+\Omega^{-1/2}Z\Omega^{-1/2}
+i(\Omega^{-1/2}C^T\sqrt\Omega-\sqrt\Omega C\Omega^{-1/2})\right],
\]

\[
\mathsf M=\frac1{2\hbar}\left[
\sqrt\Omega X\sqrt\Omega-\Omega^{-1/2}Z\Omega^{-1/2}
+i(\sqrt\Omega C\Omega^{-1/2}+\Omega^{-1/2}C^T\sqrt\Omega)\right].
\]

WEB-018 already established this dictionary. The new step is its explicit evolving closure and transport decomposition. An energy-only trace discards the phase correlations needed for the current.

## 3. Action redistribution and energy redistribution

The diagonal normal covariance obeys

\[
\boxed{\dot\nu_i=\sum_j I_{i\leftarrow j}+S_i,\quad
I_{i\leftarrow j}=2\operatorname{Im}(h_{ij}\mathsf N_{ji}),\quad
S_i=2\operatorname{Re}\sum_j\lambda_{ij}\mathsf M_{ij}^*.}
\]

Hermiticity gives \(I_{i\leftarrow j}=-I_{j\leftarrow i}\). The current redistributes action; \(S_i\) is the pair/squeezing contribution and need not sum to zero. In the uncoupled homogeneous case,

\[
\boxed{I_{i\leftarrow j}=0,\qquad
\dot\nu_i=\frac{\dot\omega_i}{\omega_i}\operatorname{Re}\mathsf M_{ii}.}
\]

Thus a changing instantaneous action weight does not by itself demonstrate transfer from another mode.

Multiplying \(I_{i\leftarrow j}\) by \(E_i=\hbar\omega_i\) does not generally produce an antisymmetric energy current. The full energy is

\[
\boxed{\mathcal E_{\rm full}
=\hbar\operatorname{Tr}(\Omega\mathsf N)
+\hbar\operatorname{Tr}\!\left[B\operatorname{Re}(\mathsf N+\mathsf M)\right]
=\tfrac12\operatorname{Tr}(Z+FX).}
\]

The second term is the interaction contribution. \(\Gamma\) changes the basis definition; it is not an extra interaction energy to add to this expression.

There is also a direct canonical energy-current formula. Allocate half of each pair interaction to each participating mode:

\[
e_i=\frac12Z_{ii}+\frac12\sum_jF_{ij}X_{ij},\qquad
\sum_i e_i=\mathcal E_{\rm full}.
\]

Differentiation using \(\dot X=C+C^T\) and \(\dot Z=-FC-C^TF\) gives

\[
\boxed{\dot e_i=\frac12\sum_j\dot F_{ij}X_{ij}
+\sum_jJ^E_{i\leftarrow j},\qquad
J^E_{i\leftarrow j}=\frac12F_{ij}(C_{ij}-C_{ji}).}
\]

\(J^E_{i\leftarrow j}=-J^E_{j\leftarrow i}\), so

\[
\boxed{\dot{\mathcal E}_{\rm full}=\tfrac12\operatorname{Tr}(\dot F X).}
\]

This energy allocation is an explicit mode-space convention, not a unique local gravitational energy tensor. It nevertheless supplies an exact conserved transfer budget for the specified Hamiltonian. In particular, no current exists between uncoupled diagonal modes even if their individual frequencies change.

For a frozen stationary state with \(\mathsf M_0=0\) and diagonal \(\mathsf N_0\), an off-diagonal metric vertex first produces coherence. The diagonal normal-channel transfer is then second order in a weak perturbation. The half-quantum identity contributes no normal-channel commutator, consistent with WEB-018; the pair and metric-contact responses remain separate.

Linear metric stress can already respond through off-diagonal covariance, pairs and explicit metric terms. A vanishing diagonal transfer current does not imply a vanishing linear gravitational response. It constrains this proposed redistribution mechanism; it is not by itself a no-lensing result.

## 4. The weighted accessibility covariance now has a dynamical budget

Let \(E=\hbar\Omega\), and let \(\Pi\) be the background spectral projector, diagonal in the same fixed labels. With \(\mathcal E_0=\operatorname{Tr}(E\mathsf N)\),

\[
r_E=\frac{\operatorname{Tr}(E\Pi\mathsf N)}{\mathcal E_0},\qquad
f_N=\frac{\operatorname{Tr}(\Pi\mathsf N)}{\operatorname{Tr}\mathsf N},
\]

\[
\boxed{r_E=f_N+
\frac{\operatorname{Cov}_{\mathsf N}(E,\Pi)}{\langle E\rangle_{\mathsf N}}.}
\]

Its exact derivative is

\[
\boxed{\dot r_E=\frac1{\mathcal E_0}\left[
\sum_iE_i\dot\Pi_i\nu_i
+\sum_i(\Pi_i-r_E)\dot E_i\nu_i
+\sum_iE_i(\Pi_i-r_E)\sum_jI_{i\leftarrow j}
+\sum_iE_i(\Pi_i-r_E)S_i
\right].}
\]

The four terms are gate motion, changing mode energy, action redistribution, and the pair channel. A hard gate is interpreted through its boundary term in a continuum, or as jumps at mode crossings in a genuinely discrete system. With coupling present, this is the share of the **background spectral energy**; the allocation of interaction energy must be declared before calling it a share of the full energy.

The equation is a transport law, not a scalar closure in \(r_E\) alone. It needs the full covariance or an independently justified reduction of it.

## 5. A moving spectral coordinate carries a coordinate flux

Write \(N=\ln a\), \(x=\ln q\), and

\[
u=x-s(N),\quad s=\ln q_*,\quad
q_*=a\sqrt{H E_*},\quad E_*=2\sqrt{\alpha+H^2}.
\]

As in WEB-024, the retained accessibility band is \(|u|\le b\), with

\[
b=\tfrac12\operatorname{atanh}\Delta,\quad
\Delta^2=\frac\alpha{\alpha+H^2},\quad
b'=\frac12\Delta\epsilon_H,
\]

\[
\boxed{s'=1-\frac{\epsilon_H}{2}
\left(1+\frac{H^2}{\alpha+H^2}\right).}
\]

Primes denote \(d/dN\). The same retained-band/running-scale threshold convention as WEB-024 is used; this does not establish the physical identity of an internal label with spatial momentum.

If the energy per fixed log-label interval obeys

\[
\partial_N\mathcal W+\partial_x\mathcal J_x=\mathcal S,
\]

then \(\mathcal U(u,N)=\mathcal W(u+s(N),N)\) obeys

\[
\boxed{\partial_N\mathcal U+\partial_u\mathcal J_u=\mathcal S,
\qquad\mathcal J_u=\mathcal J_x-s'\mathcal U.}
\]

Consequently, \(\mathcal J_u=0\) and \(\mathcal J_x=0\) are different conditions when \(s'\ne0\). A stationary profile in moving u is not automatically a solution of the fixed-mode dynamics. WEB-024's profiles were non-uniqueness controls; this calculation does not retrospectively turn them into generated physical states.

For a fixed total x-support with zero endpoint transfer, and a gate strictly inside it,

\[
\begin{aligned}
\mathcal E_0 r_E'={}&\mathcal J_x(x_-)-\mathcal J_x(x_+)
+s'[\mathcal W(x_+)-\mathcal W(x_-)]\\
&+b'[\mathcal W(x_+)+\mathcal W(x_-)]
+\int_{x_-}^{x_+}\mathcal S\,dx
-r_E\int\mathcal S\,dx,
\quad x_\pm=s\pm b.
\end{aligned}
\]

In diagonal evolution \(\mathcal J_x=0\), while
\(\mathcal S=E'\nu+E\nu'\). If all energies are instead expressed per proper volume, the common \(-3\mathcal W\) dilution term cancels from this fraction equation.

On the retained background today:

| Quantity | Value per ln a |
|---|---:|
| Centre motion, s′ | 0.6321848222 |
| Half-width growth, b′ | 0.1491545955 |
| Lower-edge motion, s′ − b′ | 0.4830302267 |
| Upper-edge motion, s′ + b′ | 0.7813394177 |

At z = 3, s′ = −0.4248495108. The centre turns at a = 0.5351251418, or z = 0.8687217658. This is a property of the specified running background and coordinate map, not an observed event or a new abundance measurement.

## 6. Preserve decoherence without inventing an energy source

For the independent number-dephasing control

\[
\mathcal D\rho=-\frac12\sum_i\kappa_i[n_i,[n_i,\rho]],
\]

the additional covariance terms are

\[
(\dot{\mathsf N}_{ij})_{\rm deph}=
\begin{cases}0&i=j,\\-\tfrac12(\kappa_i+\kappa_j)\mathsf N_{ij}&i\ne j,\end{cases}
\]

\[
(\dot{\mathsf M}_{ij})_{\rm deph}
=-\left[\tfrac12(\kappa_i+\kappa_j)+\kappa_i\delta_{ij}\right]\mathsf M_{ij}.
\]

For an uncoupled Hamiltonian its instantaneous canonical energy moment vanishes. It can damp coherence and modify later squeezing, but it is not an independently supplied pumping law. With off-diagonal coupling, dephasing can change interaction energy and its environment must be included in the exchange budget.

The archived IHD example remains \(\gamma=29/(50\ln24)\), giving \(C_\gamma=0.7764671\), \(F_C=0.00801891\), \(f_1=0.00230852\), and \(g=0.98967257\) over z = 3 to 0. These retain their geometric/history interpretation. No identification \(\kappa_i=\gamma H\), or conversion of those fractions to mass fractions, is made.

## 7. Couple to metric stress with the same energy prescription

Variation of the conditional homogeneous action gives the matrix extension of the inherited MEM stress:

\[
\boxed{\rho_Q=\frac1{2V}\operatorname{Tr}[Z+(F-HF_H)X],}
\]

\[
\boxed{p_Q=\frac1{6V}\left[-\operatorname{Tr}(aF_aX)
+\frac d{dt}\operatorname{Tr}(F_HX)\right].}
\]

For an explicitly prescribed external coupling \(\xi(t)\),

\[
\boxed{\dot\rho_Q+3H(\rho_Q+p_Q)
=\frac{\dot\xi}{2V}\operatorname{Tr}(F_\xi X).}
\]

Setting \(\xi\) constant recovers homogeneous conservation. A dynamical driver would carry the compensating exchange. The term \(-H\operatorname{Tr}(F_HX)/(2V)\) is why the positive spectral energy share cannot simply be relabeled gravitational mass.

For connection to WEB-018, a pure stiffness metric vertex has
\(V_{ij}=\hbar\delta F_{ij}/(2\sqrt{\omega_i\omega_j})\).
In its conditional spatial realization the expansion part, at fixed Laplacian, is

\[
\delta F_{ij}=\frac{W_H}{\sqrt{u_i u_j}}\,\delta H_{ij},
\quad u_i=(q_i/a)^2,\quad W_H=8\alpha H+16H^3.
\]

The derivative of the running E_* is included. This is one stiffness contribution, not the complete finite-k lapse, shift and constrained spatial action.

The numerical matrix test uses \(\delta H_{ij}=H\xi R_{ij}\), with R₁₂ = 1, R₂₃ = 0.7, symmetric R and zero other entries, and
\(\xi(N)=0.004\exp[-((N+0.65)/0.22)^2]\).
It is an externally prescribed expansion-vertex probe. Its amplitude is not fitted to a cosmic fraction. Its full conditional Hamiltonian, interaction energy and exchange are tested together; the result does not establish a self-generated spatial perturbation.

## 8. Executed checks and numerical results

The package contains an executed Python notebook, source, numerical tables, individual plots, inherited modules with hashes, and a manifest. No Mathematica run or new run of the historical audit suite is claimed.

| Check | Result |
|---|---:|
| Independent real canonical propagator vs complex normal/pair evolution | maximum absolute difference 2.30 × 10⁻¹⁴ |
| Symplectic preservation | 8.88 × 10⁻¹⁶ |
| Canonical energy dictionary including interaction | 4.23 × 10⁻¹⁵ |
| Per-mode energy-current balance, independent time differences | 5.04 × 10⁻¹¹ absolute |
| Metric continuity including external exchange, independent time differences | 3.52 × 10⁻¹¹ scaled residual |
| Moving accessibility share derivative, independent integrations | 5.67 × 10⁻¹³ absolute |
| 48 vs 96 quadrature nodes per interval | 1.53 × 10⁻¹⁶ maximum share/budget difference |

Six symbolic identities also pass. The three-mode probe has positive stiffness throughout and a positive minimum eigenvalue of \(\Sigma+i\hbar J/2\), approximately 0.01693. The dephasing equations are checked against a finite Fock density matrix rather than against a duplicate covariance implementation. Background ancestry checks and the archived decoherence partition pass without recalibration.

The diagonal probe uses x ∈ [s(initial) − 1.5, s(initial) + 1.5], a fixed support of width 3. This is much narrower than the native logarithmic support L; it is chosen to test the transport identities, not to estimate the full NETP. Starting with \(\nu(x)=1\), \(\mathsf M=0\), it gives:

| Quantity | z = 3 | z = 0 |
|---|---:|---:|
| Accessible spectral energy share r_E | 0.03609624 | 0.15936429 |
| Accessible variance share f_N | 0.06163702 | 0.25848636 |
| Covariance correction r_E − f_N | −0.02554078 | −0.09912207 |
| Inter-mode current | 0 | 0 |

Today its derivative decomposes as

\[
r_E'=\underbrace{-0.01224335}_{\rm centre\ motion}
+\underbrace{0.06885710}_{\rm widening}
+\underbrace{0.00020885}_{\rm frequency\ work}
\underbrace{-0.00063683}_{\rm squeezing}
=0.05618576.
\]

A second initial state, \(\nu(x)=1+0.4\tanh[x-s(initial)]\), is positive and quantum-compatible. Odd symmetry makes its initial total action, total energy, accessible action, and accessible energy equal to those of the first state. Nevertheless their initial share derivatives are **0.05201122 and 0.04213778**. Equal initial NETP and accessibility moments do not determine their subsequent evolution. The detailed state still matters. These two states are controls, not proposed physical spectra.

## 9. Framework disposition

| Item | Disposition after WEB-025 |
|---|---|
| Normal and pair covariance evolution | Derived for the inherited conditional quadratic action; independently verified |
| Action and canonical energy transfer | Explicit currents and source terms; interaction allocation declared |
| Weighted accessibility covariance | Exact dynamical budget; no closure from one scalar fraction alone |
| Expansion and moving spectral minimum | Running-scale derivative and gate flux retained |
| Decoherence fraction | Preserved; no unsupported energy-pump identification |
| Metric stress | Conserved/exchanging homogeneous matrix extension verified |
| Physical state and mode-density selection | Open; neither a fitted spectrum nor a pump has been supplied |
| Finite-k gravitational response and lensing | Remains gated by the native spatial action and source normalization |
| 2/3 abundance claim | Not established by this transport law or by the geometric partition |

The remaining input is now precise: a justified interaction/state-selection law must generate the required covariance and current, and its metric variation must supply the clustered source. The current itself is no longer an unspecified phenomenological placeholder. A coupling that is only prescribed as a probe cannot serve as its own physical explanation.

## Sources

Inherited research inputs, bundled in this package: IHD-WEB-017, IHD-WEB-018, IHD-MEM-005, and IHD-WEB-024. The copied numerical modules and inputs are recorded in `vendor_provenance.json`.

1. C. Weedbrook et al., *Gaussian Quantum Information*, Reviews of Modern Physics 84, 621 (2012), [arXiv:1110.3234](https://arxiv.org/abs/1110.3234). Background for canonical covariance and symplectic evolution, not evidence for the IHD normalization.
2. K. Rajeev, S. Chakraborty and T. Padmanabhan, *Inverting a normal harmonic oscillator: Physical interpretation and applications*, General Relativity and Gravitation 50, 116 (2018), [arXiv:1712.06617](https://arxiv.org/abs/1712.06617), particularly the time-dependent oscillator/Bogoliubov discussion. Background for basis-dependent instantaneous occupation and energy accounting.
