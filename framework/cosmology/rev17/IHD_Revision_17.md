---
title: "Information Horizon Dynamics"
subtitle: "Revision 17 - Coarse state, metric stress, and clustered response"
author: "Research framework of John Kyle Gregory"
date: "11 December 2026 (Pacific)"
---

# Revision statement

Revision 17 consolidates the recovered WEB-001 through WEB-030 sequence into a single working framework. It follows the development in the accompanying conversation: information first, a coarse description of fluctuations rather than an assumed particle population, geometric work before state inference, expansion before renewed shear work, and a common source for dynamics and lensing. It incorporates the corrected matrix state notation, negative background pressure, covariance weighting, energy-exchange accounting, metric contacts, and gravitational constraints.

The central advance is a precise separation of **background stress**, **expansion response**, and **compression response**. A background-compatible coarse action is available. Its expansion response can be represented by a full lapse-expansion matrix with a causal memory kernel. Once momentum and density are treated together, the expansion-trace operator contributes no independent clock-rest Poisson density. The remaining compression coefficient is isolated by WEB-030, which also proves that background and expansion matching alone cannot determine it.

This is a substantial theoretical and computational consolidation. It is not an empirical detection of an information-generated mass component, a completed replacement for dark matter, or a new determination of cosmological parameters. The finite counterexamples and failed trial-source tests are retained as results. A successful alternative must explain the relevant dynamical and lensing evidence quantitatively; the absence of an identified dark-matter particle is not itself a calculation of an alternative source.

**Source boundary.** All thirty main WEB reports, 001-030, are included in the accompanying archive. No separate WEB-000 was located. Revision 16.3 remains unprovided in the recovered material and has not been silently reconstructed. Revision 17 is the requested new synthesis, with reconciliation against 16.3 recorded as an open provenance task. Available earlier revisions and the current observable registry supply controlling corrections; this document does not pretend to have re-audited every earlier framework chapter.

**Status vocabulary.** “Derived” means established from the equations and assumptions stated here. “Conditional control” denotes a specified model or state used to test a mechanism. “Rejected identification” is a failed assignment within a stated class. “Open” marks an input or test not yet supplied. None of these labels is a claim of observational verification.

# 1. The retained information and expansion framework

## 1.1 Information is the source concept

The upstream source is the Norm Energy Trace Product (NETP):

$$
\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),
\qquad \widehat E_A=E_*\widehat A^{1/2},
\qquad \widehat N_I=\frac{1}{2\pi}\int d\omega\,\widehat S_I(\omega).
$$

The integral is a density-normalized covariance representation. It does not independently determine its amplitude. If $E_A$ has energy units, $N_I$ must carry the corresponding inverse-volume normalization for $\epsilon_I$ to be an energy density. A physical mode measure must be included once, either in that operator trace or in its explicit continuum representation.

The coarse fluctuations can have zero mean while their covariance and energy remain nonzero:

$$
\langle\eta_I\rangle=0,\qquad
\langle\eta_I^2\rangle\ne0,\qquad
\overline{\eta_I^2}\ne\bar\eta_I^{\,2}.
$$

Thus “population” is replaced by a declared covariance or mode-action weight unless an actual number-conservation law has been derived. Normalizing a density operator to trace one does not normalize the amount of information energy per physical volume. The total Gamma Energy Floor is unprojected; applying an accessibility projector to it and then applying the cosmological dressing again changes the retained prescription. [WEB-011, 017, 018, 024, 026]

## 1.2 Background, calibration, and the meaning of alpha

Let $\mathcal E=H/H_0$, $N=\ln a$, and $L_{\log}=73.947406464$. The retained flat background is

$$
\mathcal E^2=\Omega_{m0}a^{-3}+\Omega_{r0}a^{-4}+\alpha_I F_I,
$$
$$
F_I=1-\frac{\operatorname{artanh}\Delta+\Delta}{L_{\log}},
\qquad \Delta^2=\frac{\alpha_I}{\alpha_I+\mathcal E^2}.
$$

The active calibration and the archival Redshift SOP are deliberately separate:

| Quantity | Active background | Frozen historical SOP |
|---|---:|---:|
| $H_0$ in km s$^{-1}$ Mpc$^{-1}$ | 67.8134755 | 67.777941 |
| $\Omega_{m0}$ | 0.307546469 | 0.307511457 |
| $\Omega_{I0}$ | 0.692363531 | 0.692398543 |
| $\Omega_{r0}$ | 0.000090000 | 0.000090000 |

The active normalization solver gives $\alpha_I=0.7057919938836978$ at the stated log-band precision. These are inherited calibration inputs, not newly inferred numbers. The older SOP remains appropriate for reproducing the early WEB controls that used it. Revision 17 does not merge their last digits or retune either branch. [Rev. 10.2; WEB-021, 022]

Restoring SI units, with $\epsilon_I$ an energy density,

$$
\alpha_I=\frac{8\pi G\epsilon_I}{3c^2H_0^2}
=\left(\frac{H_\epsilon}{H_0}\right)^2,
\qquad H_\epsilon=\sqrt{\frac{8\pi G\epsilon_I}{3c^2}}.
$$

Therefore $\alpha_I$ is dimensionless. It must not be confused with the dimensionless conformal coupling of an earlier scalar-tensor control, a dimensionful field-source coupling, or an inverse-time decoherence rate. When a symbol alpha appears in a numerical dispersion with $H_0=1$, its dimensional factors have been scaled out; the physical expression must restore them.

For $M=\Omega_{m0}a^{-3}$ and $R=\Omega_{r0}a^{-4}$, the recovered derivative is

$$
\epsilon_H\equiv-\frac{H'}H
=\frac{3M+4R}{2\mathcal E^2-
\alpha_I\Delta(2-\Delta^2)/L_{\log}}.
$$

The dressed scale is

$$
E_*^2=4\hbar^2H_0^2(\alpha_I+\mathcal E^2),
\qquad (\ln E_*)'=-\epsilon_H(1-\Delta^2).
$$

The bare scale and dressed scale are not interchangeable. WEB-024's running-coordinate accessibility threshold is one, whereas the older bare-scale threshold uses a different normalization. The physical band, not an isolated copied threshold number, controls the comparison.

## 1.3 Negative pressure and the cosmological-constant question

For a separately conserved homogeneous component with $\rho_I=\epsilon_I F_I$ and constant $\epsilon_I$,

$$
p_I=-\epsilon_I\left(F_I+\frac{F_I'}3\right),
\qquad w_I=-1-\frac{F_I'}{3F_I}.
$$

Today the inherited calculation gives

$$
F_I=0.980973908744,\qquad F_I'=-0.00639899871928,
$$
$$
p_I/\epsilon_I=-0.978840909170,\qquad
w_I=-0.997825630678.
$$

Exactly constant $F_I$ gives $w_I=-1$. The active dressed background is close to, but not exactly, that limit. A term $-\rho_\Lambda$ in the covariant Lagrangian supplies $T_{\mu\nu}=-\rho_\Lambda g_{\mu\nu}$, explaining how negative isotropic stress can arise at the coarse level. A strictly constant cosmological constant has no independent clustered density degree of freedom. The state-dependent derivatives and response operators must supply any additional clustering. Adding the constant stress to an already counted background would double count it. [WEB-026, 027]

If the sector exchanges energy, the equation becomes $\dot\rho_I+3H(\rho_I+p_I)=\mathcal Q_I$. The inferred pressure then includes $\mathcal Q_I/(3H)$, and the partner stress and exchange must be specified. A rearranged subsystem continuity equation is not, by itself, a new stress tensor.

## 1.4 Decoherence and clocks remain separate from abundance

The recovered accessibility partition is

$$
f=\frac{\operatorname{artanh}\Delta}{L_{\log}},\quad
\mathcal C_\gamma=e^{-\int\gamma_I dN},\quad
f_C=f\mathcal C_\gamma,\quad f_1=f(1-\mathcal C_\gamma),\quad g=1-f.
$$

It obeys $f_C+f_1+g=1$, and

$$
f'=\frac{\Delta\epsilon_H}{L_{\log}},\qquad
f_1'=f\gamma_I\mathcal C_\gamma+f'(1-\mathcal C_\gamma).
$$

The second term cannot be dropped on an evolving background. The recovered macro control uses $\gamma_I=29/[50\ln24]=0.182501628658$; its one-e-fold loss is $1-e^{-\gamma_I}=0.166816713$, not the rate itself. Its band $24$ is not $e^{L_{\log}}$. This benchmark is not established as a universal rate at every redshift. A formula that becomes negative in the early universe cannot be called an irreversible loss rate without a different interpretation. [WEB-021, 022]

The internal mismatch field $\varphi$ is distinct from the metric potential $\Phi$. With $\chi_*=(\ln E_*)'$ and $\chi_M=(\ln M_Z)'$, its recovered e-fold equation is

$$
\varphi''+(3-\chi_*+\chi_M)\varphi'
+\frac{2E_*}{\hbar H M_Z}\sinh\varphi=0.
$$

Its proper-time friction divided by $H$ is $3+\epsilon_H-\chi_*+\chi_M$. Likewise, converting $M_2''+2\gamma M_2'+\Omega_2^2M_2=0$ to proper time introduces $H(2\gamma+\epsilon_H)$, not simply the rate $H\gamma$. These clock distinctions prevent expansion effects from being counted as an extra decoherence mechanism.

# 2. What a clustered response must explain

## 2.1 The deficit is an inverse target, not a source derivation

WEB-004 compared a baryonic source with the earlier pressureless reference source at equal contrast and common expansion. Under that benchmark,

$$
\mu_b\Omega_{b0}\simeq\Sigma_b\Omega_{b0}\simeq\Omega_{m0},
\qquad \frac{\Omega_{m0}}{\Omega_{b0}}\simeq6.36908.
$$

The corresponding additional laboratory-$G$ source is about $5.36908$ times the baryonic source. This benchmark used its stated BBN baryon input and frozen calibration. It is not a universal galaxy-by-galaxy enhancement, a measured IHD density, or the derivation of a missing particle mass. In the control's bare-Einstein normalization, the required extra ratio is instead $5.87860$ because the conversion to $G_{\rm lab}$ differs. The two numbers answer different normalization questions.

The static, positive-residue, universally coupled unscreened conformal control has

$$
\mu_{\rm stat}=\frac{1+2\alpha_{\rm conf}^2F(k,a)}{1+2\alpha_{\rm conf}^2},
\qquad 0\le F\le1,
\qquad \mu_{\rm stat}\le1.
$$

Its attraction is already included in laboratory calibration. Retuning its positive ranges or coupling cannot supply the target enhancement within those assumptions. Its direct conformal contribution also cancels from the fixed-source Weyl potential. This rules out that proposed identification, not every modified-gravity or information-response theory. [WEB-001, 003, 004, 015]

## 2.2 Why one-third and two-thirds are not established mass fractions

Let $\Pi$ be the accessible projector, commuting with the energy operator, and let $\sigma=\widehat N_I/\operatorname{Tr}\widehat N_I$. Define

$$
f_{\rm geom}=\frac{\operatorname{artanh}\Delta}{L_{\log}},\qquad
f_N=\operatorname{Tr}(\sigma\Pi),\qquad
r_E=\frac{\operatorname{Tr}(E_A\Pi\widehat N_I)}{\epsilon_I}.
$$

The exact bridge is the weighted covariance:

$$
\boxed{r_E=f_N+
\frac{\operatorname{Cov}_{\sigma}(E_A,\Pi)}{\langle E_A\rangle_\sigma}.}
$$

A geometric share, variance share, energy share, and cosmological density share have different denominators. A coefficient $2/3$ in a pressure or gradient formula does not identify any of those shares. Positive counterexamples in WEB-024 keep total energy and even accessible variance fixed while changing accessible energy.

The accessible interval selects lower-energy modes, so the positive unprojected trace gives $r_E\le f_N$, not generally $r_E\le f_{\rm geom}$. Today $f_{\rm geom}=0.01032743075$. An accessible energy share of one-third requires an inside/outside mean variance-density contrast of at least $47.9147521$; two-thirds requires at least $191.6590085$. Energy differences can make those lower bounds stronger. A state law must produce such weighting; the count alone does not.

The simple remaining-density assignment $\epsilon_I(1-F_I)$ was also tested. On the adopted background it is about $1.34\%$ of the critical density and, if separately conserved, requires $w=-1.1121$. It is not a cold matter component. These tests remove specific shortcuts while keeping the information-based clustered-response question open. [WEB-024]

## 2.3 Earlier dynamical candidates remain informative

The early WEB sequence established several boundaries that remain part of Revision 17:

| Tested mechanism | Result and retained interpretation |
|---|---|
| Conserved pressureless response | Can reproduce an inverse target with appropriate initial data; does not derive its amplitude, state or initial seed. |
| Frozen inverse-spectrum occupation gas | Zero mean pressure does not imply small compression response; the tested zero-pressure class has a nonzero stiffness bound. |
| State redistribution | Can soften that frozen stiffness, but requires a physical relaxation path and its energy budget. |
| Free Higgs-mass vacuum pair response | Gapped and analytic on the tested long-wave scales; does not provide the desired cold slow source. |
| Conformal anomaly control | A matter-like scaling term in a mixed background is not a clustering proof; the tested scalar contribution is roughly 125 orders too small. |
| Stand-alone inverse-Laplacian spatial promotion | Failed finite propagation and source matching in the tested realization; that realization remains rejected. |
| Local two-field parent | Provides a causal diagnostic with extra branches; it is not an exact identification of the native IHD operator. |

WEB-002/008 also supplied homogeneous and forced second-order ODE solutions, Green functions and initial-condition tests. A pressureless component with no initial perturbation does not automatically restore the missing initial growth amplitude. A particular solution must be accompanied by homogeneous data and a physical source law. [WEB-002, 005-010; SPR-001-003 boundaries retained by WEB-013-015]

# 3. The coarse physical state and its evolution

## 3.1 Covariance, not an assumed census of particles

For a declared finite canonical algebra, write

$$
z=(Q_1,\ldots,Q_m,P_1,\ldots,P_m)^T,\quad
\hat H=\tfrac12 z^TGz,\quad
\Sigma_{ab}=\tfrac12\langle\{z_a,z_b\}\rangle.
$$

In a quantum realization $[z_a,z_b]=i\hbar\mathbb J_{ab}$ and admissibility requires $\Sigma+i\hbar\mathbb J/2\succeq0$. A classical coarse Gaussian description requires positive covariance without that quantum lower bound. The primitive PSD does not by itself choose between those realizations.

Quadratic dynamics gives exact second-moment evolution, whether or not the complete state is Gaussian:

$$
\dot\Sigma=\mathbb JG\Sigma+\Sigma(\mathbb JG)^T,
\qquad \Sigma(t)=S(t,t_i)\Sigma_iS(t,t_i)^T.
$$

For a Gaussian state the covariance specifies the whole centered state. The canonical energy and geometric work are

$$
E_{\rm can}=\tfrac12\operatorname{Tr}(G\Sigma),
\qquad \dot E_{\rm can}=\tfrac12\operatorname{Tr}(\dot G\Sigma).
$$

An energy-equivalent canonical density operator can be formed from $X=\langle QQ^T\rangle$, $Z=\langle PP^T\rangle$ and $\Omega=\sqrt F$:

$$
N_I^{\rm can}=\frac{\Omega^{1/2}X\Omega^{1/2}
+\Omega^{-1/2}Z\Omega^{-1/2}}{2\hbar V_{\rm cell}},
\qquad \operatorname{Tr}(\hbar\Omega N_I^{\rm can})=\epsilon_{\rm can}.
$$

This is an explicit candidate dictionary, not proof that canonical energy equals the gravitational source or the physical NETP in every realization. The full phase covariance remains necessary for evolution and response. [WEB-012, 013, 017; E2]

## 3.2 Full normal and pair matrices

Retain

$$
\mathsf N_{ij}=\tfrac12\langle a_i a_j^\dagger+a_j^\dagger a_i\rangle,
\qquad \mathsf M_{ij}=\langle a_i a_j\rangle,
\quad \mathsf N^\dagger=\mathsf N,\quad \mathsf M^T=\mathsf M.
$$

$\mathsf N$ and $\mathsf M$ are matrices. A repeated label $j$ gives a scalar entry only if $j$ denotes one resolved canonical mode; for a band or multiplet it leaves an internal matrix block. This correction supersedes any scalar-only reading of the multimode state.

For positive diagonal $\Omega$ and $F=\Omega^2+\delta F$, define

$$
B_s=\tfrac12\Omega^{-1/2}\delta F\Omega^{-1/2},\quad
h_s=\Omega+B_s,\quad
\lambda=\tfrac12\Omega^{-1}\dot\Omega-iB_s.
$$

The exact quadratic closure is

$$
\dot{\mathsf N}=-i[h_s,\mathsf N]
+\lambda\mathsf M^\dagger+\mathsf M\lambda^\dagger,
$$
$$
\dot{\mathsf M}=-i(h_s\mathsf M+\mathsf M h_s^T)
+\lambda\mathsf N^T+\mathsf N\lambda^T.
$$

The action current $I_{i\leftarrow j}=2\operatorname{Im}(h_{s,ij}\mathsf N_{ji})$ is antisymmetric. Pair terms supply an additional diagonal source. Multiplying that current by one mode's energy does not generally make an antisymmetric energy current; interaction energy must be allocated and retained. In the diagonal homogeneous action, inter-mode currents vanish, even while frequencies, squeezing and accessibility change. [WEB-025]

For Bogoliubov matrices $\mathsf U,\mathsf V$ and an initially diagonal normal covariance $D=\operatorname{diag}(\mu_j)$ with no pairs,

$$
\mathsf N=\mathsf U D\mathsf U^\dagger+\mathsf V D\mathsf V^\dagger,
\qquad
\mathsf M=\mathsf U D\mathsf V^T+\mathsf V D\mathsf U^T.
$$

The matrix ordering cannot be discarded. The single-mode convention $\mathsf M_{jj}=-\mu_j e^{i\theta_j}\sinh(2r_j)$ is valid only under its decoupling and squeezing-phase convention. A basis rotation changes the vertices and covariances together; it cannot repair a physical pressure sign by itself. [WEB-026, corrected source version]

## 3.3 A normalized candidate state and its limits

WEB-026 maximizes entropy once, on a specified initial hypersurface, at fixed canonical energy:

$$
\varrho_i=\frac{e^{-\beta_i\hat H_i}}{\mathcal Z_i},
\qquad \mathcal Z_i=\operatorname{Tr}_{\mathcal H}e^{-\beta_i\hat H_i},
\qquad \mu_j=\frac12\coth\left(\frac{\beta_i E_j}{2}\right).
$$

Here $Q_j$ is a canonical coordinate, $\varrho_i$ a trace-one density operator, and $\mathcal Z_i$ a scalar partition function. $\beta_i$ has inverse-energy units. The mean energy fixes it uniquely above the retained finite-mode ground-state minimum. It does not fix the number of modes per unit volume or establish a cosmological temperature.

Evolution gives $\varrho(t)=U_g\varrho_iU_g^\dagger$ and the covariance above. Closed unitary evolution preserves total entropy and the symplectic eigenvalues, although instantaneous mode weights change. Replacing the state with a fresh Gibbs state at each time would add a reservoir and new dynamics. The finite squeezed candidate is admissible, but fails the inherited simultaneous floor/background source test. State normalization and source matching are distinct accomplishments.

## 3.4 Memory is derived by eliminating unresolved covariance

Split the covariance evolution into retained and unresolved coordinates $r,u$:

$$
\dot r=L_{rr}r+L_{ru}u,\qquad
\dot u=L_{ur}r+L_{uu}u.
$$

Eliminating $u$ yields

$$
\dot r(t)=L_{rr}(t)r(t)+L_{ru}(t)U_{uu}(t,t_i)u_i
+\int_{t_i}^{t}K(t,s)r(s)\,ds,
$$
$$
K(t,s)=L_{ru}(t)U_{uu}(t,s)L_{ur}(s).
$$

This is a calculable memory kernel plus an initial-data term. Finite Hamiltonian oscillation or phase mixing is not automatically irreversible damping. In a stationary quadratic diagnostic, same-mode response has pair frequencies $2\omega_j$. Cross-mode response also has difference frequencies, weighted by differences of stationary action weights. Equal weights, including the canonical vacuum reference, can cancel the slow channel. Equal total energy does not imply equal response kernels. [WEB-017, 018, 020]

The conditional relaxation control in WEB-016 gives

$$
K_0=n^2\left(e_{nn}-\frac{e_{n\xi}^2}{e_{\xi\xi}}\right),
\qquad K(\omega)=K_\infty-\frac{\Delta K}{1-i\omega\tau}.
$$

It shows how an equilibrating state can soften a frozen compression modulus. Its conserved carrier density, thermodynamic state manifold and relaxation time are assumptions of that control, not new native IHD laws. Heat or partner-sector exchange must account for the released energy. This mechanism motivates a constitutive calculation; it does not supply its coefficients.

# 4. Measure, exchange, and metric stress

## 4.1 A spatial measure must be a physical identification

For actual physical Fourier modes in three dimensions,

$$
\frac{dN_{\rm modes}}{V}=g\frac{d^3p}{(2\pi)^3},
\qquad \frac{dN_{\rm modes}}{V}=g\frac{p^2dp}{2\pi^2}.
$$

The second expression assumes isotropic counting. Internal spectral labels are not automatically these momenta. The recovered energy-to-internal-coordinate or photon-reference map does not independently determine the collective gradient stiffness, response range, metric vertex or physical state density. The spatial coupling and measure must follow from the same declared completion. WEB-013/014 retained both orientations of the earlier map where applicable and did not use its scalar norm to select a branch.

Changing integration weights adds their time derivative to the energy budget; a moving boundary adds flux. For example, a constant physical momentum cutoff applied to a collisionless massless control yields $\mathcal Q_{\rm window}=4H\rho_<$ and $p_<=\rho_</3$. Its window density can remain constant. Rewriting the subsystem equation as an effective $p=-\rho$ does not make the actual kinetic stress vacuum-like. The excluded sector carries the compensating flux. [WEB-018, 023]

## 4.2 Geometric work and exchange are not arbitrary pumps

For an independently varied scalar clock $\chi$ in a covariant action, the on-shell Ward identity is

$$
\nabla_\mu T_I^{\mu\nu}=\mathcal E_\chi\nabla^\nu\chi,
\qquad \mathcal E_\chi=\frac{1}{\sqrt{-g}}\frac{\delta S_I}{\delta\chi}.
$$

A dynamical partner supplies the opposite exchange. For a fixed canonical split, unresolved cross-covariance contributes

$$
\mathcal J_r=A_{ru}C^T+CA_{ru}^T,\qquad
\mathcal Q_r=\frac{1}{2V}\operatorname{Tr}(G_r\mathcal J_r).
$$

Interaction energy $E_{\rm int}=\operatorname{Tr}(G_{ru}C^T)$ is part of the balance. In general $\dot E_r+\dot E_u+\dot E_{\rm int}=0$ at fixed geometry; setting $\mathcal Q_r=-\mathcal Q_u$ while omitting the interaction term is wrong. Expansion adds its already derived geometric work. [WEB-012, 022, 023]

## 4.3 Two canonical constructions that must not be merged

The MEM canonical action used in WEB-022/025/026 has no $a^3$ multiplier in its canonical kinetic term:

$$
S_Q=\frac12\int dt\,n\left[(\mathcal DQ)^T(\mathcal DQ)-Q^TF(a,H)Q\right],
\qquad \mathcal D=n^{-1}\partial_t.
$$

Varying lapse and scale factor before setting $n=1$ gives

$$
\rho_Q=\frac{\operatorname{Tr}[Z+(F-HF_H)X]}{2V},
$$
$$
p_Q=\frac{-\operatorname{Tr}(aF_aX)
+\frac{d}{dt}\operatorname{Tr}(F_HX)}{6V}.
$$

The lapse term $-HF_HX$ is absent from naive canonical energy. The state and metric contacts are compulsory parts of any variation. Adding a dissipator to covariance evolution can also alter the relation between an operator pressure and a pressure written using the full $\dot X$; the interaction action must decide the assignment.

By contrast, a local field action with physical volume factor $a^3$ acquires $H$-dependent canonical terms under $Q=a^{3/2}\varphi$. The physical momentum is $P=\dot Q-3HQ/2$, not simply $\dot Q$. WEB-023 retains these terms and derives its distinct stress and interaction balance. Its constant-mixing interaction has $p_{\rm int}=-\rho_{\rm int}$, but its interaction density can be negative. That identity alone does not imply accelerated expansion.

## 4.4 The trial-source failures are quantitative

For the inherited fixed-comoving-measure canonical dictionary with

$$
F=u+\frac{W(H)}u,\qquad W=4\alpha_IH_0^2H^2+4H^4,
$$

simultaneously requiring $\epsilon_{\rm can}=\epsilon_I$ constant and $\rho_Q=\epsilon_IF_I$ imposes

$$
\frac{\mathcal Q_{\rm required}}{H\epsilon_I}
\ge3+(1-F_I)(\epsilon_H-\chi_W),
\qquad \chi_W=\frac{2W}{HW_H}.
$$

Today the lower bound is $2.996829025$. It includes the geometric work already present. Pure number dephasing gives zero canonical input power and cannot supply it. An instantaneous unsqueezed state that matches density has $p_Q/\rho_Q=+0.337146535$, while the adopted background requires $-0.997825631$. An overall amplitude or temperature adjustment cannot fix this sign mismatch within that class. [WEB-022, 026]

For the positive local-field control in WEB-023,

$$
1+w=2\eta_K+\frac23\eta_G.
$$

Today's background target requires $\eta_K+\eta_G/3=0.001087184661$ and at least $99.6738446\%$ potential-energy share in that model. Its executed expanding state instead ends near $w=+0.01444$. Accounting and conservation succeed; source matching fails. These are restrictions on stated conditional dictionaries, not a theorem excluding all coarse information stress.

## 4.5 Tensor and spectral work is preserved, with its limits

The conditional geometric completion in WEB-019 uses

$$
\Xi=\frac{\Theta^2}{9}+\frac{{}^{(3)}R}{6}+\frac{\sigma^2}{6},
\qquad
\delta^2\Xi=\frac{\dot h_{ij}^2-(\partial_kh_{ij})^2/a^2}{24}.
$$

Its second metric contact survives even when a first tensor vertex vanishes. In that completion the correction changes the tensor kinetic and gradient coefficients equally, with $M_T^2=M_0^2-C_\Xi/3$, leaving $c_T=1$ for that term. Positivity still needs testing; this equality does not establish every allowed completion. The fixed-state shell shear calculation is not a graviton mass.

WEB-020 retains tensor pair response and slow free-streaming phase mixing. The angular kernel $15j_2(z)/z^2$ is a conditional free-streaming result, not a universal IHD damping law. The high-frequency gravitational-wave energy analogy supplies positive quadratic stress for zero-mean waves, but its isotropic pressure is radiation-like, not cold matter. The scalar metric response requires its own vertices and contacts. Expansion is now treated explicitly before extending the shear calculation. [WEB-018-021]

# 5. A background-compatible coarse action

## 5.1 Match the required stress, then identify its response

Use $c=1$, signature $(-+++)$, clock $\tau=t$ on the background, and

$$
S_I=\int d^4x\sqrt{-g}\,P(\tau,X),\qquad
X=-g^{\mu\nu}\partial_\mu\tau\partial_\nu\tau,
$$
$$
P=-\mathcal V(\tau)+\mathcal K(\tau)X
+\frac{\mathcal C_2(\tau)}2(X-1)^2.
$$

At $X=1$, $p=P=\mathcal K-\mathcal V$ and $\rho=2XP_X-P=\mathcal K+\mathcal V$. Matching both density and pressure gives

$$
\boxed{\mathcal K=-\frac{\epsilon_I F_I'}6,
\qquad \mathcal V=\epsilon_I\left(F_I+\frac{F_I'}6\right).}
$$

Today $\mathcal K/\epsilon_I=0.00106649978655$ and $\mathcal V/\epsilon_I=0.979907408957$. This is a coarse action reconstruction of the adopted history. It replaces the failed source assignment for this branch; it is not an extra source added on top. It does not derive the upstream value of $\epsilon_I$. [WEB-027]

The intrinsic kinetic coefficient and rest-frame sound speed are

$$
\mathcal A=\mathcal K+2\mathcal C_2,\qquad
c_s^2=\frac{\mathcal K}{\mathcal A}.
$$

The background fixes $\mathcal K,\mathcal V$ but leaves $\mathcal C_2$ free. The adiabatic derivative $c_a^2=\dot p/\dot\rho\simeq-0.3541133$ today is not this rest-frame sound speed. Its negative value alone is not a gradient-instability result. For the isolated local $P(X)$ channel, positive $\mathcal A$ avoids a wrong-sign time kinetic term; complete gravitational and higher-gradient stability requires more than that sign.

## 5.2 Add only a declared expansion operator

The conditional extension is

$$
\Delta S_I=-\frac12\int d^4x\sqrt{-g}\,
\mathcal B\mathcal J^2,
\qquad \mathcal J=\frac{\theta}{3}-\bar H(\tau).
$$

It vanishes on the matched background. $\mathcal B$ has energy-density times time squared units. This trace operator is one possible spatial completion; the homogeneous response does not uniquely determine all shift, curvature or shear operators. A nonlocal response replaces its instantaneous coefficient by an explicitly causal kernel and retains the initial-state term.

The general EFT distinction between background operators and operators starting at quadratic order is established independently of IHD. The contribution of the WEB sequence is the matching audit and the derived relations within these declared IHD controls. [WEB-027-030; E1]

# 6. Joint expansion response, constraints, and memory

## 6.1 The metric matrix includes the contact

For a quadratic Hamiltonian, source vertices and state response give

$$
\mathscr R^R_{AB}
=-\left\langle\frac{\partial^2\hat H}{\partial f_A\partial f_B}\right\rangle
+\chi^R_{AB}.
$$

The first term is the explicit metric contact. The retarded commutator alone is incomplete. Measure, reference, volume, and preparation terms must be included when present. The second metric variation also depends on the metric path; nonlinearly related source coordinates have first-variation chain-rule corrections. [MEM-003/004 as retained in the registry; WEB-028, 030; E3]

For $n=1+\eta$, $h=H(1+\xi)$, WEB-028's stationary diagonal reference yields

$$
\mathscr R^R(\omega)=[\chi(\omega)-D]
\begin{pmatrix}1&-1\\-1&1\end{pmatrix},
$$
$$
\chi(\omega)=\sum_j\frac{\mu_j(HF_{j,H})^2}
{\omega_j[4\omega_j^2-(\omega+i0^+)^2]},
\qquad D=\sum_j\frac{\mu_jH^2F_{j,HH}}{2\omega_j}.
$$

These equations use the inherited scaled $\hbar=1$ reference. The static net sign is

$$
\chi(0)-D=-H^2\sum_j\mu_j\omega_{j,HH},
\qquad \mathcal B_H=\frac1V\sum_j\mu_j\omega_{j,HH}>0
$$

for the positive weights and dispersion of that reference. Assigning the negative lapse entry alone to the clock kinetic coefficient drops the nonzero mixed and expansion entries and is invalid. The reference determines a spectral shape under its assumptions; it does not fix the physically normalized coarse $\mathcal B$ or repair the background source test.

## 6.2 Density, momentum, and pressure must travel together

In Newtonian gauge let

$$
v=\dot\pi-\Psi,\quad Y=\dot\Phi+H\Psi,\quad
J=\delta\mathcal J=-Y+\left(\frac{\kappa^2}{3}-\dot H\right)\pi,
\quad \kappa=k/a.
$$

Write $U=\mathcal BJ$ for the local trace response and $T^0{}_i=\partial_iq$. The full scalar source is

$$
\delta\rho_I=\dot{\bar\rho}_I\pi+2\mathcal A v-HU,
\qquad q_I=-2\mathcal K\pi-U/3,
$$
$$
\delta p_I=\dot{\bar p}_I\pi+2\mathcal K v
+\frac{\dot U+3HU}{3}.
$$

Since $\dot{\bar\rho}_I=-6H\mathcal K$,

$$
\boxed{\Delta_I\equiv\delta\rho_I-3Hq_I=2\mathcal A v.}
$$

The expansion contribution $-HU$ cancels its momentum contribution in this source. It still changes the coupled evolution; the cancellation is not absence of physical effect. A scalar-only density map that discards the corresponding momentum would report an artificial extra mass. [WEB-029]

## 6.3 Matter-inclusive constraints

Let $M^2=(8\pi G)^{-1}$ in the adopted natural units. Other components have $\rho_o,p_o,q_o$ and $\Delta_o=\delta\rho_o-3Hq_o$. With the appropriate slip equation supplied by the full matter content, the energy and momentum constraints give

$$
-2M^2\kappa^2\Phi=2\mathcal A v+\Delta_o,
$$
$$
\dot\pi=\Psi-\frac{M^2\kappa^2\Phi+\Delta_o/2}{\mathcal A},
\qquad
\dot\Phi=-H\Psi+\frac{\mathcal K\pi+U/6-q_o/2}{M^2}.
$$

Using $-2M^2\dot H=2\mathcal K+\rho_o+p_o$,

$$
J=\mathcal S_k-\frac{U}{6M^2},\qquad
\mathcal S_k=\left[\frac{\kappa^2}{3}
+\frac{\rho_o+p_o}{2M^2}\right]\pi+\frac{q_o}{2M^2}.
$$

For an instantaneous local coefficient,

$$
U=\mathcal B_{\rm eff}\mathcal S_k,\qquad
\mathcal B_{\rm eff}=\frac{\mathcal B}{1+\mathcal B/(6M^2)}.
$$

The independent clock-energy equation is

$$
2\mathcal A\dot v+2(\dot{\mathcal A}+3H\mathcal A)v
+6\mathcal KJ+\left(\frac{\kappa^2}{3}-\dot H\right)U=0.
$$

WEB-029 verified this equation and the spatial Einstein trace against six declared matter-inclusive controls. Those runs use chosen coefficients and seeds. They are consistency checks, not growth forecasts or fitted transfer functions.

## 6.4 Causal feedback cannot be replaced by an instantaneous number

The nonlocal form is

$$
U(t)=U_{\rm init}(t)+\int_{t_i}^{t}ds\,
\mathcal B^R(t,s)
\left[\mathcal S_k(s)-\frac{U(s)}{6M^2}\right].
$$

Only for a stationary problem is the frequency resolvent

$$
\mathcal B_{\rm eff}^R(\omega)=
\frac{\mathcal B^R(\omega)}{1+\mathcal B^R(\omega)/(6M^2)}.
$$

A frozen-frequency formula cannot silently substitute for evolving two-time memory. The retained stationary auxiliary-state control checks this resolvent numerically; its amplitude is expressly arbitrary. Neither a regularizing imaginary frequency nor phase mixing is an empirically inferred decoherence rate.

## 6.5 Stability must be checked after constraints

For the separate single-clock action control only, eliminating lapse and shift yields

$$
D_g=3M^2+\frac{18M^4}{\mathcal B},\quad
Q=\frac{D_g\mathcal A}{\mathcal A+D_gH^2},\quad
F_g=\frac{D_gHM^2}{\mathcal A+D_gH^2},
$$
$$
C_4=\frac{M^4}{\mathcal A+D_gH^2},\qquad
G_g=\frac1a\frac{d(aF_g)}{dt}-M^2,
$$
$$
S_{\rm red}^{(2)}=\int dt\,d^3x\,a^3
\left[Q\dot\zeta^2-G_g\kappa^2\zeta^2-C_4\kappa^4\zeta^2\right].
$$

Positive $\mathcal A,\mathcal B$ make $Q,C_4$ positive in this control, but do not fix the sign of $G_g$. These single-clock formulas are not the matter-inclusive cosmological action with its perturbations omitted. The $\mathcal B\to0$ case requires its continuous limit rather than direct division by zero.

In its flat-background limit, $H=\mathcal K=\mathcal V=0$ with $\mathcal A>0$,

$$
\omega^2=\frac{\mathcal B_{\rm eff}}{18\mathcal A}\kappa^4
-\frac{\mathcal B_{\rm eff}}{18M^2}\kappa^2.
$$

Thus a positive quartic stiffness can coexist with a long-wave Jeans band. This is a diagnostic limit with a known counterpart in ghost-condensate EFT, not an IHD observation or the retained cosmological background. [WEB-029; E4]

# 7. WEB-030: the missing compression measurement

## 7.1 Source projection

At fixed homogeneous $H>0$, unitary-gauge source perturbations satisfy

$$
v=-\eta,\qquad J=H(\xi-\eta),\qquad
\begin{pmatrix}\eta\\\xi\end{pmatrix}
=T\begin{pmatrix}v\\J\end{pmatrix},\quad
T=\begin{pmatrix}-1&0\\-1&H^{-1}\end{pmatrix}.
$$

For the contact-complete response in this linear-source convention,

$$
R_{vJ}=T^TR_{\eta\xi}T.
$$

Allowing a diagnostic mixed coefficient, the local block is

$$
\frac{L^{(2)}}V=\mathcal A v^2+\mathcal C_{vJ}vJ-\frac{\mathcal B}{2}J^2.
$$

With $d=(1,1)^T$,

$$
\boxed{\mathcal A=\frac{d^TRd}{2V},\qquad
\mathcal C_2=\frac{d^TRd}{4V}-\frac{\mathcal K}{2},\qquad
\mathcal B=-\frac{R_{\xi\xi}}{VH^2}.}
$$

For a general causal matrix, retain both mixed entries, rather than assuming symmetry. A nonzero measured mixed response would extend the minimal two-operator truncation. In the nonstationary problem use $T(t)^TR(t,s)T(s)$ and retain differential contacts and endpoints. These formulas presume consistent source-path and measure terms; they do not manufacture those terms.

## 7.2 A null projection is not the missing coefficient

The supplied stationary native matrix is proportional to $(1,-1)^T(1,-1)$, so

$$
d^TR^{\rm native}(\omega)d=0
$$

at every frequency in that reference. Reweighting its positive mode amplitudes does not change this null direction. The result does not identify physical $\mathcal A=0$ or a particular $\mathcal C_2$: that canonical source has not passed the coarse background matching test. Its absent background, state, reference and spatial contributions cannot be presumed to vanish.

There is also a direct non-uniqueness proof. For arbitrary smooth $f(\tau)$,

$$
\delta P=\frac{f(\tau)}2(X-1)^2
$$

has zero value and first variation on the background, but changes $\mathcal C_2$ by $f$ and $\mathcal A$ by $2f$. It preserves the background and pure expansion coefficient. Background matching therefore cannot choose among different compression responses.

| $\mathcal C_2/\mathcal K$ | $\mathcal A/\mathcal K$ | Intrinsic $c_s^2$ |
|---:|---:|---:|
| 0 | 1 | 1 |
| 0.5 | 2 | 0.5 |
| 4.5 | 10 | 0.1 |
| 49.5 | 100 | 0.01 |

These four unselected controls have identical background density and pressure and share the same chosen expansion coefficient. The ratio $\mathcal K/\mathcal A$ describes the isolated local $P(X)$ channel, not its complete gravity-coupled dispersion.

![Compression freedom at fixed background and expansion response. The marked examples are controls, not fitted models.](figures/WEB030_compression_identifiability.png)

## 7.3 A finite-wavenumber protocol

With a scalar shift $g_{0i}=\partial_i\beta$,

$$
J=-\dot\Phi-H\Psi-\dot H\pi
+\frac{\kappa^2}{3}(\pi+\beta).
$$

At nonzero $\kappa$, the external probe

$$
\pi=\Phi=0,\qquad \Psi=-v,\qquad
\beta=-\frac{3Hv}{\kappa^2}
$$

keeps $J=0$ while changing compression. It is an off-shell constitutive experiment: extract the material response before imposing the Einstein constraints. It is not a regular prescription at $k=0$.

The measurement target is

$$
\boxed{\left.\frac{\delta(\delta\rho_I-3Hq_I)}{\delta v}\right|_J
=2\mathcal A}
$$

in a controlled local instantaneous limit. A physical nonlocal state gives a finite-$k$, two-time kernel instead. The same action must supply the lapse and shift vertices, physical spatial measure, state transport, preparation, reference subtraction and contacts. This is the specific next calculation. Another expansion fit cannot substitute for it.

# 8. The common route to kinematics and lensing

The response must predict motion and light deflection from the same stress and gravitational constraints. For dimensionless Newtonian potentials in $c=1$ units,

$$
-k^2\Psi=4\pi G a^2\mu(k,a)\rho_m\Delta_m,
$$
$$
-k^2(\Phi+\Psi)=8\pi G a^2\Sigma(k,a)\rho_m\Delta_m.
$$

If the retained branch has no slip, $\Phi=\Psi$, then $\Sigma=\mu$; no slip does not by itself imply $\mu=1$. The earlier background-only branch P-B0 uses standard GR matter perturbations on the IHD expansion, with $\mu=\Sigma=1$. A new response branch P-B1 must derive its kernel from the source before assigning these functions. If the completed source creates anisotropic stress, the slip equation must be derived and the branch definition updated explicitly. [Rev. 13.3; observable registry; WEB-003, 013, 029]

The flat-geometry Born lensing projection is the common Weyl-potential integral

$$
\psi(\boldsymbol\theta,\chi_s)=
\int_0^{\chi_s}d\chi\,
\frac{\chi_s-\chi}{\chi_s\chi}(\Phi+\Psi),
\qquad \kappa_{\rm lens}=\frac12\nabla_\theta^2\psi.
$$

For dimensional potentials restore $1/c^2$. A source distribution, geometry, masks, redshifts, point-spread function, shape calibration and selection effects enter an actual measurement. The integral is not unique to IHD. WEB-003's finite-band synthetic lensing and growth controls do not constitute an Abell 3128 mass reconstruction.

The conversation's image exploration motivates the program but supplies no calibrated shear catalogue, redshift catalogue, instrument response or source covariance in this revision. Apparent color and projected morphology alone are not measurements of individual redshift, expansion, or three-dimensional void boundaries. The telescope attribution and image-release claims are not inputs to the derivations here.

Success now has operational criteria:

1. Specify a physically normalized coarse state and spatial action that match density, pressure and total exchange on the retained background.
2. Compute the fixed-$J$ compression response, the expansion response and any mixed/shear response from that same state, including memory and contacts.
3. Pass covariance admissibility, the complete linear conservation identity, gravitational constraints, and stability/causality tests in the intended domain.
4. Freeze source normalization, initial conditions and response before comparing a common dynamics/lensing prediction with independent data and nuisance covariance.
5. Report a failure if the same source cannot explain both channels; do not repair it with independently tuned growth and lensing multipliers.

For linear conservation, the target is the variation of the entire equation $\delta(\nabla_\mu T^{\mu}{}_{\nu})=0$, including connection variations on the nonzero background. Checking only $\bar\nabla_\mu\delta T^{\mu}{}_{\nu}=0$ is insufficient. Exchange sectors require the varied current and total conservation. [Registry MEM-002/003; WEB-013, 029]

# 9. Decisions, corrections, and open work

## 9.1 Revision 17 decision ledger

| ID | Decision | Basis and scope |
|---|---|---|
| D17-01 | Adopt WEB-001-030 as the recovered development sequence; flag unlocated WEB-000 and 16.3. | Provenance; no invented missing source. |
| D17-02 | Preserve active and frozen calibrations separately. | Rev. 10.2; WEB-021/022. No new fit. |
| D17-03 | Retain the unprojected NETP and explicit physical measure. | WEB-011/018/024. No double counting. |
| D17-04 | Use full normal and pair matrices and a separate scalar partition function. | Corrected WEB-026. Scalar formulas require decoupling. |
| D17-05 | Keep the decoherence partition and moving-band terms distinct from energy abundance. | WEB-021/024/025. |
| D17-06 | Retain the canonical and local-field trial-source failures at their stated scope. | WEB-022/023/026. Amplitude fitting does not repair pressure. |
| D17-07 | Adopt the background-compatible coarse clock action as a conditional matching target. | WEB-027. Upstream source normalization remains open. |
| D17-08 | Require joint metric response and contacts. | WEB-028. A lapse entry alone is not a kinetic coefficient. |
| D17-09 | Retain the expansion density-momentum cancellation and matter-inclusive constraints. | WEB-029. No extra Poisson mass from the trace operator alone. |
| D17-10 | Use the fixed-expansion compression projection and non-identifiability result. | WEB-030. Physical C2 is unselected. |
| D17-11 | Preserve memory and initial data through constraint reduction. | WEB-017/028/029. No unexplained damping substitution. |
| D17-12 | Require a common source for dynamics and lensing; resume shear after the expansion/source gates. | Conversation order; Rev. 13.3; WEB-021. |
| D17-13 | Preserve calibration ancestry and full covariance in significance claims. | Rev. 14.3, 15.1, 15.5. |
| D17-14 | Make no promotion to independently verified IHD phenomenology. | Current evidence boundary; no new observational likelihood. |

These decisions append to the scientific record. They do not erase earlier assumptions, rejected candidates, or open items. Original source files are retained unchanged in the companion corpus.

## 9.2 Earlier corrections that still control interpretation

Revision 14.3 corrected the compact Euler equation by removing a redundant explicit $w_I'/(1+w_I)$ term. It also required full theory-observation variance, including covariance, for significance claims. Revision 17 does not revive the superseded Euler output or its naive significance statistic.

Revision 15.1 demonstrated that the active “theory-side” matter-fraction closure returns its own calibration anchor to approximately nine digits. Its apparent agreement is not independent evidence. The closure comparison must propagate theory uncertainty and shared calibration covariance, and match the data ancestry of its two sides. Historical registry lag and differing likelihood combinations cannot be treated as new physical discrepancy.

Revision 15.5 recasts the closure in $r=H_\epsilon/H_0$ and preserves the same independence requirement. Its observational closure value and active-background offset do not become independent validation while $\epsilon_I$ is anchored to the same calibration. Its precision budget, unrecovered historical likelihood, surrogate-rank issue and nearly aligned F-10 closure shapes remain qualified. A DESI profile-rank result does not close the separate original surrogate calibration-rank question.

The observable registry distinguishes geometry, GR, assumed calibration, IHD constructions and genuinely discriminating predictions. Its reviewed checkpoint contains no IHD-unique verified observable. A shared projection formula or no-slip identity is not an independent mechanism. The later master-ledger qualifications reported by that registry are retained, without claiming a fresh full audit of unavailable Revision 15.6/ledger originals. [Earlier correction files in the archive; registry source snapshot]

## 9.3 Open items with finite exit conditions

| Item | Present state | What closes it |
|---|---|---|
| Physical spatial measure | Internal labels and physical Fourier counts are distinguished. | Explicit map, domain, degeneracy and units; no hidden amplitude fit. |
| Coarse state preparation | Admissible candidate available; not uniquely selected. | Independent constraints selecting initial covariance and its extensive normalization. |
| Background source dictionary | Coarse action matches; tested canonical dictionary fails. | A single declared state/action reproduces the adopted density, pressure and exchange history. |
| Compression coefficient | Projection derived; value not identified. | Full fixed-J density/momentum response with controlled local limit or explicit nonlocal kernel. |
| Expansion normalization | Stationary spectral shape and contact known conditionally. | Physical mode/state normalization and consistent coarse matching. |
| Spatial causal completion | Homogeneous action insufficient; one promotion rejected. | Shift, gradient, curvature and shear vertices with full support and constraint tests. |
| Stability domain | Several local controls and a Jeans limit established. | Coupled eigenmodes and characteristics on the intended cosmological history and scales. |
| Joint data test | Synthetic pipeline and interfaces available. | Calibrated observations, common forward model, initial spectrum and likelihood covariance. |
| Calibration independence | Circularity diagnosed. | Upstream source information independent of the cosmological anchor and propagated uncertainty. |
| Revision reconciliation | 001-030 recovered; 000 and 16.3 absent. | Inspect supplied missing documents and append an explicit crosswalk. |

The next target is the fixed-$J$ constitutive calculation. It can be carried out at the coarse level; it does not require first inventing a microscopic Higgs mechanism. It does require an explicit state/action and measure, because those are the quantities the response differentiates.

# 10. Reproducibility and the revision boundary

WEB-030 was executed for this revision. Thirteen symbolic identities pass, including source projection, the independent lapse Hessian and the background-invisible counterexample. Fifty random response matrices reproduce the projection to $1.51\times10^{-13}$ maximum absolute error. The inherited native compression projection is zero. An independent finite metric-density derivative agrees with $2\mathcal A$ to $1.32\times10^{-10}$ in the declared scaled units. Its notebook captures actual output and two plots.

WEB-029's inherited evidence includes nineteen symbolic checks, an independent constraint-action reduction, six matter-inclusive evolution controls, and a stationary memory-resolvent test. Their values and assumptions remain in the original report and results files. The historical WEB and legacy suite counts are not presented as newly rerun work. Their recorded checks validate their respective calculations, not empirical accuracy or physical source identification.

The companion archive includes the consolidated Markdown, PDF, source catalogue, decision ledger, continuation record, all thirty main WEB reports, recovered computation packages/notebooks, relevant available earlier revision files, and SHA-256 manifests. The first nine report files and the later twenty package reports are all explicitly indexed; there is no silent numbering gap. Not every historical upstream attachment was reacquired, and complete original ZIPs for the earliest six studies are not claimed. Their recovered reports and executed notebooks are retained.

No change to an external Git repository, original framework file, historical calibration or observational data is part of this release. The scientific revision is the new consolidated document and its append-only decisions. Reproduction of WEB-030 requires Python, NumPy, SymPy, Matplotlib and IPython; the package records the actual versions. The main source catalogue records filenames, provenance identifiers where available, byte sizes and hashes.

# Appendix A. WEB source and disposition catalogue

The full reports accompany this revision. The following entries give the scientific role of each, rather than counting all controls as accepted parts of one theory.

**WEB-001.** Linear matter-field feedback and scale dependence; the specified 30 kpc conformal control does not create a large Mpc-scale joint enhancement. **Disposition:** Conditional control. [Original source](https://chatgpt.com/library?file_id=libfile_99d38f9fa4c481918ee72bff79b76d03&account_id=personal).

**WEB-002.** Homogeneous ODE bases, Wronskian and background reconstruction, with the earlier displayed stiffness omission corrected; no state normalization follows. **Disposition:** Derived in control. [Original source](https://chatgpt.com/library?file_id=libfile_e5099bbd83d08191902376e7fe656506&account_id=personal).

**WEB-003.** Coupled perturbations, transfer functions, growth and finite-band lensing. Common H alone does not make the control Lambda-CDM; no cluster-image fit. **Disposition:** Conditional observable pipeline. [Original source](https://chatgpt.com/library?file_id=libfile_23b5995c258c8191a94930d276bde8bf&account_id=personal).

**WEB-004.** Laboratory-normalized positive-residue conformal response is bounded by unity and misses the stated baryonic-source replacement target. **Disposition:** Rejected identification. [Original source](https://chatgpt.com/library?file_id=libfile_7f4cf3de39208191b0c14216ce105dd7&account_id=personal).

**WEB-005.** A conserved low-pressure response can restore the specified reference source with chosen state and initial conditions; the NETP amplitude is not derived. **Disposition:** Inverse target. [Original source](https://chatgpt.com/library?file_id=libfile_a72f93ef4b0c81919824994b53f6cb16&account_id=personal).

**WEB-006.** Conserved occupation-fluid stress and trace-derivative compressibility; the IHD charge, transport and normalization are not identified. **Disposition:** Conditional action. [Original source](https://chatgpt.com/library?file_id=libfile_ec9559155a9c8191a4f70e8e6e9ceb73&account_id=personal).

**WEB-007.** Frozen positive occupation mixtures with zero pressure retain finite compressional stiffness; a different state law is not excluded. **Disposition:** Conditional obstruction. [Original source](https://chatgpt.com/library?file_id=libfile_c0904de55008819195835f92fc11b1df&account_id=personal).

**WEB-008.** Forced ODE and two-fluid growth solutions retain initial data; zero-seed pressureless response does not restore the reference initial amplitude. **Disposition:** Derived control. [Original source](https://chatgpt.com/library?file_id=libfile_d5c8256391848191807e15ef53731c2a&account_id=personal).

**WEB-009.** The free Higgs-mass vacuum pair channel is gapped in the tested domain; a formal conformal pole is not a cold source. **Disposition:** Rejected candidate. [Original source](https://chatgpt.com/library?file_id=libfile_b8229c89902c8191940912a6aa1fcfe9&account_id=personal).

**WEB-010.** Conformal-anomaly scalings can include a matter-like cross-term, but the tested normalization is roughly 125 orders below the target and does not prove clustering. **Disposition:** Conditional scale test. [Original source](https://chatgpt.com/library?file_id=libfile_22d489dd616881918a5747b0b5f64773&account_id=personal).

**WEB-011.** Running energy scale and accessibility leakage do not select the physical covariance amplitude; leakage requires explicit energy accounting. **Disposition:** Underdetermination. [Original source](https://chatgpt.com/library?file_id=libfile_ecbb882cdfc08191b1f9bb2055e27792&account_id=personal).

**WEB-012.** Geometric work, the canonical/metric stress split, the Ward exchange structure and inverse state constraints are made explicit. **Disposition:** Derived in completion. [Original source](https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal).

**WEB-013.** State reconstruction observability, physical density-of-states Jacobian and exchanging-sector gravitational interfaces; native spatial identification remains open. **Disposition:** Derived control. [Original source](https://chatgpt.com/library?file_id=libfile_6ffb33b1716c81919d5209f60c2595ff&account_id=personal).

**WEB-014.** The internal energy map is recovered; it does not fix a collective spatial range. A minimally coupled stationary mismatch has no linear source by itself. **Disposition:** Recovered map and boundary. [Original source](https://chatgpt.com/library?file_id=libfile_b249340099a48191b3d265d7e1601cfd&account_id=personal).

**WEB-015.** Homogeneous action leaves spatial operators free; the specified curvature-mixing control enhances motion but has direct fixed-source Weyl cancellation. **Disposition:** Ambiguity and failed control. [Original source](https://chatgpt.com/library?file_id=libfile_983d75ea64b081918bb3fe04358b99aa&account_id=personal).

**WEB-016.** State relaxation softens frozen stiffness, with a frequency-dependent modulus and explicit heating or exchange obligation. **Disposition:** Conditional constitutive mechanism. [Original source](https://chatgpt.com/library?file_id=libfile_3dbd75a02c1c81918cc40a03a152eb1c&account_id=personal).

**WEB-017.** Energy-equivalent covariance normalization, exact projected memory and a state-weighted slow difference-frequency channel. **Disposition:** Derived coarse closure. [Original source](https://chatgpt.com/library?file_id=libfile_3ee0de80ca9c8191ab4f53771d0e03d9&account_id=personal).

**WEB-018.** Physical mode counting, full normal/pair covariance and metric vertices are distinguished from internal labels and from energy-only derivatives. **Disposition:** Measure and vertex audit. [Original source](https://chatgpt.com/library?file_id=libfile_5f6acb5884ec8191a928fd514208c928&account_id=personal).

**WEB-019.** Second metric contacts change tensor kinetic and gradient coefficients equally in the declared completion; shear and density fractions remain state dependent. **Disposition:** Conditional tensor result. [Original source](https://chatgpt.com/library?file_id=libfile_0c344b128cfc8191ade164c8f8af4b3b&account_id=personal).

**WEB-020.** Pair and streaming response with contacts and phase mixing; a frozen kernel does not establish irreversible damping or a full spatial source. **Disposition:** Conditional spectral response. [Original source](https://chatgpt.com/library?file_id=libfile_2a3155ad9a448191b027933ec1c5e1e7&account_id=personal).

**WEB-021.** Active versus frozen calibration, e-fold versus proper-time clocks, running scale, accessibility and decoherence partition are reconciled. **Disposition:** Restored framework definitions. [Original source](https://chatgpt.com/library?file_id=libfile_b7a64185af8081919fabb4462684fdbf&account_id=personal).

**WEB-022.** The fixed-measure canonical dictionary requires positive input power and has the wrong unsqueezed pressure; energy-neutral dephasing cannot repair it. **Disposition:** Rejected source repair. [Original source](https://chatgpt.com/library?file_id=libfile_badbd5b0259c8191bcd3d2ba7a7c84e2&account_id=personal).

**WEB-023.** Physical mode measure, expansion canonical terms and interaction stress close the balance. The executed local state misses the background pressure. **Disposition:** Derived local control; source fails. [Original source](https://chatgpt.com/library?file_id=libfile_d94cca534f5081918161aad3beed24d1&account_id=personal).

**WEB-024.** Weighted covariance separates geometric, variance and energy shares; neither a universal 2/3 split nor the proposed cold remainder follows. **Disposition:** Non-uniqueness and failed fraction. [Original source](https://chatgpt.com/library?file_id=libfile_69266c0b050c81918004d6aa8d02064e&account_id=personal).

**WEB-025.** Full matrix normal/pair dynamics supplies action and energy accounting; accessibility can change with zero inter-mode transfer. **Disposition:** Derived transport identity. [Original source](https://chatgpt.com/library?file_id=libfile_634369b88a9881919153dd1690f5a551&account_id=personal).

**WEB-026.** A normalized Gaussian preparation and squeezed history are explicit; full matrix ordering and negative required background pressure are retained. Source match fails. **Disposition:** Corrected matrix-state control. [Original source](https://chatgpt.com/library?file_id=libfile_b59d10651e0c81918c106671e0752203&account_id=personal).

**WEB-027.** Density and pressure fix K and V on the adopted history; the response coefficient C2 and intrinsic sound speed remain independent. **Disposition:** Conditional coarse action. [Original source](https://chatgpt.com/library?file_id=libfile_9893761b855481918c52ab473ecad291&account_id=personal).

**WEB-028.** Joint lapse-expansion susceptibility and contact give a rank-one matrix with a fixed-expansion null direction; its spatial matching remains conditional. **Disposition:** Derived stationary response. [Original source](https://chatgpt.com/library?file_id=libfile_43c98cf2b62081919dea4074bae74957&account_id=personal).

**WEB-029.** Expansion density-momentum cancellation, matter-inclusive equations, single-clock stability controls and causal feedback are checked. **Disposition:** Derived constraint system. [Original source](https://chatgpt.com/library?file_id=libfile_564c0ae6faf8819188200b3419c9ca70&account_id=personal).

**WEB-030.** Fixed-expansion projection isolates compression. A counterexample family proves that background and expansion data cannot select physical C2. **Disposition:** Derived matching protocol. New calculation delivered with this revision.

# Appendix B. Notation and units

| Symbol | Meaning | Unit or distinction |
|---|---|---|
| $\epsilon_I$ | Unprojected NETP floor | Energy density; not automatically metric density. |
| $\rho_I,p_I$ | Metric background density and pressure | Energy density in $c=1$ notation. |
| $\alpha_I$ | Floor / present critical energy density | Dimensionless. |
| $\alpha_{\rm conf}$ | Earlier conformal control coupling | Dimensionless but unrelated to alpha-I. |
| $N=\ln a$ | E-fold time | Dimensionless; not a covariance matrix. |
| $n$ | Lapse in the metric-response experiment | Dimensionless; not a particle density here. |
| $Q_j$ | Canonical coarse coordinate | Representation dependent; not a partition function. |
| $\varrho,\mathcal Z$ | State density operator, partition function | Trace-one operator versus scalar normalizer. |
| $\mathsf N,\mathsf M$ | Full normal and pair covariance | Matrices; block indices retained. |
| $q$ or $u$ in native spectra | Internal labels | Not physical spatial k unless identified. |
| $\kappa=k/a$ | Physical spatial wavenumber | Inverse length; frequency in $c=1$ units. |
| $\tau,\pi$ | Clock and clock perturbation | Time. |
| $\mathcal K,\mathcal V,\mathcal C_2,\mathcal A$ | Coarse action coefficients | Energy density. |
| $\mathcal B$ | Expansion-trace response coefficient | Energy density times time squared. |
| $\mathcal C_{vJ}$ | Diagnostic mixed coefficient | Energy density times time. |
| $\Delta_I$ | Clock-rest density source | $\delta\rho_I-3Hq_I$, not a density contrast. |
| $\Phi,\Psi$ | Metric scalar potentials | Dimensionless here; distinct from internal varphi. |
| $V_{\rm cell}$ | Proper volume | Distinct from potential coefficient $\mathcal V$. |
| $A_h,B_h$ | Homogeneous ODE integration constants | Distinct from action coefficients and spectral matrices. |

# Appendix C. ODE and response conventions

For any recovered linear second-order equation $y''+p(x)y'+q(x)y=s(x)$ with independent homogeneous solutions $y_1,y_2$, the causal solution is

$$
y(x)=A_hy_1(x)+B_hy_2(x)+\int_{x_i}^{x}
\frac{y_1(u)y_2(x)-y_2(u)y_1(x)}{W(u)}s(u)\,du,
$$
$$
W=y_1y_2'-y_1'y_2,\qquad W'=-pW.
$$

The constants encode initial data, not new density components. The forcing and physical clock determine the particular solution. WEB-002/008 retain their explicit matter-era, dust-plus-constant-background, resonance and coupled-growth cases. Revision 17 does not merge a homogeneous integration constant with a response coefficient or treat a convenient particular solution as a state-selection law.

For response spectra the convention is $e^{-i\omega t}$ with retarded denominators using $\omega+i0^+$. A finite numerical regulator is labelled as such. A slowly varying background still requires phase history, full covariance evolution, and appropriate contact/end-point terms; replacing those with a cosine at a single instantaneous frequency is an approximation whose domain must be tested.

# Appendix D. External foundations and internal provenance

**E1.** G. Gubitosi, F. Piazza and F. Vernizzi, “The Effective Field Theory of Dark Energy,” JCAP 02 (2013) 032. [arXiv:1210.0201](https://arxiv.org/abs/1210.0201). Used for the established distinction between background and quadratic response operators, not as evidence that a particular IHD state realizes them.

**E2.** C. Weedbrook et al., “Gaussian Quantum Information,” Reviews of Modern Physics 84 (2012) 621. [arXiv:1110.3234](https://arxiv.org/abs/1110.3234). Covariance, uncertainty and symplectic conventions. The WEB source-state tests are separate calculations.

**E3.** B. L. Hu and E. Verdaguer, “Stochastic Gravity: Theory and Applications,” Living Reviews in Relativity 11 (2008) 3. [arXiv:0802.0658](https://arxiv.org/abs/0802.0658). Stress expectation, response and noise framework. A noise covariance and a retarded susceptibility are different objects.

**E4.** N. Arkani-Hamed, H.-C. Cheng, M. A. Luty and S. Mukohyama, “Ghost Condensation and a Consistent Infrared Modification of Gravity,” JHEP 05 (2004) 074. [arXiv:hep-th/0312099](https://arxiv.org/abs/hep-th/0312099). Context for the quartic-dispersion and gravitational Jeans diagnostic; no identification of IHD with that model is asserted.

**E5.** C.-P. Ma and E. Bertschinger, “Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges,” Astrophysical Journal 455 (1995) 7. [arXiv:astro-ph/9506072](https://arxiv.org/abs/astro-ph/9506072). Standard scalar perturbation context; the sign and momentum conventions in this revision are explicitly declared above.

Internal provenance is carried by Appendix A and `source_catalogue.json`, including the corrected WEB-026 version. The retrieved registry snapshot records the reviewed legacy boundary. The recovered earlier-revision package contains 10.2, 12, 13, 13.3, 14.3 and 15.1. Revision 15.5 and the registry are also represented by the exact returned text snapshots read for this revision. A secondary registry report about a later source is not labelled as a fresh direct read of that source.
