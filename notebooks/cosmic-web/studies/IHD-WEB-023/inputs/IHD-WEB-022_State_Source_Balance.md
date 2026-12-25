# IHD-WEB-022 — Expansion, decoherence and the source balance

11 December 2026 · Continuation after the revision/tool recovery · Rev16.3 pending

**Result.** The existing canonical-mode dictionary faces two distinct matching conditions. Holding its energy density constant while reproducing the adopted IHD density dressing requires a positive net canonical energy input, after the already derived geometric work is included. On the active background at z=0, the necessary lower bound is approximately **2.99683 H epsilon_I**. Pure number dephasing supplies zero canonical energy input and cannot provide that repair. Even allowing an energy supply, an instantaneously unsqueezed state that matches the density has **p/rho≈+0.33715**, whereas the adopted source requires **p/rho≈−0.99783**.

These are conditional constraints on the finite canonical source identification inherited from MEM-005. They do not establish the physical IHD mode measure or exclude every possible state/source construction. We also derive the resolved–unresolved covariance exchange term and verify its energy accounting using the existing SPR-003 diagnostic. It gives a concrete place for the missing exchange without requiring a nonzero mean field or a literal particle population.

No calibration is changed, no abundance is fitted, and shear remains paused.

Here rho_I is the homogeneous IHD background term. The clustered component's pressure and lensing response require a separate perturbation calculation from the same completed source.

## 1. Assumptions and the recovered starting point

Reuse the MEM-003/005 homogeneous action and its fixed canonical mode convention:

$$
S_Q=\frac12\sum_q\int dt\,{\cal N}
\left[({\cal D}Q_q)^2-F_q(a,H)Q_q^2\right],
\quad {\cal D}={\cal N}^{-1}\partial_t,\quad
H={\cal D}\ln a,\quad V=V_ca^3.
$$

The lapse is denoted by script N to distinguish it from the e-fold clock N=ln(a). Set the lapse to one after variation. Define

$$
X_q=\langle Q_q^2\rangle,\quad
Y_q=\tfrac12\langle Q_qP_q+P_qQ_q\rangle,\quad
Z_q=\langle P_q^2\rangle .
$$

The canonical state has zero first moments. Its covariance remains nonzero. For a quantum canonical mode, XZ−Y²≥hbar²/4; a classical covariance requires positivity without the quantum lower bound. The uncertainty convention follows the standard covariance formalism [E1], with [Q,P]=i hbar here. Gaussianity is not required for the second-moment equations of a quadratic Hamiltonian.

The candidate dispersion is

$$
u_q=(\kappa_q/a)^2,\qquad F_q=u_q+\frac{W(H)}{u_q},
\qquad W=e_0^2H^2+rH^4 .
$$

Here u has units s^-2, W has units s^-4 and e0 has units s^-1. In the active homogeneous running-scale identification,

$$
E_*^2=4\hbar^2H_0^2(\alpha_I+{\cal E}^2),\qquad
e_0^2=4\alpha_I H_0^2,\quad r=4,\quad {\cal E}=H/H_0 .
$$

This implements Rev14.11. In this study e0 is inherited from the adopted background for a consistency test, not independently derived from microscopic data. MEM005's separate numerical benchmark used e0²=0.7; that old benchmark is preserved and is not being retroactively relabeled.

The proof below assumes fixed comoving mode labels and weights, V=Vc a³, positive unsubtracted covariance, a common W(H), and the displayed stress functional. A physical continuum measure, moving spectral support, reference subtraction, or extra interaction/clock stress can change the test and must be derived explicitly. The internal spectral coordinate is not automatically physical momentum.

## 2. Put state exchange into the existing equations

Allow a general covariance correction:

$$
\dot X_q=2Y_q+{\cal J}_{X,q},\qquad
\dot Y_q=Z_q-F_qX_q+{\cal J}_{Y,q},\qquad
\dot Z_q=-2F_qY_q+{\cal J}_{Z,q}.
$$

The J terms describe changes of second moments after a specified coarse-graining or interaction. They are not automatically particle-production rates. Arbitrary choices need not preserve covariance positivity or admit a physical quantum evolution.

The exact canonical energy budget is

$$
\epsilon_{\rm can}=\frac1{2V}\sum_q(Z_q+F_qX_q),
$$
$$
\boxed{\dot\epsilon_{\rm can}
=-3H\epsilon_{\rm can}
+\frac1{2V}\sum_q\dot F_qX_q
+{\cal Q}_{\rm can}},
\qquad
\boxed{{\cal Q}_{\rm can}
=\frac1{2V}\sum_q({\cal J}_{Z,q}+F_q{\cal J}_{X,q})}.
$$

The geometric work term is already present. Calling expansion an energy reservoir does not supply another arbitrary copy of it. Qcan has units J m^-3 s^-1; its sign convention is positive input into the retained canonical sector.

There is an additional source-accounting issue. Keep the inherited metric operators explicit:

$$
\rho_Q=\frac1{2V}\sum_q[Z_q+(F_q-HF_{q,H})X_q],
$$
$$
p_{\rm op}=\frac1{6V}\sum_q
\left[(-aF_{q,a}+\dot F_{q,H})X_q+2F_{q,H}Y_q\right].
$$

With a general J, these operators obey

$$
\boxed{\dot\rho_Q+3H(\rho_Q+p_{\rm op})
=\frac1{2V}\sum_q[{\cal J}_{Z,q}
+(F_q-HF_{q,H}){\cal J}_{X,q}]} .
$$

If one instead replaces 2Y by the full dot X inside the derivative-pressure expression, the pressure changes by

$$
p_{\rm der}-p_{\rm op}
=\frac1{6V}\sum_qF_{q,H}{\cal J}_{X,q},
$$

and its balance has Qcan on the right. These are different assignments when JX is nonzero. An interaction/clock action must decide the complete stress; one cannot switch assignments merely to obtain the desired conservation equation. For momentum-only forcing, JX=0, the distinction disappears.

This closes a bookkeeping gap: appending a decoherence or relaxation term to covariance evolution while leaving every stress formula implicitly unchanged is not a complete source model.

## 3. A necessary power bound from simultaneous floor and density matching

Test the particular MEM005 identification

$$
\epsilon_{\rm can}=\epsilon_I=\text{constant}>0,\qquad
\rho_Q=\epsilon_I F_I,\qquad
d_F=1-F_I .
$$

The adopted IHD background fixes FI; it is not a new parameter:

$$
F_I=1-\frac{\operatorname{artanh}\Delta+\Delta}{L_{\log}},\qquad
\Delta^2=\frac{\alpha_I}{\alpha_I+{\cal E}^2}.
$$

Introduce three nonnegative moments:

$$
{\cal U}=\frac1{2V}\sum_q u_qX_q,\qquad
{\cal B}=\frac1{2V}\sum_q \frac{X_q}{u_q},\qquad
{\cal K}=\frac1{2V}\sum_qZ_q .
$$

Then

$$
\epsilon_{\rm can}={\cal K}+{\cal U}+W{\cal B},\qquad
\epsilon_{\rm can}-\rho_Q=HW_H{\cal B}=\epsilon_I d_F .
$$

Because dot u=−2Hu and dot H=−epsilon_H H²,

$$
\frac1{2V}\sum_q\dot F_qX_q
=-2H{\cal U}+(-\epsilon_HH^2W_H+2HW){\cal B}.
$$

Substitute this into the constant-floor condition:

$$
\boxed{\frac{{\cal Q}_{\rm required}}{H\epsilon_I}
=3+2\frac{\cal U}{\epsilon_I}
+d_F(\epsilon_H-\chi_W)},\qquad
\chi_W=\frac{2W}{HW_H}.
$$

For e0²,r≥0 and W>0, 1/2≤chi_W≤1. Positivity gives

$$
0\le\frac{\cal U}{\epsilon_I}
\le 1-\frac{\chi_Wd_F}{2}.
$$

Therefore the necessary moment envelope is

$$
\boxed{
3+d_F(\epsilon_H-\chi_W)
\ \le\
\frac{{\cal Q}_{\rm required}}{H\epsilon_I}
\ \le\
5+d_F(\epsilon_H-2\chi_W)}.
$$

On an expanding, non-increasing-H branch with 0<dF<1, the lower bound exceeds 2. The tested adopted branch satisfies these assumptions throughout 0≤z≤3. Quantum uncertainty and a fixed physical mode support can tighten the envelope; its endpoints are not claims of dynamically reachable states.

**Consequence:** closed canonical evolution, or redistribution with zero total canonical energy moment, cannot maintain both the stationary floor and the adopted density dressing in this candidate. This result does not depend on choosing a spectral width, abundance or decoherence coefficient.

## 4. Why pure dephasing does not supply the missing energy

As an exact control, take the instantaneous oscillator number operator n and the completely positive dephasing generator

$$
\left.\dot\rho\right|_{\rm deph}
=-\frac{\kappa_{\rm d}}2[n,[n,\rho]],\qquad\kappa_{\rm d}\ge0 .
$$

The induced covariance terms are

$$
{\cal J}_X=\kappa_{\rm d}(Z/F-X),\qquad
{\cal J}_Y=-2\kappa_{\rm d}Y,\qquad
{\cal J}_Z=\kappa_{\rm d}(FX-Z).
$$

Consequently JZ+F JX=0 exactly. Energy changes caused by dot F are still counted in the preceding geometric-work term. A number-basis element rho_mn decays at kappa_d(m−n)²/2; pair coherence <a²> decays at 2 kappa_d. Thus kappa_d cannot be equated automatically with the IHD macro gamma_I or an M2 amplitude rate.

This channel generally does not preserve Gaussianity, although its displayed second-moment equations are exact. The finite Fock-space check uses a zero-mean state supported on |0> and |2>, safely below the cutoff. Coherence decays while the canonical energy remains constant at fixed geometry.

Dephasing can still change a metric-weighted moment of a squeezed state. That fact is not the required nonzero canonical energy input, and it does not remove the interaction-stress obligation in section 2.

The recovered accessibility partition remains

$$
F_C=fC_\gamma,\quad f_1=f(1-C_\gamma),\quad g=1-f,\quad
C_\gamma=e^{-\int\gamma_I\,dN},
$$
$$
\boxed{f_1'=f\gamma_I C_\gamma+f'(1-C_\gamma)} .
$$

On the adopted homogeneous branch, f'=Delta epsilon_H/Llog. The code checks partition and derivative conservation with the archived gamma_I=29/[50 ln(24)] as a labeled clock control. Neither f1 nor gamma_I is identified with an energy density, a missing-mass fraction or Qrequired.

## 5. Pressure is a separate necessary condition

For the instantaneously unsqueezed class, Yq=0 and Zq=Fq Xq for every mode. Density matching fixes the same moment B, while

$$
\frac{\cal U}{\epsilon_I}=\frac12-\frac{\chi_Wd_F}{2}.
$$

The inherited metric stress gives

$$
\boxed{\frac{p_{\rm op}}{\epsilon_I}
=\frac13\left[1+2d_F(1-\chi_W)
-\epsilon_Hd_F\zeta_W\right]},\qquad
\zeta_W=\frac{HW_{HH}}{W_H}.
$$

For the active running scale,

$$
\chi_W=\frac{\alpha_I+{\cal E}^2}{\alpha_I+2{\cal E}^2},\qquad
\zeta_W=\frac{\alpha_I+6{\cal E}^2}{\alpha_I+2{\cal E}^2}.
$$

The adopted conserved source instead requires

$$
p_I=-\epsilon_IF_I-\frac{\epsilon_I}{3}F_I',\qquad
w_I=-1-\frac{F_I'}{3F_I}.
$$

At z=0:

| Necessary quantity | Value |
|---|---:|
| FI | 0.9809739087 |
| Lower required Q/(H epsilon_I) | 2.9968290249 |
| Upper moment-envelope value | 4.9848345500 |
| Unsqueezed-class required Q/(H epsilon_I) | 3.9848345500 |
| Unsqueezed p/rho | +0.3371465350 |
| Adopted IHD p/rho | −0.9978256307 |

The unsqueezed expression remains positive over 0≤z≤3, while the adopted wI stays below −0.99. These are background consistency calculations, not observed pressure measurements.

An overall positive amplitude cancels from the comparison. Merely increasing variance does not repair this pressure mismatch. General Q–P correlations, interaction/clock stress, a different physical measure or a different NETP dictionary require their own calculation; they are outside this excluded class.

## 6. A concrete exchange term from unresolved covariance

The already developed covariance formalism supplies a constructive next object. In a fixed canonical split into retained variables r and unresolved variables u, let

$$
\dot z=Az,\qquad
\Sigma=\begin{pmatrix}\Sigma_r&C\\C^T&\Sigma_u\end{pmatrix}.
$$

Projecting the full quadratic dynamics gives

$$
\dot\Sigma_r=A_{rr}\Sigma_r+\Sigma_rA_{rr}^T+{\cal J}_r,\qquad
\boxed{{\cal J}_r=A_{ru}C^T+CA_{ru}^T}.
$$

If the retained Hamiltonian is Hr=r^T Gr r/2, the exchange part of its energy-density derivative is

$$
\boxed{{\cal Q}_r=\frac1{2V}\operatorname{Tr}(G_r{\cal J}_r)}.
$$

This is energy transfer through cross-covariance; all field means can remain zero. It specifies what must be calculated instead of inserting an unexplained population source. For a time-dependent coarse-graining map, its derivative contributes additional terms. Eliminating unresolved components also retains the memory and initial-data terms already derived in WEB017.

For a full quadratic Hamiltonian with an off-diagonal block Gru, interaction energy is

$$
E_{\rm int}=\operatorname{Tr}(G_{ru}C^T).
$$

At fixed geometry and fixed Hamiltonian,

$$
\dot E_r+\dot E_u+\dot E_{\rm int}=0 .
$$

In particular, it is generally wrong to set Qr=−Qu while omitting the interaction term. Expanding geometry adds the corresponding work and metric variations.

We verify these identities using the unchanged stable SPR003 two-field diagnostic at k=1, with its recorded coupling and a declared product covariance. Its resolved energy changes, its total energy is conserved and its quantum covariance remains admissible. This demonstrates the accounting mechanism. It does not derive the native IHD coupling, provide the required cosmological input power, or reverse SPR003's incomplete matching status.

## 7. Physical measure and next finite target

The fixed-comoving-cell test must not be confused with a theorem about every NETP representation. For explicit changing quadrature weights wq(t),

$$
\epsilon=\frac1{2V}\sum_qw_q(Z_q+F_qX_q),
$$

the budget additionally contains

$$
{\cal Q}_{\rm measure}
=\frac1{2V}\sum_q\dot w_q(Z_q+F_qX_q),
$$

and a moving integration domain has its boundary-flux term. Changing the metric dependence of that measure also changes the stress variation. A prescribed weight chosen to cancel the deficit is an inverse construction, not an independent physical derivation.

The unprojected Gamma Energy Floor and an accessible portion of it are distinct in Rev9.1. Moving an accessibility gate, or changing fC versus f1, does not by itself create energy in the total unprojected trace.

The next finite calculation should therefore use the existing full covariance and metric-response tools to obtain **the resolved/unresolved coupling and its interaction stress under a declared physical mode measure**. It must pass:

1. The constant-floor energy balance, including geometric work and any derived measure/boundary terms.
2. The adopted density and pressure together, with all assigned exchange terms accounted for.
3. Covariance admissibility and total conservation before a finite-k growth/lensing or shear extension.

This keeps the work coarse-grained. No literal particle population or new measured normalization is assumed. The result tells us which quantities the next model must actually compute and rules out repairing this particular dictionary solely by tuning decoherence.

## Verification and reproducibility

The runnable script reuses unmodified copies of IHDBackground, AccessibilityDispersion/mode_stress and the SPR003 LocalParent. It verifies seven symbolic identities, an independent finite directional derivative of the metric density, exact finite-density-matrix dephasing, admissible covariance fixtures for the power envelope, direct stress evaluation for the unsqueezed pressure, partition conservation and a coupled-system exchange control.

Numerical evidence and tolerances are in results.json. The complete historical 212-test suite is not recounted or rerun as new work. This study uses the existing active parameters H0=67.8134755, Omega_m0=0.307546469 and Omega_r0=0.00009. Llog=73.947406464 gives alpha_I=0.7057919938836978 through the existing normalization solver; the last-digit difference from rounded-L snapshots is documented precision provenance.

Run:

~~~bash
python state_source_balance.py
~~~

The executed Python notebook, two separate figures, CSV outputs, source-control excerpts, dependency versions and hashes accompany this note. Passing checks validate the stated calculations, not empirical IHD confirmation.

## Sources and disposition

- [MEM005](https://chatgpt.com/library?file_id=libfile_860b1e0672ac8191ba6bbd6a1be77e67&account_id=personal), sections 1–2: candidate dictionary, action-derived stress, source-matching conditions and expanding benchmark.
- [Rev14.11](https://chatgpt.com/library?file_id=libfile_251572aa19588191a82762d55c61fc53&account_id=personal): controlling running dressed scale.
- [WEB012](https://chatgpt.com/library?file_id=libfile_f6c56b37facc819185a0a28094d2ca7e&account_id=personal): geometric work, stress split and covariance dynamics.
- [WEB017](https://chatgpt.com/library?file_id=libfile_3ee0de80ca9c8191ab4f53771d0e03d9&account_id=personal): covariance normalization, projected memory and retained initial-data terms.
- [SPR003](https://chatgpt.com/library?file_id=libfile_ba04f4fa3f288191ac6c6bcfe9b847df&account_id=personal): unchanged local diagnostic and limits.
- [Current recovery report](https://chatgpt.com/library?file_id=libfile_d9493fb525b08191971a91d4aaa726c8&account_id=personal): governing revision sequence and WEB021 corrections.
- [E1: Weedbrook et al., Gaussian Quantum Information](https://arxiv.org/pdf/1110.3234), section II.A: covariance and uncertainty conventions. The IHD matching bounds and exchange audit here are independently calculated, not attributed to that review.

Rev16.3 is pending upload and has not been presumed to agree or disagree. This note is a dated conditional result. The parent physical-source and finite-k closure obligations remain open.
