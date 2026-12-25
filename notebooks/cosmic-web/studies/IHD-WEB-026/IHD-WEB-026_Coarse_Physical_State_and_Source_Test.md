# IHD-WEB-026 — A coarse physical state and its source test

Continuation of WEB-025 · Information Horizon Dynamics · Rev16.3 not incorporated

Matrix and notation correction: the full multimode covariances and the required negative background pressure are made explicit below. The scalar squeezing formulas remain valid only for uncoupled single-mode entries; the failed trial-state pressure has not been relabeled as a background prediction.

## Result and status

We define and execute an explicit **zero-mean, dynamically squeezed Gaussian candidate** for the effective information degrees of freedom. Its initial spectral weights follow from a stated maximum-entropy principle and one energy constraint, rather than from a profile chosen to produce a desired fraction. Its subsequent covariance, two-time correlations, reduced state and retarded response follow from the recovered quadratic action.

This is a mathematically admissible physical state of that conditional effective system. It is **not yet a unique cosmological state selected by IHD**. The entropy principle is an added inference postulate; the physical mode content, density measure, initial preparation and complete interaction/metric action still require identification. No initial temperature, mode count or energy is inferred from a target 2/3 fraction.

The source test is decisive within the inherited dictionary: instantaneous thermal equilibrium cannot repair the background pressure mismatch. The evolving squeezed state is a well-defined alternative state history, but the finite example also fails to reproduce the adopted stationary floor. A normalized state and a correct cosmological source are separate requirements.

## 1. What the state describes

Following Rev9.1 as recovered in WEB-017, use coarse information fluctuations, not a newly assumed gas of conserved particles. In a specified finite canonical mode algebra let

\[
z=(Q_1,\ldots,Q_m,P_1,\ldots,P_m)^T,\quad
[z_a,z_b]=i\hbar J_{ab},\quad
\langle z\rangle=0,
\]

\[
\hat H_I=\tfrac12 z^TGz,\qquad
G=\begin{pmatrix}F&0\\0&I\end{pmatrix},\qquad F>0.
\]

This is the same MEM conditional canonical action used in WEB-025, with no a³ multiplier in the canonical kinetic term. Independent real modes are counted once. For now the physical cell and list of modes are inputs to the effective theory; internal q labels have not thereby become physical three-dimensional Fourier momenta.

These objects must remain distinct:

| Object | Definition and role |
|---|---|
| \(\hat Q_j\) | A canonical coarse field coordinate; neither a probability nor a partition function |
| \(\varrho\) | The full density operator on the canonical mode Hilbert space; positive, trace one |
| \(\mathcal Z_i\) | The scalar partition function normalizing the initial candidate density operator |
| \(\Sigma\) | Symmetrized phase-space covariance; \(\Sigma_{ab}=\langle\{z_a,z_b\}\rangle/2\) |
| \(N_I^{\rm can}\) | A candidate covariance-density operator entering the energy trace; generally not trace one |

For the quantum realization, admissibility requires

\[
\boxed{\Sigma+\frac{i\hbar}{2}J\succeq0.}
\]

A centered Gaussian state is completely specified by this covariance [1]. Its normalized Wigner function is

\[
W_\Sigma(z)=\frac{\exp[-z^T\Sigma^{-1}z/2]}{(2\pi)^m\sqrt{\det\Sigma}}.
\]

The quantum commutator is a declared realization, not a result obtained merely from a positive classical PSD. A classical Gaussian model uses covariance positivity without the quantum lower bound. The high-temperature formulas below give its usual quadratic maximum-entropy limit.

## 2. State selection: maximize entropy once, at the initial preparation

Choose an initial hypersurface \(t_i\), a positive initial Hamiltonian \(H_i\), and a specified mean canonical energy \(\mathcal E_i\). With no additional established charges or spectral constraints, maximize

\[
S(\varrho)=-k_B\operatorname{Tr}(\varrho\ln\varrho)
\]

subject to \(\operatorname{Tr}\varrho=1\) and \(\operatorname{Tr}(\varrho H_i)=\mathcal E_i\). Variation of
\(S/k_B-\lambda(\operatorname{Tr}\varrho-1)-\beta(\operatorname{Tr}\varrho H_i-\mathcal E_i)\)
gives

\[
\boxed{\varrho_i=\frac{e^{-\beta_i H_i}}{\mathcal Z_i},\qquad
\mathcal Z_i=\operatorname{Tr}_{\rm Fock}e^{-\beta_i H_i}.}
\]

This is the maximum-entropy inference prescription [2], not a demonstration that expansion thermalizes the information sector. No chemical potential is introduced because no additional conserved particle-number constraint has been established. If independent conserved charges or measured spectral moments are known, they must be included as constraints, yielding a generalized Gibbs state rather than silently discarding that information.

The normalized exponential is a density operator, not the partition function itself: \(\operatorname{Tr}_{\mathcal H}\varrho_i=1\), whereas \(\mathcal Z_i=\operatorname{Tr}_{\mathcal H}e^{-\beta_iH_i}\) is a scalar. The \(i\) on \(\varrho_i\) labels the initial time; the mode label on \(\hat Q_i\) has a different role.

For any other state with the same finite energy,

\[
\boxed{D(\varrho\Vert\varrho_i)
=\frac{S(\varrho_i)-S(\varrho)}{k_B}\ge0.}
\]

This proves maximality and uniqueness under the stated constraints when \(\beta_i>0\). Parity of the quadratic Hamiltonian gives zero first moments. The maximization is performed at initialization; repeated resetting to instantaneous Gibbs states would add new dynamics and an energy/entropy exchange mechanism.

### Normalization and spectral weights

Diagonalize \(F_i\), with \(\omega_j>0\), \(E_j=\hbar\omega_j\). Then

\[
\mathcal Z_i=\prod_j\frac1{2\sinh(\beta_i E_j/2)},\qquad
\boxed{\mu_j=\frac12\coth\!\left(\frac{\beta_i E_j}{2}\right).}
\]

In the initial normal-mode basis,

\[
\boxed{X_j=\frac{\hbar\mu_j}{\omega_j},\quad
Z_j=\hbar\mu_j\omega_j,\quad Y_j=0.}
\]

The matrix form is \(X=\hbar\Omega^{-1}\coth(\beta_i\hbar\Omega/2)/2\),
\(Z=\hbar\Omega\coth(\beta_i\hbar\Omega/2)/2\), \(C=0\), with \(\Omega=\sqrt F\).

The energy fixes \(\beta_i\) through

\[
\boxed{\mathcal E_i=\frac12\sum_jE_j\coth(\beta_i E_j/2),}
\qquad
\frac{d\mathcal E_i}{d\beta_i}
=-\frac14\sum_jE_j^2\operatorname{csch}^2(\beta_i E_j/2)<0.
\]

Thus a unique positive \(\beta_i\) exists for every \(\mathcal E_i>\tfrac12\sum_jE_j\). Equality is the zero-temperature ground-state limit. An energy below that retained quantum minimum is incompatible with this unsubtracted finite-mode prescription. A different reference subtraction must be specified and carried through the stress, not introduced only to make this equation soluble.

\(\beta_i\) has units J⁻¹. It can be written \(1/(k_BT_i)\) for a thermal interpretation, but its use as an inference multiplier does not establish an actual cosmological reservoir temperature. In the classical Gaussian limit \(\Sigma_i=\beta_i^{-1}G_i^{-1}\), \(\mu_j\simeq1/(\beta_i E_j)\), and \(\mathcal E_i=m/\beta_i\).

### Connection to the NETP

The inherited canonical candidate is

\[
N_I^{\rm can}=\frac1{2\hbar V}
\left(\sqrt\Omega X\sqrt\Omega+\Omega^{-1/2}Z\Omega^{-1/2}\right),
\quad
\epsilon_{\rm can}=\operatorname{Tr}(E_A N_I^{\rm can}).
\]

Initially this becomes

\[
\boxed{N_I^{\rm can}(t_i)=\frac1{2V_i}\coth\!\left(\frac{\beta_i E_A}{2}\right),\qquad
V_i\epsilon_{\rm can}(t_i)=\mathcal E_i.}
\]

For a continuum, replace the sum by the actual physical mode measure, including degeneracies once. Normalizing \(\operatorname{Tr}\varrho=1\) does not determine modes per unit volume. Adjusting the cell or mode count until the source matches a desired abundance would therefore be a fit, not a derived normalization. The present result fixes the state weights **once that mode content and measure are supplied**.

The initial-state hypothesis has a concrete consistency test: for nonvacuum mode weights,

\[
\boxed{\beta_j=\frac1{E_j}
\ln\!\left(\frac{\mu_j+1/2}{\mu_j-1/2}\right)}
\]

must give the same value for every unconstrained initial mode. This can fail; the maximum-entropy hypothesis is not protected by redefining a separate temperature for each mode.

## 3. The physical state after expansion is generally squeezed

Let \(S(t,t_i)\) be the symplectic fundamental matrix of the recovered equations,

\[
\dot S=JG(t)S,\quad S(t_i,t_i)=I.
\]

Then the full state and covariance are

\[
\boxed{\varrho(t)=U_g(t,t_i)\varrho_iU_g^\dagger(t,t_i),\qquad
\Sigma(t)=S(t,t_i)\Sigma_iS(t,t_i)^T.}
\]

This is an explicit candidate state history. It preserves zero means and quantum admissibility. For the closed quadratic system its symplectic eigenvalues and von Neumann entropy are conserved, even though instantaneous occupation-like weights and energy can change.

### Full matrix form, before any single-mode reduction

With \(\hat a\) the column of annihilation operators in a specified canonical basis, retain every mode and internal index:

\[
\mathsf N_{ij}=\tfrac12\langle\hat a_i\hat a_j^\dagger+\hat a_j^\dagger\hat a_i\rangle,
\qquad \mathsf M_{ij}=\langle\hat a_i\hat a_j\rangle,
\qquad \mathsf N^\dagger=\mathsf N,\quad\mathsf M^T=\mathsf M.
\]

\(\mathsf N\) and \(\mathsf M\) are matrices. When \(j\) labels one canonical mode, \(\mathsf N_{jj}\) and \(\mathsf M_{jj}\) are scalar entries. When \(j\) labels a band or multiplet, they are matrix blocks; the internal indices must be retained. A single scalar squeezing formula does not describe such a general block.

Write the canonical evolution as

\[
\hat a(t)=\mathsf U\hat a_i+\mathsf V\hat a_i^\dagger,
\quad
\mathsf U\mathsf U^\dagger-\mathsf V\mathsf V^\dagger=I,
\quad
\mathsf U\mathsf V^T=\mathsf V\mathsf U^T,
\]

where \(\hat a_i^\dagger\) here means the column of creation operators. The Bogoliubov coefficient matrix \(\mathsf U\) is distinct from the Hilbert-space unitary \(U_g\). Introduce the symmetrized doubled covariance

\[
\mathcal V_0=\begin{pmatrix}\mathsf N_0&\mathsf M_0\\\mathsf M_0^\dagger&\mathsf N_0^T\end{pmatrix},
\quad
\mathcal B=\begin{pmatrix}\mathsf U&\mathsf V\\\mathsf V^*&\mathsf U^*\end{pmatrix}.
\]

Expanding \(\mathcal V(t)=\mathcal B\mathcal V_0\mathcal B^\dagger\) gives the general result:

\[
\boxed{\begin{aligned}
\mathsf N={}&\mathsf U\mathsf N_0\mathsf U^\dagger
+\mathsf V\mathsf N_0^T\mathsf V^\dagger
+\mathsf U\mathsf M_0\mathsf V^\dagger
+\mathsf V\mathsf M_0^\dagger\mathsf U^\dagger,\\
\mathsf M={}&\mathsf U\mathsf M_0\mathsf U^T
+\mathsf V\mathsf M_0^\dagger\mathsf V^T
+\mathsf U\mathsf N_0\mathsf V^T
+\mathsf V\mathsf N_0^T\mathsf U^T.
\end{aligned}}
\]

For the initial thermal candidate expressed in its own normal-mode basis, \(\mathsf M_0=0\), \(\mathsf N_0=D=\operatorname{diag}(\mu_j)\), and therefore

\[
\boxed{\mathsf N=\mathsf U D\mathsf U^\dagger+\mathsf V D\mathsf V^\dagger,
\qquad
\mathsf M=\mathsf U D\mathsf V^T+\mathsf V D\mathsf U^T.}
\]

The ordering is essential: generally \([D,\mathsf U]\ne0\) and \([D,\mathsf V]\ne0\). These expressions cannot be replaced by scalar hyperbolic functions of separate mode weights without the corresponding decoupling assumptions.

For comparison with real covariance propagation, in \(\hbar=1\) units define

\[
T_\Omega=\frac1{\sqrt2}\begin{pmatrix}
\sqrt\Omega&i\Omega^{-1/2}\\\sqrt\Omega&-i\Omega^{-1/2}
\end{pmatrix},\qquad
\mathcal B=T_{\Omega(t)}S(t,t_i)T_{\Omega_i}^{-1}.
\]

This converts the real canonical evolution to the complex matrix coefficients without choosing independent squeezing phases by hand.

### Single-mode reduction and its sign convention

For an uncoupled native mode, a useful physical parameterization is

\[
\begin{aligned}
X_j&=\frac{\hbar\mu_j}{\omega_j}
[\cosh(2r_j)-\cos\theta_j\sinh(2r_j)],\\
Z_j&=\hbar\mu_j\omega_j
[\cosh(2r_j)+\cos\theta_j\sinh(2r_j)],\\
Y_j&=-\hbar\mu_j\sin\theta_j\sinh(2r_j).
\end{aligned}
\]

Equivalently,

\[
\boxed{\mathsf N_{jj}=\mu_j\cosh(2r_j),\qquad
\mathsf M_{jj}=-\mu_j e^{i\theta_j}\sinh(2r_j).}
\]

The invariant \(\mu_j\ge1/2\) fixes the initial mixedness; \(r_j\) and \(\theta_j\) describe squeezing and its phase. They are evolved by WEB-025's equations, not adjusted to the required mass. The exact identity

\[
X_jZ_j-Y_j^2=\hbar^2\mu_j^2
\]

makes admissibility transparent. The information state is therefore a distribution of correlated fluctuation amplitudes and momenta. A nonzero mean field or a literal population of transient particles is unnecessary for this effective description.

This reduction uses \(\mathsf U_{jj}=\cosh r_j\), \(\mathsf V_{jj}=-e^{i\theta_j}\sinh r_j\) and no intermode mixing. The minus sign in \(\mathsf M_{jj}\) is consequently a squeezing-phase convention. Replacing \(\theta_j\) by \(\theta_j+\pi\) while changing that convention consistently does not flip a physical pressure. Altering \(\mathsf M\) with the canonical basis and phase convention held fixed would instead alter the state.

### General Gaussian state versus an equilibrium ansatz

A centered normalizable mixed Gaussian state can also be written in dimensionless canonical coordinates \(\hat\xi\), with \([\xi_a,\xi_b]=iJ_{ab}\), as

\[
\varrho_K=\frac{\exp[-\tfrac12\hat\xi^T K\hat\xi]}{\mathcal Z[K]},
\quad
\mathcal Z[K]=\operatorname{Tr}_{\mathcal H}\exp[-\tfrac12\hat\xi^T K\hat\xi],
\quad K=K^T>0.
\]

The scalar partition function generates covariance through

\[
\boxed{\delta\ln\mathcal Z[K]=-\tfrac12\operatorname{tr}_{\rm modes}(\Sigma_\xi\,\delta K).}
\]

This follows from differentiating the exponential under the Hilbert-space trace and using trace cyclicity; it does not assume commuting matrices. The quantum covariance is generally not \(K^{-1}\). Setting \(K\) proportional to the physical Hamiltonian kernel is the extra thermal-equilibrium hypothesis. Neither normalization nor this Gaussian representation establishes that hypothesis for the expanding IHD sector. Pure Gaussian states occur as appropriate limiting cases.

The two-time unsymmetrized covariance is also fixed:

\[
\boxed{\langle z(t)z(s)^T\rangle
=S(t,t_i)\left(\Sigma_i+\frac{i\hbar J}{2}\right)S(s,t_i)^T.}
\]

It supplies the correlation functions for spectral and coherence observables. A nonstationary state requires a stated observation window or time-frequency prescription before being called a stationary PSD.

## 4. Retarded metric response with state weights now specified

For the same action, \(\delta A=J\delta G\). Holding the initial preparation fixed,

\[
\boxed{\delta\Sigma(t)=\int_{t_i}^{t}S(t,s)
[\delta A(s)\Sigma(s)+\Sigma(s)\delta A(s)^T]
S(t,s)^T\,ds.}
\]

A preparation that itself depends on the perturbation adds \(S(t,t_i)\delta\Sigma_iS(t,t_i)^T\); it must not be mixed with the retarded fixed-preparation experiment. The metric vertices still come from the action. Entropy maximization does not create a missing spatial coupling.

For the frozen initial thermal state, the WEB-018 normal channel now has known relative weights:

\[
\delta\mathsf N_{ij}(\omega_{\rm ext})
=\frac{(\mu_j-\mu_i)V_{ij}}
{\hbar(\omega_{\rm ext}+i0^+)-(E_i-E_j)}h(\omega_{\rm ext}),
\quad V_{ij}=\frac{\hbar\delta F_{ij}}{2\sqrt{\omega_i\omega_j}}
\]

where in this notation \(\delta F\) denotes the stiffness vertex per unit probe h. The pair and explicit metric-contact channels must also be included in the full stress.

The smooth static limit of WEB-017's slow two-mode kernel is now

\[
\boxed{R_{\rm slow}(0)
=\frac{\hbar\mu'(\omega)}{2\omega^2}
=-\frac{\beta_i\hbar^2}{8\omega^2}
\operatorname{csch}^2\!\left(\frac{\beta_i\hbar\omega}{2}\right).}
\]

It vanishes in the zero-temperature limit for this channel. This is a definite state-dependent residue, not an arbitrarily chosen difference of two mode weights. It applies to the frozen initial reference and the stated order of limits; the evolving squeezed state's response is given by the retarded matrix equation above.

The numerical response check reuses WEB-025's externally prescribed expansion stiffness probe, including the running E_* derivative. It compares a tangent equation, an independently integrated Volterra kernel and finite perturbations. It does not promote that probe to a self-generated native coupling or a completed finite-k lensing source.

## 5. Coarse graining defines a reduced state, not an arbitrary damping term

For a fixed division into retained R and unresolved U canonical modes,

\[
\boxed{\varrho_R(t)=\operatorname{Tr}_U\varrho(t).}
\]

This is a partial trace, not postselection on the accessibility gate. Moving a spectral gate is a different operation. The energy of unresolved modes and their interactions remains part of the full energy/stress budget.

Partition the full propagator as \(z_R(t)=S_{RR}z_{R,i}+S_{RU}z_{U,i}\). Then

\[
\begin{aligned}
\Sigma_R(t)={}&S_{RR}\Sigma_{R,i}S_{RR}^T
+S_{RU}\Sigma_{U,i}S_{RU}^T\\
&+S_{RR}\Sigma_{RU,i}S_{RU}^T
+S_{RU}\Sigma_{UR,i}S_{RR}^T.
\end{aligned}
\]

The initial cross terms are generally present for the Gibbs state of a coupled Hamiltonian. They are retained in the calculation.

Only for an initially factorized preparation with a fixed unresolved state does this become a Gaussian channel on arbitrary retained inputs. Writing \(X_c=S_{RR}\) and \(Y_c=S_{RU}\Sigma_{U,i}S_{RU}^T\), the symplectic identity yields

\[
\boxed{Y_c+\frac{i\hbar}{2}(J_R-X_cJ_RX_c^T)
=S_{RU}\left(\Sigma_{U,i}+\frac{i\hbar J_U}{2}\right)S_{RU}^T\succeq0.}
\]

This is the required quantum noise condition, with its noise inherited from an explicit state. It is not a license to assign an arbitrary pump or a Markov relaxation rate. The memory kernel obtained by eliminating unresolved variables remains the one derived in WEB-017; now its initial-state correlations have a stated candidate prescription.

The archived IHD decoherence survival example, \(C_\gamma=0.7764671\) over z = 3 to 0, retains its history/partition meaning. Multiplying every covariance by this factor is not a universal quantum decoherence map: applied to a vacuum covariance it gives an uncertainty-matrix eigenvalue of **−0.1117664** in \(\hbar=1\) units. A legitimate dephasing or reduced-state process must account for the covariance and noise it actually changes. The archived gamma is not fitted to the reduced-state entropy in this study.

## 6. The same physical state must pass the metric source test

For the conditional native homogeneous dispersion and unsubtracted finite measure,

\[
F_q=u_q+W/u_q,\quad u_q=(q/a)^2,\quad
W=4\alpha H^2+4H^4,
\]

the inherited action gives the full matrix expressions

\[
\boxed{\rho_Q=\frac1{2V}\operatorname{tr}[Z+(F-HF_H)X],\qquad
p_Q=\frac1{6V}\left[-\operatorname{tr}(aF_aX)
+\frac{d}{dt}\operatorname{tr}(F_HX)\right].}
\]

Here \(\Sigma=\left(\begin{smallmatrix}X&C\\C^T&Z\end{smallmatrix}\right)\) and, for the inherited canonical kinetic term, \(\dot X=C+C^T\). Partial derivatives of \(F(a,H)\) hold the other background argument fixed. In the native uncoupled basis these expressions reduce to

\[
\rho_Q=\frac1{2V}\sum_q[Z_q+(F_q-HF_{q,H})X_q],
\]

\[
p_Q=\frac1{6V}\sum_q[(-aF_{q,a}+\dot F_{q,H})X_q+2F_{q,H}Y_q].
\]

Thus a positive normalized state does not justify identifying \(\rho_Q\) with the positive canonical energy trace. The same state must satisfy the pressure and energy-exchange requirements as well.

### The required background pressure has a negative sign

For the retained background identification \(\rho_I=\epsilon_I F_I(a)\), with constant \(\epsilon_I\) and separate conservation, the continuity equation yields

\[
\dot\rho_I+3H(\rho_I+p_I)=0
\quad\Longrightarrow\quad
\boxed{p_I=-\epsilon_I\left(F_I+\frac{F_I'}3\right),\qquad
w_I=-1-\frac{F_I'}{3F_I},\quad {}'=\frac{d}{d\ln a}.}
\]

With the retained running background today,

\[
F_I=0.9809739087435605,\quad F_I'=-0.0063989987192796865,
\]

\[
\boxed{p_I/\epsilon_I=-0.9788409091704673,\qquad
w_I=-0.9978256306777565.}
\]

The constant \(F_I\) limit gives exactly \(w_I=-1\). These are the required background values, not values already derived from the Gaussian trial state. If this component exchanges energy, using \(\dot\rho_I+3H(\rho_I+p_I)=\mathcal Q_I\) instead adds \(\mathcal Q_I/(3H)\) to the pressure; the exchange and the stress of its partner must then be specified consistently.

Restoring matrix indices does not alone repair the pressure mismatch. A fixed orthogonal canonical change of basis rotates \(X,C,Z\) and every metric vertex together, leaving the trace expressions unchanged. New off-diagonal correlations matter physically only when a different state or interaction dynamically generates them. They cannot be inserted solely to force the desired sign.

### Instantaneously unsqueezed states cannot fix the inherited pressure mismatch

Define

\[
\mathcal U=\frac1{2V}\sum u_qX_q,\quad
\mathcal B=\frac1{2V}\sum X_q/u_q,\quad
d=1-F_I.
\]

If \(\epsilon_{\rm can}=\epsilon_I\) and \(\rho_Q=\epsilon_IF_I\), then
\(\mathcal B=\epsilon_Id/(HW_H)\). An instantaneously unsqueezed state has \(Y=0\), \(Z=FX\), hence \(\mathcal U=\epsilon_I/2-W\mathcal B\). Substitution reproduces WEB-022's necessary gate:

\[
\boxed{\frac{p_Q}{\rho_Q}
=\frac{1+2d(1-\chi_W)-\epsilon_Hd\zeta_W}{3F_I},\quad
\chi_W=\frac{2W}{HW_H},\quad\zeta_W=\frac{HW_{HH}}{W_H}.}
\]

Today this is **+0.337146535**, whereas the retained background requires **−0.997825631**. The conditional expression contains no beta or adjustable normalization. It excludes the instantaneous equilibrium repair within this source dictionary. A reservoir/interaction that maintains equilibrium and adds stress would be an enlarged model, not a temperature adjustment within the tested one.

### The pressure deficit can be translated into a required phase covariance

For a general squeezed state set \(\mathcal C=\sum_qY_q/(2Vu_q)\). Then

\[
p_Q=\frac13[2\mathcal U+(-2W+2HW_H+W_{HH}\dot H)\mathcal B+2W_H\mathcal C].
\]

Consequently a target pressure requires

\[
\boxed{\mathcal C_{\rm req}
=\frac{3p_{\rm target}-2\mathcal U
+(2W-2HW_H-W_{HH}\dot H)\mathcal B}{2W_H}.}
\]

This is a concrete test on the evolved squeezing phases. It is not a reason to assign them arbitrarily. Each mode obeys \(|Y_q|^2\le X_qZ_q-\hbar^2/4\), and the phases must satisfy the dynamical equations. Matching pressure at one time would still not establish floor stationarity.

For simultaneous constant canonical floor and density dressing, WEB-022's necessary input-power bound remains

\[
\frac{\mathcal Q_{\rm required}}{H\epsilon_I}
\ge3+d(\epsilon_H-\chi_W)
=2.996829025\quad\text{today}.
\]

This includes the existing geometric work. It applies to the stated fixed-measure canonical identification. A physical open-state completion must derive the exchange and compensating stress; squeezing or a change in beta alone does not erase this requirement.

## 7. Executed state construction and verification

The numerical benchmark retains WEB-025's three canonical q values and background, with \(\hbar=c=H_0=V_c=1\), initially z = 3. To exercise the normalization equation, it uses **twice the retained vacuum energy** as a declared diagnostic input. This input is not a measured cosmological energy or an abundance fit.

\[
\mathcal E_{\min}=15.2250157673,\quad
\mathcal E_i=30.4500315346,\quad
\beta_i\hbar H_0=0.108294196865.
\]

| Mode in fixed q order | Initial energy / (ℏH₀) | Derived initial action weight |
|---|---:|---:|
| 1 | 10.76124094 | 0.95307478 |
| 2 | 9.11223192 | 1.09430376 |
| 3 | 10.57655868 | 0.96649722 |

These replace WEB-025's independently specified diagnostic action weights. An independent Fock probability sum agrees with them to at most 2.22 × 10⁻¹⁶. A non-Gaussian probability perturbation with the same energy has lower entropy; its entropy loss equals its relative entropy to the Gibbs state to 7.81 × 10⁻¹⁸.

For the central mode, expansion gives at z = 0:

\[
\mu=1.09430376,\quad \mathsf N_{22}=1.14364271,\quad
|\mathsf M_{22}|=0.33229193,\quad r=0.14958656.
\]

The invariant state weight differs from the changing instantaneous action weight. Full entropy is conserved to 6.67 × 10⁻¹⁵ across both native and coupled-probe calculations. That is reversible state deformation, not derived entropy production.

| Independent check | Maximum error |
|---|---:|
| Direct covariance ODE vs symplectic state propagation | 4.45 × 10⁻¹⁴ |
| Squeezed-state reconstruction of X, Y, Z | 7.11 × 10⁻¹⁵ |
| Reduced covariance, including initial cross correlations | 3.56 × 10⁻¹⁵ |
| Product-preparation quantum noise identity | 1.60 × 10⁻¹⁶ |
| Retarded Volterra integral vs tangent response | 2.87 × 10⁻¹⁷ |
| Finite perturbed evolution vs tangent response | 3.43 × 10⁻¹⁴ |
| Full matrix Bogoliubov covariance vs independent real propagation | 8.90 × 10⁻¹⁶ |
| Matrix stress under a fixed orthogonal change of basis, relative | 6.50 × 10⁻¹⁶ |

All full and reduced uncertainty matrices tested are positive. Five symbolic identities pass. The minimum channel-positivity eigenvalue in the separate product-preparation check is 2.38 × 10⁻⁶.

The matrix correction check uses unequal mode weights, noncommuting mixing and nonzero initial pair covariance. It also verifies the thermal matrix reduction, the single-mode sign convention, Hermitian/symmetric structure and the two Bogoliubov canonical identities. It is a convention and propagation check, not a new cosmological source solution. Its full numerical output is in `matrix_form_results.json`.

The actual evolved finite state is not a background-source solution: today \(\rho_Q/\epsilon_{\rm can}=0.1058514\), compared with the required dressing \(F_I=0.9809739\). Its pressure ratio is \(p_Q/\epsilon_{\rm can}=-0.2257771\). Its canonical density also decreases rather than remaining a fixed floor. These facts are reported separately from the conditional unsqueezed pressure gate above; the two tests use different state conditions.

Only the central mode lies in the accessibility gate at the endpoints. Its initial energy share is about 0.3275. A near-one-third share in this three-mode, similar-energy example reflects its declared mode content; it is not a universal accessibility or cosmological fraction.

## 8. What is now defined, and what remains physical input

The working state is now explicit:

\[
\boxed{\varrho_R(t)=\operatorname{Tr}_U\left[
U_g(t,t_i)\frac{e^{-\beta_iH_i}}{\mathcal Z_i}U_g^\dagger(t,t_i)
\right].}
\]

It supplies normalized probabilities, uncertainty-consistent covariances, energy weights, squeezing phases, two-time correlations and a retarded response. Its initial energy constraint determines beta after the physical modes and measure are specified. It does not create an unknown interaction or replace the metric variation.

| Item | Disposition |
|---|---|
| Effective state variables | Recovered coarse field and momentum; zero mean retained |
| Candidate initial state | Defined by an explicit maximum-entropy postulate |
| Subsequent state | Dynamical Gaussian/squeezed state; no instantaneous reset |
| Spectral normalization | Derived conditionally from energy and actual mode measure |
| State-weighted response | Computable; retarded identity independently checked |
| Coarse-grained covariance/noise | Inherited from the full state and coupling; initial correlations retained |
| Physical IHD mode content and energy/reference prescription | Still to be identified independently |
| Native interaction and full spatial stress | Still required for source selection and lensing |
| Universal 2/3 or 1/3 abundance | Not derived |

For a continuum relativistic quantum field, regularity and renormalized stress require additional conditions. Olbermann's low-energy states illustrate a specific, time-smeared state-selection construction for Klein–Gordon fields [3]; that theorem does not automatically apply to the native IHD dispersion or establish its vacuum. The present finite model makes no such claim.

The next physical requirement is therefore sharper than another freely chosen spectrum: the completed state/interaction prescription must generate the needed phase covariance and exchange while preserving admissibility and producing the correct stress. The current candidate gives an explicit baseline against which that completion can be tested.

## References and reproducibility

Inherited derivations: bundled WEB-017, WEB-018, MEM-005 and WEB-025. The pressure and required-power gates are from [IHD-WEB-022_State_Source_Balance.md](https://chatgpt.com/library?file_id=libfile_badbd5b0259c8191bcd3d2ba7a7c84e2&account_id=personal), rederived symbolically here where used. The canonical source dictionary retains its earlier conditional status.

1. C. Weedbrook et al., *Gaussian Quantum Information*, Rev. Mod. Phys. 84, 621 (2012), [arXiv:1110.3234](https://arxiv.org/abs/1110.3234). Gaussian covariance, symplectic evolution and quantum-channel background.
2. E. T. Jaynes, *Information Theory and Statistical Mechanics*, Phys. Rev. 106, 620 (1957), [DOI](https://doi.org/10.1103/PhysRev.106.620), and *Information Theory and Statistical Mechanics. II*, Phys. Rev. 108, 171 (1957), [DOI](https://doi.org/10.1103/PhysRev.108.171). Maximum entropy as inference; this does not establish physical thermalization.
3. H. Olbermann, *States of Low Energy on Robertson-Walker Spacetimes*, Class. Quantum Grav. 24, 5011 (2007), [arXiv:0704.2986](https://arxiv.org/abs/0704.2986). A separate field-theoretic state-selection example, not an IHD identification.

The executable source, captured notebook, numerical CSV files, individual PNG figures, environment versions, source hashes and manifest accompany this report. No Mathematica execution is claimed. The historical audit suite has not been rerun.
