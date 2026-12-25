# IHD-WEB-023 — Physical mode measure and interaction stress in expansion

11 December 2026, Pacific · Information Horizon Dynamics

**Result.** We have completed the next finite consistency task after WEB-022: put the recovered SPR-003 local two-field diagnostic on the adopted IHD expansion, derive its physical mode count and complete homogeneous interaction stress, and test the energy balance. Cross-covariance exchange conserves the full source when the interaction contribution is retained. The chosen expanding state does not reproduce the adopted IHD background pressure or stationary floor. A new analytic bound identifies the covariance energy budget required for pressure matching, independently of overall amplitude.

This is an explicitly conditional field realization. It does not establish that the native IHD information labels are physical Fourier modes. It does not replace the NETP, the seven recovered integrals, MEM-005, the active Rev14.11 calibration, or the later controlling revisions. Rev16.3 remains pending upload. The original SPR-003 obstruction to exact native dispersion and finite-transfer vertex matching remains in force. Expansion precedes shear throughout this study.

## 1. Start with the physical field and its measure

Use two real, zero-mean coarse fields, collected into a column \(\varphi\), on a flat FLRW background. No literal particle population is needed. Let \(\mathcal N\) denote the lapse, \(D_t=\mathcal N^{-1}\partial_t\), and \(H=D_ta/a\). A conditional local quadratic action is

\[
S=\frac12\sum_\mu\int dt\,\mathcal N a^3
\left[(D_t\varphi_\mu)^T(D_t\varphi_\mu)
-\varphi_\mu^T K_\mu(a,H)\varphi_\mu\right].
\]

Here \(\mu\) labels **independent real spatial modes** in a periodic comoving box of volume \(V_c\). The basis is orthonormal in comoving volume. Equivalently,

\[
\varphi(\mathbf x)=V_c^{-1/2}\sum_{\mathbf k}\varphi_{\mathbf k}e^{i\mathbf k\cdot\mathbf x},
\qquad \varphi_{-\mathbf k}=\varphi_{\mathbf k}^{*}.
\]

A nonzero pair \(\pm\mathbf k\) corresponds to two real sine/cosine oscillators; there is one real zero mode per field. Thus a full wavevector sum counts the same real degrees of freedom, with no extra factor of two. The internal field trace counts the two field components separately.

With \(V=a^3V_c\) and physical momentum \(\mathbf p=\mathbf k/a\),

\[
\boxed{\frac1{a^3V_c}\sum_{\mathbf k}\longrightarrow
\frac1{a^3}\int\frac{d^3k}{(2\pi)^3}
=\int\frac{d^3p}{(2\pi)^3}.}
\]

For isotropic integrands, the radial count is \(p^2dp/(2\pi^2)\). This is a density-of-spatial-modes measure, not the Lorentz-invariant scattering measure with a \(1/(2\omega)\) factor.

This recovers WEB-018's counting rule and makes it operational in an expanding action. It does **not** justify multiplying the native \(\mathrm{Tr}(E_A N_I)\) by this factor: if \(N_I\) already includes density and degeneracy, that would count them twice. A physical identification of native labels, covariance and energy remains necessary.

For the SPR-003 diagnostic,

\[
K_\mu=p_\mu^2\mathsf D+M^2,
\quad \mathsf D=\operatorname{diag}(1,v^2),
\quad M^2=\begin{pmatrix}m_1^2&g_{\rm mix}\\g_{\rm mix}&m_2^2\end{pmatrix}>0.
\]

The superscript in \(M^2\) names the mass-squared matrix. The mixing \(g_{\rm mix}\) has units of frequency squared; it is distinct from IHD's inaccessible fraction. Because \(v\ne1\), a preferred frame/clock is part of this test model. The homogeneous lapse and scale-factor variations below do not, by themselves, supply its complete covariant clock dynamics or finite-momentum gravitational response.

All numerical quantities use \(c=\hbar=H_0=1\). In natural dimensional units, \([K]=[g_{\rm mix}]=E^2\), \([\varphi]=E\), the normalized mode coordinate has dimension \(E^{-1/2}\), its momentum has dimension \(E^{1/2}\), and stress has dimension \(E^4\). No physical abundance is inferred from these scaled values.

## 2. Expansion changes the canonical Hamiltonian

Define volume-rescaled coordinates and their canonical momenta by

\[
Q=a^{3/2}\varphi,\qquad
P=a^{3/2}D_t\varphi=D_tQ-bQ,\qquad b=\tfrac32H.
\]

Then the mode Lagrangian is

\[
L_Q=\tfrac12(D_tQ-bQ)^T(D_tQ-bQ)-\tfrac12Q^TKQ,
\]

and its Hamiltonian is

\[
\boxed{\mathcal H_Q=\tfrac12(P^TP+Q^TKQ)
+\tfrac b2(Q^TP+P^TQ).}
\]

The last term is required by the time-dependent canonical transformation. With proper time, the equations are

\[
\dot Q=P+bQ,\qquad \dot P=-KQ-bP.
\]

For symmetrized covariances \(X=\langle QQ^T\rangle\), \(C_{ij}=\langle\{Q_i,P_j\}\rangle/2\), \(Z=\langle PP^T\rangle\),

\[
\boxed{\dot X=C+C^T+3HX,\quad
\dot C=Z-XK,\quad
\dot Z=-KC-C^TK-3HZ.}
\]

These equations preserve the canonical symplectic form and quantum covariance admissibility under exact evolution. They also apply to classical covariance, without imposing a quantum uncertainty lower bound. Means initially zero remain zero.

Integrating the mixed term in \(L_Q\) by parts instead gives

\[
\ddot Q+\left[K-\left(\tfrac94H^2+\tfrac32\dot H\right)\mathbf1\right]Q=0.
\]

That form uses \(\widetilde P=\dot Q\). Physical stress still involves \(P=\widetilde P-3HQ/2\). The shifted oscillator frequency alone is not a definition of gravitational energy, and a negative shifted coefficient does not by itself diagnose a negative kinetic-energy mode.

MEM-005 starts from a different canonical mode action, without this local-field volume transformation. WEB-022's bound follows from that declared dictionary. Inserting \(a^3\), rescaling, and dropping the induced terms would change the theory while obscuring the change. This study retains the terms and keeps the two conditional models distinct. The canonical-variable ambiguity in assigning instantaneous vacuum energy is also discussed in the curved-spacetime literature [1].

## 3. Derive density and pressure from the same action

Take derivatives \(K_a\) and \(K_H\) at fixed \(H\) and fixed \(a\), respectively. The lapse variation defines \(\delta S=-\int dt\,a^3V_c\rho\,\delta\mathcal N\) at unit lapse. The isotropic spatial variation, \(\delta\ln a=\zeta\), defines \(\delta S=\int dt\,3V p\zeta\). Integrating the \(\dot\zeta\) term by parts yields

\[
\boxed{\rho=\frac1{2V}\sum_\mu\operatorname{tr}
\left[Z_\mu+(K_\mu-HK_{\mu,H})X_\mu\right],}
\]

\[
\boxed{p=\frac1{2V}\sum_\mu\operatorname{tr}(Z_\mu-K_\mu X_\mu)
-\frac1{6V}\sum_\mu\operatorname{tr}(aK_{\mu,a}X_\mu)
+\frac1{6V}\frac{d}{dt}\sum_\mu\operatorname{tr}(K_{\mu,H}X_\mu).}
\]

The derivative in the last term acts on the matrix and the covariance. For the closed covariance equations above, direct substitution gives

\[
\boxed{\dot\rho+3H(\rho+p)=0.}
\]

This is homogeneous on-shell conservation for the specified action on a prescribed geometry. It is not yet a self-consistent solution of the background Einstein equations.

For the constant-mixing SPR-003 model, \(K_H=0\) and \(aK_a=-2p_\mu^2\mathsf D\), hence

\[
\rho=\frac1{2V}\sum_\mu\operatorname{tr}
\left[Z_\mu+(p_\mu^2\mathsf D+M^2)X_\mu\right],
\]
\[
p=\frac1{2V}\sum_\mu\operatorname{tr}
\left[Z_\mu-(M^2+\tfrac13p_\mu^2\mathsf D)X_\mu\right].
\]

The proper-volume integral of this density equals the physical field energy. It differs from \(\langle\mathcal H_Q\rangle\) by the explicitly time-dependent transformation term.

The computation independently varies the original action off shell, with compact lapse/spatial perturbations and a nonconstant test coupling \(g_{\rm mix}(H)=0.4+0.07H^2\). This checks the metric terms without substituting the conservation identity. Relative-to-unit-or-result errors are \(4.60\times10^{-13}\) and \(2.70\times10^{-13}\). This variation fixture is separate from the constant-coupling cosmological evolution.

## 4. Interaction stress completes the resolved/unresolved balance

Designate field 1 as resolved and field 2 as unresolved for this calculation. Write \(R_\mu=X_{\mu,12}\); all products are symmetrized where needed. For constant mixing,

\[
\boxed{\rho_{\rm int}=\frac{g_{\rm mix}}{V}\sum_\mu R_\mu,
\qquad p_{\rm int}=-\rho_{\rm int}.}
\]

Define the diagonal field densities/pressures from their own kinetic, gradient and diagonal-mass terms. Their proper-time balances are

\[
\dot\rho_1+3H(\rho_1+p_1)=\mathcal Q_1,
\quad \mathcal Q_1=-\frac{g_{\rm mix}}V\sum_\mu C_{\mu,21},
\]
\[
\dot\rho_2+3H(\rho_2+p_2)=\mathcal Q_2,
\quad \mathcal Q_2=-\frac{g_{\rm mix}}V\sum_\mu C_{\mu,12},
\]
\[
\dot\rho_{\rm int}+3H(\rho_{\rm int}+p_{\rm int})
=\frac{g_{\rm mix}}V\sum_\mu(C_{\mu,12}+C_{\mu,21})
=-\mathcal Q_1-\mathcal Q_2.
\]

These equations give a concrete stress completion of WEB-022's cross-covariance exchange mechanism. They require no nonzero field means and no externally fitted pump. Interaction energy may have either sign even though the full mass matrix and total energy are positive. In the executed example it becomes negative, so its pressure is positive. The identity \(p_{\rm int}=-\rho_{\rm int}\) alone does not imply accelerated expansion.

For the homogeneous extension \(g_{\rm mix}=g_{\rm mix}(H)\), with otherwise constant masses and no explicit extra dependence on \(a\), the interaction terms become

\[
\rho_{\rm int}=\frac1V\sum_\mu(g_{\rm mix}-Hg_{{\rm mix},H})R_\mu,
\]
\[
p_{\rm int}=-\frac1V\sum_\mu g_{\rm mix}R_\mu
+\frac1{3V}\frac{d}{dt}\sum_\mu g_{{\rm mix},H}R_\mu.
\]

Their balance still cancels \(\mathcal Q_1+\mathcal Q_2\). The additional terms are compulsory when the coupling depends on expansion. Positivity of the constant-mixing stress cannot simply be assumed for this generalized metric stress. A native clock action, stability and normalization would be needed before adopting such an extension as IHD.

## 5. The new pressure selection rule

For the constant positive mass matrix, define nonnegative kinetic, gradient and total mass-potential energy densities:

\[
\mathcal E_K=\frac1{2V}\sum\operatorname{tr}Z,\quad
\mathcal E_G=\frac1{2V}\sum\operatorname{tr}(p_\mu^2\mathsf D X),\quad
\mathcal E_M=\frac1{2V}\sum\operatorname{tr}(M^2X).
\]

The last expression includes the mixing contribution. With \(\rho=\mathcal E_K+\mathcal E_G+\mathcal E_M>0\), let \(\eta_K=\mathcal E_K/\rho\) and \(\eta_G=\mathcal E_G/\rho\). Then

\[
\boxed{1+w=2\eta_K+\tfrac23\eta_G.}
\]

The adopted IHD background gives \(w_I(0)=-0.997825630678\). Necessary matching at this epoch therefore requires

\[
\boxed{\eta_K+\eta_G/3=0.001087184661.}
\]

Consequently \(\eta_K\le0.1087185\%\), \(\eta_G\le0.3261554\%\), and the total mass-potential fraction is at least \(99.6738446\%\). These are bounds on this positive local realization of the **homogeneous background**; they are not observed dark-matter fractions, the decoherence fraction, or requirements that a clustered component have negative pressure. Satisfying this instantaneous condition is necessary, not sufficient for preserving the entire IHD history.

Uniformly scaling the covariance changes density and pressure together and leaves \(w\) unchanged. An overall amplitude fit therefore cannot repair this mismatch. If absolute quantum normalization is imposed, admissibility must also be checked rather than treating arbitrary rescalings as new physical states.

A stronger spectral form follows at fixed physical momentum \(p\):

\[
\boxed{w\ge -1+\frac23\lambda_{\min}
\left(K^{-1/2}p^2\mathsf D K^{-1/2}\right).}
\]

Proof: write \(1+w=2[\operatorname{tr}Z+\operatorname{tr}(p^2\mathsf D X)/3]/[\operatorname{tr}Z+\operatorname{tr}(KX)]\). For fixed \(X\), adding nonnegative kinetic energy increases the ratio because \(K-p^2\mathsf D/3>0\). With zero kinetic contribution its infimum is the smallest generalized eigenvalue times \(2/3\). Quantum uncertainty can make the attainable value stricter; it does not weaken the inequality. A positive mixture of momenta obeys the smallest bound on its occupied support.

Set \(\mu_{\max}=\lambda_{\max}(\mathsf D^{-1/2}M^2\mathsf D^{-1/2})\). Then

\[
w\ge-1+\frac23\frac{p^2}{p^2+\mu_{\max}}.
\]

For the inherited scaled constants, \(\mu_{\max}=8.593076676H_0^2\). An ensemble supported entirely above \(p_{\min}\) can meet today's target only if

\[
p_{\min}\le0.1676856984\,H_0\quad(c=1).
\]

This statement requires some sufficiently low-momentum support; it does not require every occupied mode to lie below that value. Those coefficients are diagnostic, so this is not a measured cosmological length. The nonzero box modes in the executed calculation have \(p\ge H_0\) today and obey \(w\ge-0.93050544\), independent of their occupation amplitude. They cannot supply this homogeneous pressure target on their own.

The spatial zero mode is included in the actual evolution, so the nonzero-band bound is not used to exclude all possible states of the full box. Zero mean does not remove zero-mode variance. Conversely, a single zero-mode oscillator with fixed occupation contributes a density proportional to \(1/V_c\); a nonzero continuum density requires a specified extensive zero-mode covariance or a physically normalized low-momentum band. It cannot be obtained by silently adding one mode with an arbitrary amplitude.

## 6. Executed expanding test and its limits

The code reuses the original \(m_1^2=m_2^2=2\), \(v=0.5\), \(g_{\rm mix}=0.9887112824\), and the active IHD background with \(H_0=67.8134755\) km s\(^{-1}\) Mpc\(^{-1}\), \(\Omega_m=0.307546469\), \(L=73.947406464\). No parameter was refitted. To combine the two diagnostics, their frequency unit is identified with \(H_0\) for this control. That scale identification is an added assumption, not a native prediction of the masses or coupling.

The finite periodic box has comoving side \(2\pi\) in scaled units. Integer wavevectors satisfy \(|\mathbf n|\le3\): 123 real spatial modes per field, 246 real oscillators in total, including zero modes. Initial field-basis covariances at \(z=3\) have action weights \((0.5,0.8)\), diagonal \(X_{jj}=\nu_j/\sqrt{K_{jj}}\), \(Z_{jj}=\nu_j\sqrt{K_{jj}}\), and no cross-covariances. This is an admissible finite state, not an asserted continuum vacuum. Its half-unit reference terms are retained; no vacuum subtraction or abundance fit is made.

The expanding equations are integrated to \(z=0\) on the prescribed background. A second integration uses the original \((\varphi,\pi=a^3\dot\varphi)\) variables and independently checks the canonical transformation. An extra integrated pressure-work variable tests \(E+\int3Vp\,d\ln a=E_{\rm initial}\), separately from the pointwise algebraic balance.

| Check or outcome | Result |
| --- | ---: |
| Symbolic identities | 6 pass |
| Independent lapse/spatial action variation, maximum scaled error | \(4.60\times10^{-13}\) |
| Original/rescaled canonical evolution, scaled maximum difference | \(5.82\times10^{-11}\) |
| Integrated total energy plus pressure work, maximum relative error | \(8.28\times10^{-11}\) |
| Local total conservation residual, normalized by \(H\rho\) | \(1.29\times10^{-15}\) |
| Sector conservation residual, normalized by \(H\rho\) | \(8.83\times10^{-16}\) |
| Maximum symplectic defect | \(1.20\times10^{-10}\) |
| Minimum eigenvalue of \(\Sigma+i\Omega/2\) | \(-3.54\times10^{-11}\), integration error near the exact zero boundary |
| Maximum false balance residual if interaction is omitted | \(0.0127605\,H\rho\) |
| Maximum absolute interaction-energy fraction | 4.7248% |
| Final density / initial density | 0.0136552 |
| Final total \(w\) | +0.0144418 |
| Adopted IHD target \(w_I(0)\) | −0.9978256 |

The residual at the quantum admissibility boundary is consistent with the independently measured finite integration error; exact symplectic evolution preserves admissibility. The positive total stress and pressure budget are analytic results, not inferred from a numerical eigenvalue tolerance.

Energy accounting succeeds. Source matching fails for the chosen state: its density drops strongly and its pressure is far from the adopted homogeneous target. This excludes that state as a simultaneous background match, while the nonzero-band inequality excludes a larger amplitude-independent class. It is not an exclusion of IHD. No physical normalization has yet been predicted, so matching a numerical density value in these units would not establish the NETP or the Gamma Energy Floor.

The two individual plots and CSVs preserve the calculation. No historical test count is reused as evidence for these new results.

## 7. A moving cutoff has its own energy balance

A physical coarse-graining window \(p<\Lambda\) corresponds to a time-dependent comoving boundary \(k<a\Lambda\). For an isotropic constant-coupling model, summing the per-mode conservation equation through that boundary gives

\[
\dot\rho_<+3H(\rho_<+p_<)=\mathcal Q_{\rm window},
\qquad
\mathcal Q_{\rm window}=\frac{H\Lambda^3}{2\pi^2}\,e(\Lambda),
\]

where \(e\) is the per-mode physical energy at the boundary, with all counted internal components included. This formula assumes a fixed physical \(\Lambda\); an evolving cutoff changes the boundary velocity.

An exact kinetic control is a collisionless massless distribution with constant action weight \(\hbar\nu\) on the relevant momentum range. Its per-mode energy is \(e(p)=\hbar c\nu p\). For the window,

\[
\rho_<=\frac{\hbar c\nu\Lambda^4}{8\pi^2},\quad
p_<=\rho_</3,\quad
\mathcal Q_{\rm window}=4H\rho_<.
\]

The density in this fixed physical window is constant while its actual kinetic pressure is radiation-like. Defining \(p_{\rm eff}=p_<-\mathcal Q_{\rm window}/(3H)\) gives \(-\rho_<\), but that rearrangement of a subsystem equation does not derive a vacuum stress tensor. The excluded sector supplies the compensating boundary flux. A constant spectrum need only hold over the momenta feeding this window during the specified interval; no infinite-energy distribution is required for the finite control.

This is a mode-flow calculation, not a minimally coupled scalar-vacuum renormalization prescription. The regulator/counterterm problem for quantum vacuum stress is separate [2]. A finite-band effective model and a regulator introduced to renormalize a continuum must remain distinguishable. The present package does not choose new finite gravitational counterterms.

## 8. What this changes in the development target

The previous open task is now resolved **within the declared local realization**: its mode measure, canonical expansion terms and homogeneous interaction stress have been derived and checked. It supplies a usable test for future state laws.

The next native task is to evaluate the pressure budget with the **existing IHD weighted covariance, energy operator and metric dependence**. Specifically, derive the map from native \(E_A,N_I\) and internal labels to any physical spatial covariance, checking the measure once, then vary that same map/action with the metric. Determine whether the inherited geometry-dependent terms or a physically normalized low-gradient state supply the pressure target. The current scaled two-field state cannot be promoted by amplitude matching.

Keep the inherited decoherence partition intact:

\[
\mathcal C_\gamma=e^{-\int\gamma\,d\ln a},\qquad
f_C=f\mathcal C_\gamma,\qquad f_1=f(1-\mathcal C_\gamma),
\qquad f_{\rm inaccessible}=1-f.
\]

This study has closed Hamiltonian covariance evolution; it has not derived \(\gamma\), inserted a decoherence dissipator, or identified an energy exchange rate with \(f_1'\). The WEB-022 result that energy-neutral number dephasing does not supply its required canonical power remains intact.

The practical success criterion is simultaneous agreement of the physical count, upstream energy normalization, background density/pressure and full conservation, with an admissible state and stable action. Only after that identification should the existing spatial response and lensing pipeline be fed a new source. No claim is made here about the measured missing-mass fraction, a lensing map, or a resolution of the Hubble tension.

## Sources and reproducibility

Internal controlling inputs are included in `inputs/`: WEB-022's derivation and continuation record, WEB-018's measure/metric dictionary, SPR-003's local-parent derivation, MEM-005's stress addendum, and the December closure supplement. The two vendored modules are copied unchanged from the recovered tool package and checked by SHA-256. The active background is the same one used in WEB-022; the frozen SOP calibration is not substituted.

[1] I. Agullo, W. Nelson and A. Ashtekar, *Preferred instantaneous vacuum for linear scalar fields in cosmological space-times*, Phys. Rev. D **91**, 064051 (2015), [arXiv:1412.3524](https://arxiv.org/abs/1412.3524). Used for the general distinction between canonical Hamiltonian choices, state admissibility and renormalized stress; it supplies no IHD result.

[2] L. Hollenstein, M. Jaccard, M. Maggiore and E. Mitsou, *Zero-point quantum fluctuations in cosmology*, Phys. Rev. D **85**, 124031 (2012), [arXiv:1111.5575](https://arxiv.org/abs/1111.5575). Used for the momentum-cutoff/covariance issue; none of its cosmological model assumptions or fitted parameters is adopted here.

Run `python mode_measure_and_stress.py` to reproduce the results and plots. `build_package.py` executes the notebook cells, captures their actual output and assembles the complete archive. Dependency versions, CSVs, all new checks and file hashes accompany the executed notebook. These are Python/SymPy/SciPy computations; no Mathematica execution is claimed.
