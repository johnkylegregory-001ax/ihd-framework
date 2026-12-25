# IHD-WEB-024 — Does accessibility predict a two-thirds / one-third density split?

11 December 2026, Pacific · Information Horizon Dynamics

**Result.** The recovered accessibility count, positive Norm Energy Trace Product (NETP), and internal stationarity condition do not determine a two-thirds / one-third energy split, much less a gravitational density split. We exhibit positive covariances with the same total NETP but different accessible energy. A stronger finite counterexample also holds total variance and its accessible fraction fixed. The missing bridge is an energy–accessibility covariance, together with the metric-source dictionary.

There is a useful new necessary condition: on today's adopted log band, an accessible energy share of one-third requires at least a 47.9-fold contrast between mean variance density inside and outside the band. Two-thirds requires at least a 191.7-fold contrast. These bounds specify something a state law must produce; they do not predict a cosmological abundance.

The direct candidate for a remaining component, \(\epsilon_I(1-F_I)\), also fails as cold matter under separate conservation. It represents only 1.34% of today's critical density on the adopted calibration and would require \(w=-1.1121\), rather than dust pressure. These conclusions reject particular identifications. They do not exclude an IHD clustered response derived from a different, fully specified state and interaction stress.

## 1. What is being tested

The question is whether the recurring coefficients \(2/3\) and \(1/3\) can be promoted into normalized smooth-background and clustered-source densities. WEB-023's geometric pressure coefficient is not used as an abundance constraint. We test the native count and energy definitions directly.

The controlling hierarchy is retained:

\[
\widehat E_A=E_*\widehat A^{1/2},\qquad
\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),\qquad
\widehat N_I=\frac1{2\pi}\int d\omega\,\widehat S_I(\omega).
\]

Revision 15.4 makes the NETP the source-level definition and the PSD integral its representation. The total floor is **unprojected**. Revision 9.1 distinguishes its accessible part from the later cosmological dressing

\[
\rho_I=\epsilon_I F_I(\Delta),\qquad
F_I=1-\frac{\operatorname{artanh}\Delta+\Delta}{L}.
\]

Putting an accessibility projector into the total floor and then applying \(F_I\) again is not the retained prescription.

The calculations use \(L=73.947406464\), the active Rev14.11 running scale, and the existing background adapter. Its present matter input is \(\Omega_{m0}=0.307546469\), distinct from the frozen Redshift SOP calibration. The required published-background preflight at \(z=0,1,3\) passes before the new computations. No mass, energy amplitude, Hubble constant or decoherence rate is fitted. Rev16.3 was not found in the current title search and remains pending.

## 2. Three different fractions

Let \(u=\ln(q/q_*)\) be the native internal coordinate, with fixed support \([-L/2,L/2]\). The retained accessible band is \([-b,b]\), where

\[
b(N)=\tfrac12\operatorname{artanh}\Delta(N),\qquad N=\ln a.
\]

The native internal label \(q\) is not identified here with an ordinary photon or physical spatial wavevector. No additional spatial mode-count factor is inserted into the already density-normalized NETP.

Distinguish

\[
\boxed{f_{\rm geom}=\frac{2b}{L},\qquad
f_N=\frac{\operatorname{Tr}(\Pi\widehat N_I)}{\operatorname{Tr}\widehat N_I},\qquad
r_E=\frac{\operatorname{Tr}(\widehat E_A\Pi\widehat N_I)}{\epsilon_I}.}
\]

Here \(\Pi\) is the accessible spectral projector. The first quantity is the fraction of log support; the second is the fraction of total variance; the third is the fraction of NETP energy. Their denominators are different. A cosmological density fraction \(\Omega_I=\rho_I/\rho_c\) is a fourth quantity.

At \(z=0\), the recovered background gives

| Quantity | Value | Meaning |
| --- | ---: | --- |
| \(\Delta\) | 0.6432433839 | Background accessibility parameter |
| \(f_{\rm geom}\) | 0.01032743075 | 1.032743% of internal log support |
| \(F_I\) | 0.9809739087 | Dressing of the total floor |
| \(\alpha_I\) | 0.7057919939 | Calibrated floor / present critical density |
| \(\Omega_I\) | 0.692363531 | Calibrated smooth-background density fraction |
| \(\Omega_m\) | 0.307546469 | Matter input used by the calibration |

Neither \(f_N\) nor \(r_E\) is supplied by this table: both depend on the actual covariance. Calling the full geometric partition a probability distribution does not make it an energy distribution.

### Running-scale consistency

The two-component native energy gives

\[
A(u,N)=2r_*(N)\cosh(2u),\qquad r_* =\hbar H/E_*(N),
\]
\[
E_*^2(N)=4\hbar^2H_0^2[\alpha_I+\mathcal E^2(N)],\qquad
\Delta^2=\frac{\alpha_I}{\alpha_I+\mathcal E^2},\quad \mathcal E=H/H_0.
\]

We define the projector through the retained log band. In the coordinate centered on the running \(q_*\), its threshold must therefore be

\[
A_c^{\rm band}=2r_*\cosh(2b)
=\frac{2r_*}{\sqrt{1-\Delta^2}}=1.
\]

The older \(A_c=\Delta^{-1}\) follows when the corresponding spectral normalization uses the bare scale \(E_{*0}\). Copying that numerical threshold into the running-scale matrix would change the width. The study checks band membership directly against the re-expressed threshold; it does not assert that the complete projector at fixed physical wavevector has been derived. This is a declared convention-consistency check, not a new state-selection law. The normalized energy shape used below, \(\sqrt{\cosh2u}\), is unchanged by the overall running prefactor.

## 3. The exact weighted-covariance bridge

Define the normalized variance state \(\sigma=\widehat N_I/\operatorname{Tr}\widehat N_I\). Since \(\Pi\) is a spectral function of \(A\), it commutes with \(E_A\), even when \(\widehat N_I\) is not diagonal. Write

\[
\langle E\rangle_N=\operatorname{Tr}(\sigma E_A),\qquad
\operatorname{Cov}_N(E_A,\Pi)=\operatorname{Tr}(\sigma E_A\Pi)
-\langle E\rangle_N f_N.
\]

Then

\[
\boxed{r_E=f_N+\frac{\operatorname{Cov}_N(E_A,\Pi)}{\langle E\rangle_N}.}
\]

This is the missing conversion between a variance share and an energy share. In general it is nonzero. The geometric share enters only after a state-weighting assumption has related \(f_N\) to \(f_{\rm geom}\).

For \(0<f_N<1\), let \(\bar E_A\) and \(\bar E_U\) denote the conditional mean mode energies in the accessible and inaccessible sectors. The same identity is

\[
r_E=\frac{f_N\bar E_A}{f_N\bar E_A+(1-f_N)\bar E_U},
\]
\[
r_E-f_N=\frac{f_N(1-f_N)(\bar E_A-\bar E_U)}{\langle E\rangle_N}.
\]

The accessible interval selects the lower-energy spectral band, so \(\bar E_A\le\bar E_U\). For the positive unprojected NETP,

\[
\boxed{0\le r_E\le f_N\le1.}
\]

This is not a bound \(r_E\le f_{\rm geom}\) for arbitrary covariances. That stronger statement requires uniform variance density in \(u\). The positivity argument also does not automatically apply to a reference-subtracted quantity that is no longer a positive operator.

### A quantitative target for state concentration

Let \(\bar n_A\) and \(\bar n_U\) be the mean variance densities per unit \(u\) inside and outside the accessible band, and define \(\kappa=\bar n_A/\bar n_U\). Then

\[
f_N=\frac{\kappa f_{\rm geom}}{\kappa f_{\rm geom}+1-f_{\rm geom}},
\]
\[
\boxed{\kappa=\frac{r_E}{1-r_E}\frac{1-f_{\rm geom}}{f_{\rm geom}}
\frac{\bar E_U}{\bar E_A}
\ \ge\ \frac{r_E}{1-r_E}\frac{1-f_{\rm geom}}{f_{\rm geom}}.}
\]

Thus, at today's adopted width:

| Proposed accessible NETP energy share | Necessary minimum \(\bar n_A/\bar n_U\) |
| --- | ---: |
| \(1/3\) | 47.9147521 |
| \(2/3\) | 191.6590085 |

The actual required contrast is larger when the conditional inaccessible energy exceeds the accessible energy. These are ratios of coarse fluctuation variance densities, not particle numbers or observed mass-enhancement factors. They concern projected NETP energy before gravitational dressing. A state law would have to produce the contrast and its history independently.

## 4. Execute a non-uniqueness test with the native energy shape

Choose normalized positive energy profiles \(P_j(u)\) on the fixed support, and construct

\[
n_j(u,N)=\frac{\epsilon_{\rm ref}P_j(u)}{E_A(u,N)},\qquad \int P_j(u)du=1.
\]

Every profile has the same total NETP, \(\int E_A n_jdu=\epsilon_{\rm ref}\). Moreover,

\[
\partial_N[E_A n_j]+\partial_u J_E=0
\]

holds with \(J_E=0\), because \(E_A n_j=\epsilon_{\rm ref}P_j\) is fixed in \(u\). The same arbitrary reference floor is used for every control, normalized to 1 in the numerical trace. This construction demonstrates freedom after fixing a floor; it is not a blind derivation of its physical normalization.

The four declared profiles are uniform variance, uniform energy, and Gaussian energy profiles of widths 1 and 0.25. The widths are test inputs, not optimized to a target fraction. All are positive covariance densities. The calculation does not assume a conserved particle population or identify them with a quantum vacuum.

| Profile, at \(z=0\) | Accessible variance \(f_N\) | Accessible energy \(r_E\) |
| --- | ---: | ---: |
| Uniform variance in \(u\) | 1.032743% | \(4.9576572\times10^{-17}\) as a fraction |
| Uniform energy in \(u\) | 27.837201% | 1.032743% |
| Gaussian energy, width 1 | 43.033509% | 29.742245% |
| Gaussian energy, width 0.25 | 89.168364% | 87.333182% |

The very small first energy share follows from the large retained log support and \(E_A\propto\sqrt{\cosh2u}\): uniform variance puts most energy into the high-energy ends. It is a mathematical control, not a proposal for the physical IHD spectrum.

Adaptive scalar integration is compared with an independent segmented Gauss quadrature passed through the **recovered matrix `netp_moments` implementation**. The maximum total-energy error is \(1.45\times10^{-14}\); energy fractions agree to \(2.23\times10^{-16}\) absolute error. Quadrature weights are incorporated once in the density matrix. The covariance bridge and \(r_E\le f_N\) hold for all controls.

These profiles satisfy the tested positivity, NETP and internal conservation constraints. They are not established solutions of a complete native state generator or full gravitational stress action. That unselected dynamics is precisely the remaining issue; internal stationarity alone does not select the split.

### Stronger control: preserve both total energy and accessible variance

At fixed geometry choose four native modes at \(u=(0,0.8b,0.8,1.5)\), two inside and two outside the band. Their scaled energies are

\[
E=(2.2856594,\ 2.4959855,\ 3.6695082,\ 7.2523011).
\]

Starting from positive diagonal populations, perturb them in the direction

\[
v=(1,-1,s,-s),\qquad s=-\frac{E_1-E_2}{E_3-E_4}.
\]

This direction obeys \(\sum v_i=0\), \(v_1+v_2=0\), and \(\sum E_iv_i=0\). It preserves total variance, accessible variance and total energy, while changing accessible energy by \((E_1-E_2)\delta\). A small enough perturbation preserves positivity.

The executed pair with \(f_N=2/3\) and NETP 1 gives accessible energy fractions **0.47505509 and 0.45862746**. Both also have the same total variance, 0.29289583 in the declared units. A second pair with \(f_N=f_{\rm geom}\) produces 0.0046278430 and 0.0044678100 while retaining its other moments.

Consequently, even supplying an exact two-thirds variance split does not determine a two-thirds energy split. The result is a constructive non-identifiability proof under the listed constraints, rather than a scan that merely failed to find a desired value.

## 5. Derive how the accessible energy share changes

Let \(\mathcal U(u,N)=E_A n_I\), with the inherited internal continuity equation

\[
\partial_N\mathcal U+\partial_u J_E=0,
\qquad \epsilon_I=\int_{-L/2}^{L/2}\mathcal U\,du=\text{constant}.
\]

Differentiating the moving accessible interval gives

\[
\boxed{r_E'=\frac{J_E(-b)-J_E(b)
+b'[\mathcal U(b)+\mathcal U(-b)]}{\epsilon_I}.}
\]

For the adopted background, \(b'=\Delta\epsilon_H/2\), where \(\epsilon_H=-H'/H\). The boundary term remains even when the internal current is zero. For the symmetric fixed profiles above,

\[
r_E'=\Delta\epsilon_H P_j(b).
\]

An independent fourth-order finite difference agrees with this moving-boundary formula to \(1.63\times10^{-12}\) relative error at the tested epochs. The spectral energy profiles themselves remain stationary; the accessible projection evolves as its boundaries move.

If a constant share is intended, the required boundary-current difference is

\[
J_E(b)-J_E(-b)=b'[\mathcal U(b)+\mathcal U(-b)].
\]

For a prescribed nonconstant share, subtract \(\epsilon_I r_E'\) on the right. This is a necessary constraint on a redistribution law, not a derivation of the current or the entire covariance. No current is fitted here to enforce two-thirds.

## 6. Test the proposed remaining density directly

The natural complement of the dressed background, within a constant-floor bookkeeping split, is

\[
\rho_X=\epsilon_I[1-F_I],\qquad
\Omega_X=\frac{\alpha_I[1-F_I]}{\mathcal E^2}.
\]

On today's active calibration, \(\Omega_X=0.01342846288\). The existing matter term is \(\Omega_m=0.307546469\), about 22.9 times larger. For a separate external comparison, Planck 2018's rounded base-\(\Lambda\)CDM values \(\Omega_c h^2=0.120\), \(h=0.674\) give a cold-dark-matter fraction \(\Omega_c\simeq0.26416\), about 19.7 times this complement [1]. The latter is a model-inferred benchmark, not a native IHD input, and the two calibrations are not combined into a fit or significance.

Amplitude is not the only test. If this complement is separately conserved, its pressure must obey

\[
p_X=-\rho_X-\rho_X'/3,\qquad
\boxed{w_X=-1+\frac{F_I'}{3(1-F_I)}.}
\]

With \(F_I'=-0.006398998719\), this gives \(w_X=-1.11210918\) today. Since \(F_I'<0\), the complement grows as expansion proceeds; it does not dilute as \(a^{-3}\). Calling it cold matter would fail both its pressure and evolution tests.

If instead one imposes \(p_X=0\), its required transfer is

\[
\frac{Q_X}{H\epsilon_I}=-F_I'+3(1-F_I)=0.06347727
\]

today. Under the additional assumption that these two pieces exhaust a conserved constant-floor stress, compensating transfer would require \(p_I=-\epsilon_I\), or \(w_I=-1/F_I\), rather than the inherited \(p_I=-\epsilon_I F_I-\epsilon_I F_I'/3\). Thus the retained background cannot be preserved while this complement is simply relabeled as dust with a compensating pump.

This is a test of the proposed bookkeeping identification. The NETP floor is not automatically a separate gravitating vacuum tensor, so this calculation does not claim to discover a new physical phantom component. A native clustered response can have a different origin; it must have its own derived stress and normalization. Adding it on top of an unchanged matter term would also risk counting the same inferred clustered source twice.

## 7. Cosmological fractions, calibration and decoherence

The recovered background uses

\[
\mathcal E^2=\Omega_{m0}a^{-3}+\Omega_{r0}a^{-4}+\alpha_I F_I,
\]
\[
\Omega_I=\alpha_I F_I/\mathcal E^2,\qquad
\Omega_m=\Omega_{m0}a^{-3}/\mathcal E^2.
\]

The current adapter solves \(\alpha_I\) from \(\alpha_I F_I(\Delta_0)=1-\Omega_{m0}-\Omega_{r0}\). Its roughly 69% present background share is therefore a calibration output conditioned on a matter input. It cannot serve as independent evidence that a two-thirds microscopic count predicts the abundance. Three explicit input variants reproduce this identity, with the production calibration unchanged. This respects the Rev15.2–15.4 prohibition against using a calibrated floor as an independent source prediction.

A fixed abundance ratio also has a dynamical consequence. For smooth and clustered components with \(w_B,w_C\), define \(R=\rho_B/(\rho_B+\rho_C)\), and let \(Q_B\) be transfer into the smooth component. Conservation gives

\[
R'=3(w_C-w_B)R(1-R)+\frac{Q_B}{H(\rho_B+\rho_C)}.
\]

For \(w_B=-1,w_C=0\), an exact constant \(R=2/3\) would require \(Q_B/[H\rho_{\rm total}]=-2/3\). Without exchange the ratio evolves; it can pass through two-thirds at one epoch without making that number a universal partition law. A smooth component with \(w_B=-1\) plus dust has total \(w=-R\), so the component and total equations of state must remain distinct.

The existing decoherence partition is retained:

\[
F_C=f_{\rm geom}C_\gamma,\quad
f_1=f_{\rm geom}(1-C_\gamma),\quad
g=1-f_{\rm geom},\quad C_\gamma=e^{-\int\gamma\,dN}.
\]

For the archived **conditional** \(\gamma=29/(50\ln24)\) control from \(z=3\) to 0, the recovered function gives

\[
C_\gamma=0.77646712,\quad F_C=0.00801891,\quad
f_1=0.00230852,\quad g=0.98967257.
\]

Their sum is 1 to numerical precision. These are the existing history/geometry labels, not a derived split of gravitational energy. The present calculation neither derives \(\gamma\) nor converts dephasing into a cold energy source. Even a conditional energy-tag version would use the energy-weighted share \(r_E\), with an explicit spectral dependence of decoherence where relevant; its pressure would still need to be derived.

## 8. Verdict and the next finite target

| Hypothesis | Verdict from this test |
| --- | --- |
| The \(2/3\) pressure coefficient determines a cosmic abundance | Not implied; coefficient and density fractions have different definitions |
| The native accessible log count is two-thirds today | False on the retained background: it is 1.032743% |
| Fixing total NETP and accessibility fixes the energy partition | False under the tested constraints; explicit positive counterexamples |
| The floor complement supplies the matter term | Fails the tested amplitude and separately conserved pressure/history requirements |
| A selected native state could produce the needed background and clustered response | Still open; no complete state law or metric conversion established here |

The missing quantity is now explicit: the covariance between energy and accessibility, or equivalently the sector-conditioned energy weights. Its evolution is constrained by the moving-band current equation. The next finite target is to obtain that weighting and boundary-current difference from the recovered coarse state dynamics and interaction/metric response, then evaluate both density and pressure without selecting a spectrum merely because it gives a desired fraction.

The 47.9 and 191.7 concentration bounds provide necessary tests for any proposal that specifically assigns one-third or two-thirds of NETP energy to the narrow accessible band. They are not required of every possible clustered IHD construction. The original native-to-spatial map and MF/PB1 source gates remain open. Shear remains paused. The work adds a falsifiable condition and a non-identifiability result, rather than declaring a new abundance closure.

## Reproducibility and sources

The code reuses `ihd_core_integrals.py` and `ihd_observation_extensions.py` unchanged. The archive includes their hashes, source-control excerpts, executed notebook, CSVs, two individual plots and this derivation. Four symbolic identities, native-band threshold consistency, independent matrix NETP integration, fixed-moment counterexamples, moving-boundary differentiation and calibration-ancestry controls are checked. The 212 historical package tests are not rerun or counted as new checks.

Internal sources: Rev9.1 §§4–7 and 19 (NETP, projector, fixed log support, internal continuity and cosmological dressing); Rev14.11 §2 (running scale and mandatory preflight); Rev15.4 §§2–3 and PSD gate (source hierarchy and one upstream energy normalization); WEB-017/018 (coarse covariance, measure and weighted metric response); WEB-022/023 (exchange and pressure tests). The original PDFs and/or their saved page-labeled text are included as inputs; no earlier revision is overwritten.

[1] Planck Collaboration, *Planck 2018 results. VI. Cosmological parameters*, A&A **641**, A6 (2020), [arXiv:1807.06209](https://arxiv.org/abs/1807.06209). The rounded abstract parameters are used only for the explicitly labeled external cold-dark-matter comparison. All native tests and counterexamples are derived in this study.

Run `python accessibility_fraction_test.py` to reproduce the study. Run `python build_package.py` to execute the notebook cells and rebuild the archive. Extract the entire package before rerunning; the standalone notebook needs the accompanying script and vendor directory. No Mathematica execution or new observational likelihood fit is claimed.
