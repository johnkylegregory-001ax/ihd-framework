# PSD gate normalization: FDT amplitude, Branch A closure, and the UV obstruction

Working note, third-analyst audit. It implements and checks the PSD Gate
Normalization Derivation Note (IHD Rev 15.5, Step 5, 18 October 2026) against its
own cross-check addendum (18 October 2026). Both were provided as a matched pair:
a derivation and an independent audit of it. This note records what the
derivation gets right, what the cross-check correctly objects to, and the exact
repair the gate still needs. Checked in `notebooks/psd-normalization.Rmd`.

Verdict up front (agreeing with the cross-check): the FDT fixes the amplitude of
the **canonical (BKM)** spectrum and the Branch A algebra and numbers all check,
including the corrected **0.166%** precision budget. But the **symmetrized**
spectrum that enters `n_I` is UV-divergent under the q-only gate, and BKM
normalizes `G_I` (canonical), not `S_sym`. So this **advances PSD-3 but does not
close the PSD gate.** The gate stays OPEN pending a declared `chi''_I`, a finite
spectral tail/renormalization, and the object-reconciliation below.

Standard results **standard**; IHD constructions **IHD**; open **open**;
correction-needed **correction**.

## 1. What the FDT fixes (verified identity)

**standard** For a KMS state at inverse temperature `beta` and accessibility mode
`A_q` with retarded response `chi''_I(omega,q)`, the Kubo canonical (BKM)
spectrum and its zeroth moment are

    Phi~_q(omega) = 2 chi''_I(omega,q)/(beta omega),                         (1)
    G_I(q) = int domega/(2pi) Phi~_q(omega) = k_B T chi_I(0,q)   (Kramers-Kronig). (2)

The symmetrized (Callen-Welton) spectrum that physically enters `n_I` is the same
object times the quantum factor:

    S_sym(omega,q) = (beta hbar omega/2) coth(beta hbar omega/2) Phi~_q
                   = hbar coth(beta hbar omega/2) chi''_I(omega,q).          (3)

**Verified:** on a test Lorentzian `chi'' = chi0 omega gamma/(omega^2+gamma^2)`,
the canonical zeroth moment `int C_K/2pi = chi0/beta` exactly (30-digit residual
0). So once `chi''_I` and `beta` are declared, there is **no free amplitude** in
the canonical spectrum. The derivation note is right about this.

## 2. The object-swap (correction, from the cross-check)

**correction** The BKM zeroth moment (2) normalizes `G_I` — the **canonical**
spectrum. The trace `n_I` uses the **symmetrized** spectrum (3). These are
different objects:

    int S_sym = int [x coth x] C_K,   x = beta hbar omega/2,   x coth x >= 1.   (4)

For one line at `omega_0`, `(int S_sym)/(int C_K) = x0 coth x0`, which is 1 only
in the classical limit `hbar omega << k_B T`. At a cold horizon reference
(`k_B T/hbar = H/2pi ~ 3.5e-19 s^-1` at H0) essentially every mode is deep in the
quantum regime, where `x coth x >> 1`. **Calling `G_I` the normalization of the
symmetrized trace is a change of object** — the derivation note's §1->§3 step
conflates them. `G_I` (canonical, finite) is correct; `n_I` (symmetrized) is a
different, larger, and potentially divergent quantity.

## 3. The UV obstruction: the q-only gate does not regularize (correction)

**correction** The gate `E_acc = Theta(Delta^-1 - A_q)` depends on `q` and the
accessibility operator but has **no frequency dependence**. It restricts which
modes contribute; it does not make the retained modes' frequency integral finite.
The Lorentzian makes this explicit: as `|omega| -> inf`, `coth(beta hbar omega/2)
-> sgn(omega)`, so

    S_sym(omega) ~ hbar chi0 gamma/|omega|,                                   (5)
    int_{-Omega}^{Omega} domega/(2pi) S_sym = (hbar chi0 gamma/pi) ln(Omega/gamma) + O(1). (6)

**Verified (analytically):** the integrated symmetrized variance over
`[gamma, Omega]` is `(hbar chi0 gamma/pi) ln(Omega/gamma)`, which grows without
bound as `Omega -> inf`; the increments are equal per equal log-step (a true
logarithm). The canonical moment is finite (`chi0/beta`). **The symmetrized
trace diverges; the q-only gate cannot cut it.** PSD-8 stays open.

*Auditor's note on method:* evaluating this divergence by numerical quadrature
over ~12 decades underflows and falsely appears to converge; the honest check is
the closed-form logarithm. (My first notebook pass used quadrature and I caught
the artifact — recorded here so the next analyst uses the analytic form.)

**The repair (named, not supplied).** Either (a) a physical `chi''_I` whose
symmetrized tail falls faster than `1/|omega|`, or (b) a stated
bandwidth/counterterm with demonstrated cutoff-independence, plus convergence of
the q integral and a consistent treatment of the zero-point term. None is in the
baseline.

## 4. Branch A closed form and the numbers (verified, conditional)

**IHD** Given `X = n_I M_1/2` independently (i.e. assuming a valid finite PSD,
which §3 shows is not yet in hand), Branch A with `E_*0 = 2 hbar H_eps` and
`H_eps^2 = 8 pi G eps_I/(3 c^2)` closes in closed form:

    eps_I = (32 pi G hbar^2/(3 c^2)) X^2,                                     (7)
    H_eps = (16 pi G hbar/(3 c^2)) X,     r = H_eps/H0 proportional X.        (8)

**Verified against the registry (arithmetic after H_eps = 56.971069 km/s/Mpc):**

| Quantity | recomputed | note value | rel. diff |
|---|---|---|---|
| X = n_I M_1/2 | 1.4070669e42 m^-3 | 1.4070669e42 | ~1e-9 |
| eps_I | 5.4792955e-10 J/m^3 | 5.4792955e-10 | ~1e-9 |
| E_*0 = 2 hbar H_eps | 2.4305222e-33 eV | 2.4305222e-33 | ~1e-9 |
| r = H_eps/H0 | 0.84011422 | 0.84011428 | 7e-7 |

These are a **regression check**, not an independent prediction: `X` is supplied,
not derived (§3 is unclosed), and `X = 1.40707e42` descends from the anchor
`eps_I = alpha_I rho_c0`, which D15.2-6/D15.3 keep prohibited upstream (using it
as input returns its own anchor, circularity ratio >> 1).

## 5. The 0.166% precision correction (verified; corrects Rev 15.3)

**correction (valid)** Rev 15.3 stated `n_I, M_1/2` must be supplied "to better
than 0.33% combined." But under Branch A `eps_I proportional X^2` (eq. 7), so

    delta eps_I/eps_I = 2 delta X/X   =>   sigma_X/X < 0.33%/2 = 0.165% (~0.166%). (9)

**Verified:** 0.33%/2 = 0.165%, consistent with the note's 0.166% and Rev 15.5's
`sigma_r/r < 0.166%`. The 0.33% figure is correct for `eps_I`; the 0.166% is the
correct figure for `X = n_I M_1/2`. The joint budget must carry the covariance:
`(sigma_X/X)^2 = (sigma_n/n)^2 + (sigma_M/M)^2 + 2 Cov(n,M)/(nM)`. This is a
genuine, source-logged correction to Rev 15.3 and is folded into the honesty
ledger (DISCREPANCIES.md).

## 6. PSD-1..8 status after this note (matches the cross-check)

| Gate | Status | Note |
|---|---|---|
| PSD-1 channel/units | OPEN | names A_q, chi'', beta; no full channel/volume/Fourier convention |
| PSD-2 positivity | OPEN | scalar passive FDT positive; no Hermitian cross-spectrum/matrix test |
| PSD-3 normalization | **ADVANCED, not closed** | FDT fixes canonical amplitude; symmetrized trace object-swap + UV divergence remain |
| PSD-4 inertia | OPEN | no finite I_+/-, M_Z from a supplied microscopic spectrum |
| PSD-5 transport | OPEN | no stationarity/boundary-flux check |
| PSD-6 amplitude | OPEN | no mismatch PSD S_Phi, projected variance/covariance |
| PSD-7 provenance | PARTIAL | dated/cited; no independent chi'' preceding comparison |
| PSD-8 convergence | OPEN | Lorentzian symmetrized tail diverges; no cutoff/renorm shown |

## 7. Relation to the Jewel/PSD bridge (this session) and what closes it

**IHD** This advances the normalization leg from the *cosmological* side (FDT +
Branch A), exactly where my earlier `jewel-psd-bridge` note left PSD-3 open. The
two are complementary: the bridge showed PSD-4 (shape) and PSD-6 (coherence)
dissolve from the Jewel occupation; this note shows PSD-3's *amplitude* is
FDT-fixed in the canonical spectrum. **What still blocks closure is one declared
physics input `chi''_I(omega,q)`** — a microscopic Hamiltonian + accessibility
operator in a specified state (Track B8), with a Lehmann form
`chi''_AA(omega) = (pi/hbar) sum_nm (p_n - p_m)|A_nm|^2 delta[omega-(E_m-E_n)/hbar]`
for a discrete candidate — plus the frequency-tail repair of §3. The qubit labels
|0>,|1> alone do not supply the energies, matrix elements, linewidths, or
continuum limit that a finite PSD needs.

**Decisive next calculation (both PDFs agree):** declare `chi''_I` from a
microscopic Hamiltonian; declare `beta` and the Fourier/volume convention; choose
a finite physical tail or renormalization; reconcile the gate with the
unprojected floor (use the projector once); compute `n_I, M_1/2`, their
covariance, and the transport residual; freeze before comparing to the registry
or matter-fraction data.

## 8. Honest summary

The derivation note supplies a valid **conditional** route: FDT -> canonical
amplitude -> Branch A fixed point, with correct numbers and a correct 0.166%
budget. The cross-check is right that it does **not** close the gate: (i) BKM
normalizes the canonical `G_I`, not the symmetrized trace; (ii) the symmetrized
trace is UV-divergent under a q-only gate. Both are reproduced here. The missing
element is the physics input `chi''_I` and a finite-tail prescription. PSD-3 is
**advanced**, the PSD gate is **open**.


## 9. Qualification added 13 December 2026: stationary spectral weight

[WEB-031](../cosmic-web/studies/IHD-WEB-031/IHD-WEB-031_Spectral_Normalization.md) makes the covariance normalization explicit and carries forward the nonzero constant energy noise already present in WEB-028/030.

For a centered Hermitian observable in a Gibbs reference, with fixed source operator and convergent moments,

    S_sym(omega) = 2 pi C0 delta(omega) + hbar coth(beta hbar omega/2) chi''_reg(omega),
    G_K = C0 + chi_R(0)/beta = chi_T/beta.

Here C0 is the covariance in exactly conserved/equal-energy sectors, chi_R is the isolated retarded response and chi_T the isothermal susceptibility. The earlier regular Lorentzian calculation is unchanged. Identifying the *full* canonical moment with chi_R(0)/beta requires C0=0; a response spectrum alone cannot reconstruct an unspecified stationary delta weight. Metric contacts are separate from this fixed-operator response.

WEB-031 also distinguishes the information action spectrum (s/m^3) from energy-source noise (J^2 s for an extensive energy). The latter cannot be substituted into the NETP. Its finite canonical map is N_I = L Sigma L^dagger/V, with L defined by the action and basis; the full normal and pair matrices remain available. Neither this map nor the static correction selects physical modes per volume or closes PSD-8.

The recorded WEB-028 stationary reference has differing effective beta values for its current mode Hamiltonian, so a single-temperature KMS relation is not exact there. Its direct covariance/response calculation remains valid. This is a qualification of equilibrium FDT's scope, not a new state choice or a repaired background-source match.


## 10. Qualification added 13 December 2026: horizon count and the physical state

[WEB-032](../cosmic-web/studies/IHD-WEB-032/IHD-WEB-032_Horizon_Normalization.md) restores Revision 16.1's existing horizon relation before assigning any new bulk mode measure. With I_epsilon = S_therm/k_B, E_0 = 2 hbar H_epsilon and zeta_I = 1,

    U_epsilon/E_0 = I_epsilon/(4 pi),
    X_H = epsilon_I/E_0 = I_epsilon/(4 pi V_epsilon)
        = 3 H_epsilon/(16 pi c ell_P^2).

In the bare spectral trace this is X_H = n_I M_(1/2). It equals an unweighted n_I only when the shape moment is one, or when n_I was explicitly defined as an energy-equivalent count. Neither quantity is automatically a literal mode density. Substituting X_H into the Branch-A expression in section 4 returns epsilon_I = 3 c^2 H_epsilon^2/(8 pi G) identically. The horizon relation does not independently select H_epsilon.

A further, explicitly conditional test asks whether the same retained canonical modes can carry the full horizon entropy and energy. For a fixed finite set of bosonic normal modes,

    H_can = sum_j E_j (n_j + 1/2),   E_j >= E_gap > 0,
    S(rho) <= x_c U/E_gap,           x_c = 2 asinh(1/2) = 0.962423650119207.

Here S is in nats and U includes the half-quantum energy. The comparison Gibbs partition at beta_c = x_c/E_gap obeys Z <= 1; nonnegative relative entropy proves the bound for all finite-energy, finite-entropy states, including correlated and non-Gaussian states. It is not a physical equilibrium assumption.

The joint identification S(rho) = I_epsilon and U = U_epsilon requires E_gap/E_0 <= x_c/(4 pi) = 0.0765872406325083. If the native norm energies are oscillator quantum energies, the bare spectrum at the floor reference H = H_epsilon has E_gap >= E_0 and cannot meet this condition. It would need at least 13.057 times the floor energy to carry the full horizon entropy. The separately labelled running substitution strengthens the bound. These are conditional matching bounds, not observed matter fractions.

The result identifies a missing entropy/state/metric-energy dictionary. It does not establish that horizon entropy equals coarse-mode entropy, promote canonical energy to complete metric stress, select a subtraction or softer sector, or repair the previous pressure/response failures. Physical spectral amplitude and continuum PSD-8 remain open. Full assumptions, source provenance and executed controls are in WEB-032.


## 11. Qualification added 13 December 2026: coarse bath normalization and metric source

[WEB-033](../cosmic-web/studies/IHD-WEB-033/IHD-WEB-033_Coarse_State_and_Metric_Energy.md) uses Revision 16.1 section 13's existing bath-induced ground shift to distinguish the physical objects that the preceding entropy test must match.

For a specified equilibrium total action and free-bath reference at the same beta and external geometry,

    Z_ex = Z_total/Z_B,
    exp(-beta H_mf) = Tr_B exp(-beta H_total)/Z_B,
    H_mf = F_ex 1 - ln(rho_S)/beta.

The normalized retained state does not supply F_ex; the complete partition ratio does. Its thermodynamic derivatives are

    U_ex = <H_mf + beta partial_beta H_mf>,
    S_ex = S_vN + beta^2 <partial_beta H_mf> = S_total - S_B.

Entropy is in nats. These are conditional equilibrium identities; they do not assert that the cosmological sector is globally KMS. The finite coupled ground state has nonzero retained entanglement entropy while S_ex=0. Its excess energy includes the bare retained energy, interaction and change of bath energy. The full normal and pair covariance must be retained. A temperature-dependent mean-force level spacing is not a new physical propagation gap to insert into WEB-032.

Integrating out the Gaussian bath yields the Schur kernel and its determinant together. The zero-temperature log determinant reproduces the inherited ground-shift integral. Its first and second external variations retain all counterterm, reference, contact and state contributions. A declared metric coupling and physical mode measure are still required before those derivatives become IHD stress. Reference-bath stress must be counted once in the total source.

A separate geometric restriction follows from the existing coarse clock: a local term -integral sqrt(-g) A theta/3 with constant A is a boundary term. Its bulk lapse and scale sources vanish. A varying coefficient, a distinct bath-derived rate, or a nonlocal influence functional must be varied on its own terms; none is equivalent to reading a positive AH number as the density of that constant-coefficient action. A constant volume term gives vacuum-form stress but does not derive its amplitude or supply the missing compression response.

The stationary geometric horizon entropy remains an action-defined quantity. No identity equating it with either reduced-state entropy or thermodynamic excess entropy is established here. Physical IHD bath normalization/friction, metric dependence, mode measure, the WEB-030 compression coefficient and continuum PSD-8 remain open. The finite study is a dictionary and source audit, not a cosmological abundance fit or a new microscopic theory.

## 12. Qualification added 13 December 2026: gapped bath spectrum and metric vertices

[WEB-034](../cosmic-web/studies/IHD-WEB-034/IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.md) analytically continues Revision 16.1's finite Ohmic band, reproduces its three printed ground-energy controls, and makes its already stated below-band inertial regime explicit:

    gamma_hat_B(s) = (2 gamma_B/pi)[atan(omega_2/s) - atan(omega_1/s)],
    gamma_hat_B(s) = delta_Z_B s + O(s^3),
    delta_Z_B = (2 gamma_B/pi)(1/omega_1 - 1/omega_2),
    Im D_R(omega) = -J_B(omega),
    J_B(omega) = gamma_B omega inside (omega_1, omega_2), zero outside.

Thus the band strength gamma_B does not equal a dissipative floor coefficient when the floor lies below omega_1. The frozen linear model has zero bath absorption there while retaining a ground-energy shift and elastic/inertial response. The inherited conditional K = gamma_B/(3 pi H_gamma,crossing) relation can still constrain band strength if the floor quantum is identified with the leading band shift; it does not derive a floor relaxation rate. The mean geometric coefficient 3H alone does not specify an Ohmic bath or its noise.

The canonical response also has isolated bound poles. The ideal hard upper edge produces an additional pole above the band. With unit canonical inertia, the full sum is

    sum_b Z_b + (2/pi) integral_band d omega omega Im chi_R(omega) = 1.

Four resolved pole/continuum controls satisfy this sum to within 8.08e-13. A continuum-only spectrum misses finite weight; this is canonical normalization, not a cosmological fraction. Bath-force noise can vanish below the gap while the coordinate has bound-mode fluctuations. A gapped linear bath does not dynamically choose the occupation of an undamped pole. Global KMS, if used, is an additional preparation assumption. General states still require the full normal and pair covariance matrices.

Kernel differentiation must retain lapse/frequency-measure changes, parameter derivatives, counterterms, reference terms and second-variation contacts. A family gamma_B(X) = gamma_0[1 + b_X (X-1)^2/2] has the same background spectrum and first coupling derivative but different second derivatives. Under an explicitly assumed local contribution P_bath = -n_mode Delta_E0, with fixed mode density solely for this counterexample, it changes C2 by -n_mode b_X gamma_0 partial_gamma Delta_E0. The spectrum therefore does not determine compression without a physical metric coupling. A static Euclidean Hessian is not automatically the causal source response.

Bound-sector preparation, the physical mode measure, bath metric dependence, independent band-strength normalization and continuum PSD-8 remain open. WEB-032's conditional entropy–energy bound and WEB-030's source-matching requirements are not removed. The finite-band calculation makes the missing inputs more specific; it does not yet supply a clustered gravitational source or a lensing prediction.

## 13. Qualification added 17 December 2026: logarithmic spectral measures

[WEB-035](../cosmic-web/studies/IHD-WEB-035/IHD-WEB-035_Logarithmic_Spectral_Measure.md) implements the author's equal-logarithmic-interval proposal. With x = log10(omega/omega_ref), d omega = ln(10) omega dx. The canonical continuum density per decade is therefore (2 ln(10)/pi) omega^2 Im chi_R. Isolated poles retain their integrated weights Z_b; a zero-frequency atom, if present, remains separate because it has no finite logarithmic coordinate. The canonical sum is unchanged. A stationary matrix-valued density with one frequency argument transforms entrywise with the same positive Jacobian. General two-frequency covariance requires transforming both measures; the scalar controls do not replace the full normal and pair matrices or impose a diagonal IHD state.

The accepted L = 73.028468 corresponds to 31.7158606742 decades. This is a representation of the supplied range, not a derived level spacing, physical mode measure or instrument resolution. Changes of reference and logarithm base preserve the integrals. Fixed logarithmic bins are integrated adaptively; midpoint sampling alone can miss hard-edge structure. No rescaling is used to enforce normalization.

The canonical real-frequency response, the Euclidean determinant integration density, and a ground-energy allocation across real bath frequencies are distinct. WEB-035 declares a uniform coupling path J -> lambda J, with the counterterm scaled consistently, to obtain the additive allocation

    Delta E_i = (hbar/2pi) integral dnu A_i(nu) ln(1+A(nu))/A(nu),
    A = sum_i A_i = nu gamma_hat_B(nu)/(nu^2 + Omega^2),
    sum_i Delta E_i = Delta E_0.

At first order in gamma_B the real bath-frequency contribution per decade is (hbar gamma_B ln(10)/2pi) omega/(Omega+omega). It approaches a constant when the band lies high above the retained frequency and coupling scale. The constant contribution is a consequence of the inherited spectral density and approximation, not of the coordinate change itself. Interacting-band allocations depend on the declared coupling path even when their total energy is identical; this is not a uniquely measured energy spectrum. The canonical poles must not be added again as separate energy increments to the already complete determinant allocation.

The physical state, bound-sector covariance, independent mode measure, band strength, metric coupling, compression response and full continuum PSD-8 remain open. In a later metric variation, changes to a logarithmic reference or bin boundary must be separated from genuine changes to the spectrum. This representation does not generate a gravitational amplitude or close the previous source-matching requirements.

## 14. Qualification added 17 December 2026: a declared metric completion

[WEB-036](../cosmic-web/studies/IHD-WEB-036/IHD-WEB-036_Metric_Completion_and_Compression.md) supplies a conditional proper-volume, single-clock completion of the inherited bath ground-energy contribution. It declares U(tau,X) = n_mode(tau,X) e(tau,X) and Gamma_local = -integral sqrt(-g) U, with X = -g^{mu nu} partial_mu tau partial_nu tau and no factor of one half. This measure is a matching assumption, not an independently derived IHD mode count. A covariant single-oscillator action alone does not supply it.

The resulting local source and coefficients are

    T_mu_nu = -U g_mu_nu - 2 U_X partial_mu tau partial_nu tau,
    rho = U - 2X U_X,  p = -U,
    K = -U_X,  C2 = -U_XX,  A = -U_X - 2U_XX  (at X=1).

The clock equation supplies the conservation identity. In the declared local truncation the quadratic spatial clock action is A dot(pi)^2 - K (grad pi)^2, with intrinsic c_s^2 = K/A. These are local source/sign checks, not a complete finite-k gravity-coupled dispersion. Fixed proper multiplicity with constant proper energy gives vacuum-form stress; conserved count with constant per-mode energy gives zero pressure. The prescriptions are physically distinct and neither measure is selected here.

For a common physical spectral rescaling, proper frequencies scale by s(X), finite oscillator couplings by s(X)^2, and the counterterm scales consistently. The inherited continuum parameters Omega, gamma_B and both band edges all scale by s. The ground shift then obeys e(X) = s(X)e0 exactly, with unchanged logarithmic width. With fixed proper multiplicity and a=s_X(1), b=s_XX(1), the coefficient is C2 = -n_mode b e0.

That result requires the state response. The full finite Gaussian ground-state identity is E_XX = <H_XX> - chi_R(H_X,H_X;0), with all reference terms subtracted consistently. In the common-scaling family the contact is (a^2+b)e0 and the static susceptibility is a^2 e0, so the squared-slope term cancels. Twenty-four full-matrix controls verify the derivative and lapse identities without replacing the normal and pair covariance matrices by diagonal occupations. This ground-state result does not override the thermal/BKM and stationary-weight qualifications in section 9.

The retarded source has pair poles at sums of coupled normal frequencies. The inherited low mode therefore limits the instantaneous approximation even if the bath begins at high frequency. A local coefficient is justified only within a controlled low-probe-frequency regime; the actual cosmological state and finite-k causal kernel remain necessary. The excess energy's reference stress must be counted elsewhere or restored when forming the total source.

Physical selection of the mode measure, clock/metric coupling, amplitude, state and full continuum PSD-8 remains open. The study computes definite coefficients for declared candidates and their source response; it does not identify a unique physical IHD coupling or infer a clustered mass fraction from the chosen curvature.

## 15. Qualification added 17 December 2026: state-dependent metric response

[WEB-037](../cosmic-web/studies/IHD-WEB-037/IHD-WEB-037_State_Dependence_and_Metric_Response.md) evaluates the missing state derivative for declared protocols. Under WEB-036's physical common scaling s(X), let a = s_X(1), b = s_XX(1) and hold the proper-volume multiplicity n_mode fixed. An isolated adiabatic state retains its mode populations and has E_ad(X) = s(X) E0. A frozen covariance in the original coordinates is not that transported state.

For a stationary Gibbs comparison at fixed coordinate temperature T0, the local temperature is T_local = T0 / N = T0 sqrt(X). The restricted hydrostatic generator uses U_hs(X) = n_mode F(T0 sqrt(X), s(X)), not the temperature-dependent mean energy. With k_B = 1 and baseline E, entropy S and heat capacity C_V,

    U_X / n_mode = a E - T S / 2,
    U_XX / n_mode = b E - T C_V (a - 1/2)^2 + T S / 4,
    A_hs / n_mode = -(a + 2 b) E + 2 T C_V (a - 1/2)^2.

The formal density is n_mode (1 - 2a) E. For the quadratic lapse source, the equilibrium correction relative to the isolated static response is

    R_NN_eq - R_NN_iso = n_mode T C_V (1 - 2a)^2
                       = n_mode beta C_NN_stationary,
    C_NN_stationary = (1 - 2a)^2 Var(H0).

This is section 9's conserved covariance contribution in the metric channel, with contacts retained. The exact physical law s(X) = sqrt(X) leaves N s(N^-2) = 1, hence gives zero lapse density and response at every temperature in this restricted completion. Thermalization does not repair that particular coupling. Hydrostatic derivatives are not automatically real-time compression coefficients; the physical state and a controlled causal limit remain necessary.

Full covariance transport is checked against independently propagated finite perturbations for thermal, non-KMS and squeezed preparations. The normal and pair matrices are retained. Pure energy-basis dephasing leaves populations and energy variance unchanged, so it does not by itself supply thermal redistribution. A separately supplied Markov population rate would add the transfer Gamma_rel / (Gamma_rel - i omega), but no rate is selected or identified with geometric 3H, the gapped-bath strength or an inherited decoherence fraction.

Thermodynamic reference differences remain signed. The finite coupling-induced excess heat capacity changes sign at the scaled T/(hbar Omega) = 0.4274916528 while the complete system has positive heat capacity. This is neither a cosmological temperature nor a demonstration of a dynamical ghost. Reference stress must be restored or counted once in the complete source.

The inherited non-KMS state is not reset to Gibbs. The next physical input is a coarse population/energy-exchange kernel and its consistent noise/preparation; the actual metric law, physical mode measure, independent amplitude, finite-k gravity and continuum PSD-8 remain open.

## 16. Qualification added 17 December 2026: conserved exchange and coupling

[WEB-038](../cosmic-web/studies/IHD-WEB-038/IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.md) starts from the resolved/unresolved covariance current already derived in WEB-017/022/025. For the counterterm-complete finite bath with g_j = g_j(xi), its coarse coupling force is

    <H_xi> = sum_j g_j' [g_j <Q^2> / omega_j^2 - <Q x_j>].

The counterterm and cross-covariance both contribute. Promoting the externally prescribed coupling coordinate to a declared dynamical coarse driver gives compensating power. In the inherited homogeneous canonical measure,

    dot rho_Q + 3H (rho_Q + p_Q) = Q_xi,
    dot rho_xi + 3H (rho_xi + p_xi) = -Q_xi,
    Q_xi = dot xi Tr(F_xi Sigma_qq) / (2 V).

The source follows from the same action; geometric work and interaction energy are retained. This conditional canonical measure is not silently identified with fixed proper multiplicity. The deterministic driver and full covariance control demonstrate conservative exchange, not irreversible thermalization or a native IHD interaction.

For a Gibbs linear thermodynamic comparison with only total energy conserved, the internally relaxing population susceptibility is

    Delta chi_internal = beta [Var(B_d) - Cov(B_d,H)^2 / Var(H)].

B_d is the energy-diagonal part of the metric vertex. The population energy moment vanishes while explicit metric work remains; this is the first-order fixed-entropy condition, not an exact finite microcanonical covariance identity. Additional conserved quantities require additional projections.

For common physical spectral scaling, B_d = (1 - 2 s_X) H, so this internal population contribution is zero. WEB-037's full fixed-temperature covariance correction therefore cannot be assigned to closed internal redistribution without accounting for its thermal partner. This restriction is specific to the homogeneous population channel; it does not remove contacts, coherent response, driver response or spatial transport.

A separate two-sector coarse thermal reduction with positive heat capacities gives

    Delta chi_NN(omega) = T C_R C_U / (C_R + C_U) (d_R - d_U)^2
                         times Gamma_ex / (Gamma_ex - i omega),
    Gamma_ex = conductance times (1/C_R + 1/C_U).

Its sector noises are equal and opposite, preserving total energy. The conductance needs the projected current memory from the physical coupling and state; no rate is inferred from 3H, the gapped bath or a decoherence fraction. The native metric vertex must determine any coupling difference. Signed thermodynamic excesses are not assigned positive reservoir heat capacities. The physical state, mode measure, independent amplitude, finite-k response and continuum PSD-8 remain open.

## 17. Qualification added 17 December 2026: coupling selection rules

[WEB-039](../cosmic-web/studies/IHD-WEB-039/IHD-WEB-039_Coupling_Selection_Rules.md) differentiates the inherited homogeneous canonical action at fixed mode label and scale factor. For F = p^2 + W/p^2, W = A H^2 + B H^4, its diagonal lapse coefficient is

    d(p) = 1 - H F_H/(2F) = (p^4 - B H^4)/(p^4 + W).

A and B are independent off-background coefficients, not values fixed by an abundance. With u = ln[p/W^(1/4)] and eta = H W_H/(2W), the mirror branches have equal oscillator energy but

    d(u) - d(-u) = eta tanh(2u).

Holding u fixed during the metric variation moves the canonical label and instead gives the common coefficient 1 - eta/2. That is a different physical variation, not an equivalent logarithmic representation. The full lapse operator also retains its pair part; this diagonal result does not remove metric contacts, coherent response or the complete gravitational constraints.

Different couplings alone do not create relaxation. At frozen geometry the native free quadratic action conserves every normal-mode occupation. For a separately declared thermal exchange law dot x = -L(D^-1 x + d h), with positive D = diag(T C_i), the columns of Q span the conserved null space of L and

    D_perp = D - D Q (Q^T D Q)^-1 Q^T D,
    chi_population(0) = d^T D_perp d.

For a graph Laplacian, this response is nonzero exactly when Ld is nonzero: a coupling contrast must occur within an actual exchange component. A conditional Gibbs mirror-pair comparison gives (T C/2) eta^2 tanh^2(2u). It does not reset the inherited non-KMS state, select the physical spectral support, or fix branch degeneracies and mode density.

If spectral labels are physical momenta, homogeneous bilinear transfer between distinct mirror magnitudes violates momentum conservation unless a partner carries the difference. A declared positive candidate H_int = lambda (A_R - A_U)^dagger (A_R - A_U), lambda >= 0, uses opposite-momentum pair amplitudes. On the frozen resonance it commutes with free energy, total momentum and excitation number while failing to commute with the inherited diagonal metric source. Three complete invariant Fock sectors verify these statements. Detuning removes commutation with free energy; it does not violate conservation of a time-independent full Hamiltonian.

The pair current is -(2 lambda/hbar) Im <A_R^dagger A_U>, a fourth-order correlation. This extension therefore needs a higher-moment or justified projected closure; the quadratic covariance solver alone cannot provide its dynamics. State selection also matters: a free Gibbs state is unchanged by the resonant candidate and diagonal source, whereas a separately prepared interacting Gibbs state has a coherent response, verified in an exact two-pair sector. Neither preparation is assigned to IHD.

The candidate is not yet derived from the physical IHD interaction or completed as a causal spatial action. Its coefficient, interaction stress and metric contacts, preparation, memory/noise, physical measure, independent amplitude, finite-k response and continuum PSD-8 remain open. No irreversible rate, cosmic fraction or lensing normalization is inferred.


