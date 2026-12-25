# Causal IHD Stress Response: Normalization, Backreaction, Fluctuations, and Nonlinear Validity

**IHD-MEM-005 / EXT-MEM-05 · 28 November 2026 · Observation Extensions v1.9.0**

Research addendum following MEM-002, MEM-003 and MEM-004. The four requested developments are carried out in order. Every new numerical result is a dimensionless finite-mode benchmark. No astronomical image, spectrum, catalogue, or observational likelihood is fitted in this release.

## Principal result and scope

The declared homogeneous action now supports a complete computational chain from fixed initial quantum covariances to conserved mean stress, self-consistent FLRW expansion, intrinsic density–pressure fluctuations, and fixed-redshift distances. Its first source-matching test also exposes an obstruction: **the simplest canonical occupation/variance dictionary does not produce IHD's stationary Gamma Energy Floor in the tested expanding solution.** That dictionary cannot be promoted to the microscopic IHD source.

This is a useful exclusion of one proposed identification. It is not an exclusion of all microscopic IHD models. The new implementation remains a conditional homogeneous module; the adopted IHD background and its protected calibration retain their existing status. Its comparison with that background is reported openly, including disagreement.

| Ordered item | Completed development | Scientific disposition |
|---|---|---|
| 1. Source matching | Explicit energy trace / metric stress relation, stationary PSD dictionary, volume/state/vacuum accounting and transport test | Candidate canonical dictionary fails floor stationarity in the benchmark; physical NETP normalization remains open |
| 2. Coupled mean | Einstein–Hilbert completion, algebraic initial constraint, coupled mode/geometry evolution, continuity and constraint checks | Closed finite-dimensional initial-value problem under stated assumptions; not a full spatial IHD action |
| 3. Fluctuations | Two-time 2×2 density–pressure noise, Gaussian contraction, positivity, thermal line FDT and cyclic work | Intrinsic stress covariance implemented; stochastic metric propagation and full metric passivity remain open |
| 4. Validity and distances | Finite perturbation survey across modes/states/durations, fixed-redshift distances and a constrained parameter family | Tested numerical envelope and conditional cosmography; no finite-k Weyl or cluster-image prediction |

## Conventions and inherited action

Set $c=1$. Keep $\hbar$, the reduced Planck mass squared $M^2=(8\pi G)^{-1}$, and coordinate volume $V_c$ explicit in the equations. Numerical examples set $\hbar=M^2=1$. They have no asserted SI amplitude.

The independent real canonical modes are counted once. The same fixed canonical basis is used for the mean, response and noise. Their action is

\[
S_Q=\frac12\sum_q\int dt\,N\left[(\mathcal DQ_q)^2-F_q(a,H)Q_q^2\right],
\qquad \mathcal D=N^{-1}\partial_t,\quad H=\mathcal D\ln a,\quad V=V_ca^3.
\tag{1}
\]

No factor $a^3$ is inserted into this canonical kinetic term. The finite normalization cell is declared, not derived from a spatial field theory or a periodic-box spectrum. A continuum measure, degeneracies, boundary conditions and counterterms require further microscopic input.

Define

\[
u_q=(\kappa_q/a)^2,\quad W=e_0^2H^2+rH^4,\quad F_q=u_q+W/u_q,
\quad W_1=2e_0^2H+4rH^3,\quad W_2=2e_0^2+12rH^2.
\tag{2}
\]

Here $e_0^2\ge0,r\ge0$. Choosing $r=4$ is the inherited off-background homogeneous promotion of the running accessibility scale. It does not establish the full covariant action. The benchmark uses the independent value $e_0^2=0.7$; **it does not set $e_0^2=4\alpha_I$** from a fitted matter fraction.

For $P_q=\mathcal DQ_q$, write $X_q=\langle Q_q^2\rangle$, $Y_q=\langle\{Q_q,P_q\}/2\rangle$, $Z_q=\langle P_q^2\rangle$. All states here are centered Gaussian states with no cross-mode correlations. Their equations and uncertainty condition are

\[
\mathcal DX=2Y,\qquad \mathcal DY=Z-FX,\qquad \mathcal DZ=-2FY,
\qquad XZ-Y^2\ge\hbar^2/4.
\tag{3}
\]

The action-derived homogeneous stress inherited from MEM-003 is

\[
\rho_Q=\frac1{2V}\sum_q\big[Z_q+(F_q-HF_{q,H})X_q\big],
\qquad
p_Q=\frac1{6V}\sum_q\big[-aF_{q,a}X_q+\mathcal D(F_{q,H}X_q)\big].
\tag{4}
\]

It obeys $\mathcal D\rho_Q+3H(\rho_Q+p_Q)=0$ using (3). The pressure is obtained by variation, not defined from this continuity equation.

## 1. Matching the metric stress to the NETP and PSD

### 1.1 The source definition stays upstream

Revision 15.4 defines the stationary Gamma Energy Floor by the Norm Energy Trace Product:

\[
\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),\qquad
\widehat N_I=\frac1{2\pi}\int d\omega\,\widehat S_I(\omega).
\tag{5}
\]

The Energy Floor Integral is the PSD evaluation of (5), not an independent definition. Revision 15.4 §§2, 11 requires the microscopic channel, normalization and stationary transport to precede matter-fraction inference. Its mismatch-channel PSD is not automatically the unprojected floor PSD. [I1]

If the trace returns energy density, the spectral measure or $N_I$ must already contain the appropriate density normalization. A second factor $1/V$ must not be inserted. For a finite discrete convention one can instead take the trace as a mode sum and place $1/V$ explicitly in $N_I$. The code below uses that latter candidate convention and labels it as an assumption.

### 1.2 An exact candidate dictionary and its correction

Let $\Omega_q=\sqrt{F_q}$, and define the instantaneous canonical occupation by

\[
n_q^{\mathrm{inst}}+\tfrac12
=\frac{Z_q+F_qX_q}{2\hbar\Omega_q}.
\tag{6}
\]

This is the occupation defined by the instantaneous oscillator Hamiltonian in the fixed canonical basis. It is not a basis-independent particle counter and is not yet IHD's $N_I$.

The trial identification

\[
E_{A,q}=\hbar\Omega_q,\qquad
(N_I^{\mathrm{can}})_{qq}=\frac{n_q^{\mathrm{inst}}+1/2}{V}
\tag{7}
\]

gives

\[
\epsilon_{\mathrm{can}}=\frac1{2V}\sum_q(Z_q+F_qX_q),\qquad
\boxed{\rho_Q=\epsilon_{\mathrm{can}}-\frac{H}{2V}\sum_qF_{q,H}X_q.}
\tag{8}
\]

The final term is the lapse/metric response of the frequency. It is present even though the oscillator Hamiltonian is positive. Therefore $\rho_Q=\epsilon_{\mathrm{can}}$ is generally false. An energy-weighted spectral integral alone does not supply the gravitational source without this variation.

There is a stronger algebraic warning. For an instantaneous unsqueezed Gaussian state, $X_q=\hbar(n_q+1/2)/\Omega_q$, $Z_q=F_qX_q$, and

\[
\rho_{Q,q}=\frac{\hbar(n_q+1/2)}{V\sqrt{F_q}}
\left(u_q-\frac{rH^4}{u_q}\right).
\tag{9}
\]

Thus a mode can have positive $E_A$ and negative metric density when $rH^4>u_q^2$. A positive occupation operator cannot absorb this correction and retain a universally valid positive-energy NETP interpretation. This does not by itself prove a ghost; stability requires the appropriate constrained action and spatial degrees of freedom.

### 1.3 What a stationary PSD can identify

For a genuinely stationary thermal oscillator, with the convention $S_{QQ}^{\mathrm{sym}}(\omega)=\int d\tau\,e^{i\omega\tau}\langle\{Q(\tau),Q(0)\}/2\rangle$,

\[
S_{QQ}^{\mathrm{sym}}(\omega)
=\frac{\pi\hbar(2n+1)}{2\Omega}
\left[\delta(\omega-\Omega)+\delta(\omega+\Omega)\right].
\tag{10}
\]

The trial normalization $S_I^{\mathrm{can}}=\Omega S_{QQ}^{\mathrm{sym}}/(\hbar V)$ integrates to $(n+1/2)/V$. Both signs of frequency occur; adding an extra factor of two would double count them. A detector's normally ordered spectrum has a different vacuum convention and cannot silently replace this symmetrized spectrum.

On an expanding nonstationary background, the object directly computed here is $W(t,t')$, with two independent times. An instantaneous Wigner transform need not be positive. A positive finite-window periodogram is window dependent and integrates a time-weighted variance; it is not automatically an instantaneous stationary $N_I$. Accordingly no measured microscopic IHD PSD is claimed in this release.

The retained finite-mode vacuum term is finite and explicit. If a reference vacuum is subtracted, its full tensor must be subtracted using a reference state evolved on the same geometry. The difference of two such conserved tensors remains conserved. Subtracting an instantaneous scalar zero-point energy at every time generally requires additional variation/transport terms. This release performs no such subtraction and no continuum renormalization.

### 1.4 Stationarity and matching to the adopted source

Using (3), the candidate trace obeys

\[
\dot\epsilon_{\mathrm{can}}
=\frac1{2V}\sum_q\dot F_qX_q-3H\epsilon_{\mathrm{can}},
\qquad \dot F_q=aF_{q,a}H+F_{q,H}\dot H.
\tag{11}
\]

Stationarity requires the right-hand side to vanish. Neither positive covariance nor oscillator unitarity enforces this balance. Finite closed mode evolution does not provide the required spectral transport law by assumption.

There is also a distinction between the floor and the adopted IHD gravitating background. On that branch, $\rho_I=\epsilon_I F_I(\Delta)$, with $F_I(\Delta)=1-(\operatorname{artanh}\Delta+\Delta)/L_{\log}$. At a common specified geometry, a successful microscopic completion must establish

\[
\rho_Q=\epsilon_I F_I(\Delta),\qquad
p_Q=-\rho_Q-\frac13\frac{d\rho_Q}{d\ln a},\qquad
\dot\epsilon_I=0,
\tag{12}
\]

along with the adopted scale/bridge identifications, independently of a target $\Omega_m$. If one specifically tries $\epsilon_I=\epsilon_{\mathrm{can}}$, (8) additionally requires

\[
\frac{H}{2V}\sum_qF_{q,H}X_q
=\epsilon_{\mathrm{can}}[1-F_I(\Delta)].
\tag{13}
\]

Equations (11)–(13) are matching conditions, not identities supplied by the mode action. The numerical example fails the necessary stationarity condition (11). No amplitude is retuned to repair it. No additional IHD fluid is added to the same mode energy, which would risk counting the proposed source twice.

**Disposition 1:** the matching derivation and explicit counterexample are complete. The microscopic channel, density measure, stationary spectral transport and independent normalization remain open. Future source candidates can now be rejected or accepted against explicit conditions.

## 2. Self-consistent homogeneous modes and expansion

### 2.1 Gravitational completion and acceleration

For this conditional branch add the flat homogeneous Einstein–Hilbert action with its usual boundary term removed,

\[
S_g=-3M^2V_c\int dt\,Na^3H^2,
\tag{14}
\]

and separately conserved dust/radiation, $\rho_m=\rho_{m,1}a^{-3}$, $\rho_r=\rho_{r,1}a^{-4}$, $p_m=0,p_r=\rho_r/3$. The suffix 1 labels density at $a=1$; these inputs are not density fractions. No cosmological constant or separately normalized IHD fluid is present.

In proper time $N=1$, write

\[
p_Q=p_0+J\dot H,
\quad J=\frac1{6V}\sum_q\frac{W_2}{u_q}X_q,
\tag{15}
\]

\[
p_0=\frac1{6V}\sum_q\left[
\left(2u_q+\frac{-2W+2HW_1}{u_q}\right)X_q
+\frac{2W_1}{u_q}Y_q\right].
\tag{16}
\]

Collecting the pressure's acceleration term gives the explicit equation

\[
\boxed{(2M^2+J)\dot H
=-\left(\rho_m+\tfrac43\rho_r+\rho_Q+p_0\right).}
\tag{17}
\]

Together with $\dot a=aH$ and (3), this is a finite coupled system. Since $W_2\ge0$, $X_q>0$ and $M^2>0$, its acceleration coefficient is positive in the declared domain. That establishes regularity of this homogeneous acceleration solve, not the absence of spatial ghosts or gradient instabilities.

### 2.2 Initial constraint without a target Hubble rate

The constraint is

\[
\mathcal C=3M^2H^2-\rho_m-\rho_r-\rho_Q=0.
\tag{18}
\]

Supply the initial covariance independently, before solving for $H_i$. At fixed $a_i,X_i,Y_i,Z_i$, let $y=H_i^2$. Then

\[
A_4y^2+B_2y-C_0=0,
\quad A_4=\sum_q\frac{3rX_q}{2Vu_q},
\quad B_2=3M^2+\sum_q\frac{e_0^2X_q}{2Vu_q},
\quad C_0=\rho_m+\rho_r+\sum_q\frac{Z_q+u_qX_q}{2V}.
\tag{19}
\]

The unique expanding root is evaluated without subtractive cancellation:

\[
H_i^2=\frac{2C_0}{B_2+\sqrt{B_2^2+4A_4C_0}},
\tag{20}
\]

with $C_0/B_2$ when $A_4=0$. No $H_0$, fitted $\alpha_I$, or target density fraction is used to choose this root.

Using the total continuity equation and (17) gives

\[
\dot{\mathcal C}=3H\left[2M^2\dot H+\rho_{\rm tot}+p_{\rm tot}\right]=0.
\tag{21}
\]

The code therefore evolves the constraint without repeatedly projecting onto it or renormalizing the source. Independent finite differences of the stress check continuity; direct evaluation checks the Friedmann residual. The uncertainty determinant $XZ-Y^2$ is also monitored through independent tests.

### 2.3 Fixed benchmark specification

| Input | Value |
|---|---|
| Units | $c=\hbar=M^2=1$ |
| Normalization cell | $V_c=50$ |
| Geometry endpoints | $a_i=0.4, a_o=1$ |
| Mode constants | $\kappa=(2.4,4.1), e_0^2=0.7, r=4$ |
| Preparation frequencies | $\omega_{\mathrm{prep}}=\kappa/a_i=(6,10.25)$ |
| Initial occupations | $n=(0,0.3)$ in that preparation basis |
| Initial moments | $X_i=\hbar(n+1/2)/\omega_{\mathrm{prep}}, Y_i=0, Z_i=\hbar(n+1/2)\omega_{\mathrm{prep}}$ |
| Other sources | $\rho_{m,1}=0.8, \rho_{r,1}=0.0002$ |

The preparation frequency is not recomputed after solving (20). The observer is the event $a=1$, not an arbitrarily fixed integration time. The derived $H_o$ has no conversion to km/s/Mpc in this example.

**Disposition 2:** the conditional homogeneous mean problem is solved and validated. Comparison with the adopted IHD expansion is a shape comparison, $H(z)/H_o$ for each background. These illustrative inputs do not recover that expansion and are not presented as a calibrated cosmology.

## 3. Density–pressure fluctuations, FDT and passivity

### 3.1 Two-time Gaussian derivation

Let $R_q=(Q_q,P_q)^T$ and $J_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$. The fundamental matrix obeys

\[
\dot S_q(t)=\begin{pmatrix}0&1\\-F_q(t)&0\end{pmatrix}S_q(t),\quad S_q(t_i)=I,
\qquad
W_q(t,t')=S_q(t)\left(\Sigma_{q,i}+\frac{i\hbar}{2}J_2\right)S_q(t')^T.
\tag{22}
\]

Here $\Sigma_i=\begin{pmatrix}X_i&Y_i\\Y_i&Z_i\end{pmatrix}$, and $W_{ij}=\langle R_i(t)R_j(t')\rangle$. This is evolved independently of the three-moment ODE and checked against it.

Set $B_q=F_{q,H}$, $C_q=F_q-HF_{q,H}$, $D_q=-aF_{q,a}+\dot F_{q,H}$. Then

\[
\widehat T_A(t)=\frac1{2V(t)}\sum_qR_q(t)^TM_{A,q}(t)R_q(t),
\quad M_{\rho,q}=\begin{pmatrix}C_q&0\\0&1\end{pmatrix},
\quad M_{p,q}=\begin{pmatrix}D_q/3&B_q/3\\B_q/3&0\end{pmatrix}.
\tag{23}
\]

The cross term is symmetrically ordered. In this noise calculation the mean geometry and its $\dot H$ are fixed classical coefficients; (17) is not substituted as an operator equation for each stress fluctuation.

Wick contraction of centered independent Gaussian modes yields the connected ordered matrix

\[
K_{AB}(t,t')=\langle\Delta\widehat T_A(t)\Delta\widehat T_B(t')\rangle
=\sum_q\frac{\operatorname{Tr}\!\left[M_{A,q}(t)W_q(t,t')M_{B,q}(t')W_q(t,t')^T\right]}{2V(t)V(t')}.
\tag{24}
\]

The last operation is an ordinary transpose, not a Hermitian conjugate. The commutator part of $W$ is necessary: discarding it gives an erroneous vacuum energy variance. The requested noise is

\[
\boxed{N_{AB}(t,t')=\tfrac12\langle\{\Delta\widehat T_A(t),\Delta\widehat T_B(t')\}\rangle
=\operatorname{Re}K_{AB}(t,t').}
\tag{25}
\]

It obeys $N_{AB}(t,t')=N_{BA}(t',t)$. For real test functions $f_A(t)$, its smeared quadratic form is the variance of a Hermitian operator and is nonnegative. Positivity therefore applies to the full time-and-channel block matrix, not to the sign of every cross-correlation entry. The finite-mode calculation avoids continuum coincidence divergences; it does not renormalize a continuum stress distribution. [E1]

### 3.2 An exact stationary matrix benchmark

For one stationary oscillator at $a=1,H=0$, let $\Omega=\kappa$, $n=(e^{\beta\hbar\Omega}-1)^{-1}$, and $q_0=\hbar^2\Omega^2/V^2$. Then

\[
N(\tau)=q_0n(n+1)
\begin{pmatrix}1&1/3\\1/3&1/9\end{pmatrix}
+\frac{q_0(2n^2+2n+1)}{18}\cos(2\Omega\tau)
\begin{pmatrix}0&0\\0&1\end{pmatrix}.
\tag{26}
\]

In the ground state, density variance vanishes because the state has definite oscillator energy, while pressure still fluctuates. At finite temperature, the conserved energy variance contributes a static, zero-frequency term. These are independent checks on factors, ordering and vacuum treatment.

For a force coupled through $H_{\rm int}=-f_B\widehat T_B$, the retarded susceptibility is

\[
\chi^R_{AB}(t,t')=-\frac2\hbar\Theta(t-t')\operatorname{Im}K_{AB}(t,t').
\tag{27}
\]

This stress-conjugate force response is not the complete metric response: the latter has geometric vertices, contact terms and boundary terms already treated in MEM-003/004.

At the nonzero thermal spectral lines $\omega=\pm2\Omega$,

\[
\widetilde N(\omega)=\hbar\coth(\beta\hbar\omega/2)\operatorname{Im}\widetilde\chi^R(\omega).
\tag{28}
\]

At $+2\Omega$, the respective pressure coefficients of $\pi\delta(\omega-2\Omega)$ are $q_0(2n^2+2n+1)/18$ and $\hbar\Omega^2(2n+1)/(18V^2)$. The identity follows from the Bose occupation. The conserved-energy $\delta(\omega)$ contribution in (26) is tracked separately; it must not be recovered by dividing a vanishing commutator by zero frequency.

The nonstationary expansion retains $N(t,t')$. No stationary frequency-domain FDT is imposed on it. The stationary/thermal conditions matter, as in the stochastic-gravity treatments. [E1]

### 3.3 Passive cycles and what remains outside the calculation

For a cyclic stationary pressure force, the quadratic work is

\[
W^{(2)}=\int\frac{d\omega}{2\pi}\,
\omega\,\operatorname{Im}\widetilde\chi^R_{pp}(\omega)|\widetilde f(\omega)|^2\ge0.
\tag{29}
\]

An independent finite oscillator evolution with $f(t)=\varepsilon\sin^4(\pi t/T)$, zero outside $0<t<T$, checks the sign and convergence to (29). Its stiffness is $F_f=\Omega^2[1-2f/(3V)]$. This verifies passivity of the specified thermal force channel. It does not establish global metric passivity, stability of squeezed states, irreversible damping, a decoherence rate, or an Einstein–Langevin solution.

Replicating independent cells at fixed intensive mean density keeps the mean unchanged while reducing density noise as $1/\text{number of copies}$. Consequently matching a mean density does not determine fluctuation amplitude or a microscopic cell size. That missing normalization cannot be supplied by the existing cosmological calibration alone.

**Disposition 3:** the requested stress covariance and its controlled benchmarks are implemented. Intrinsic noise has not yet been propagated through constrained metric dynamics to an observable.

## 4. A tested nonlinear range and one fixed-redshift distance example

### 4.1 Finite metric survey

Each survey case first solves its own coupled homogeneous mean with the same independently specified microscopic constants, gravity, dust/radiation and volume. The mode sets are $(1.2,1.8)$, $(2.4,4.1)$, $(6,9)$. States are preparation-basis vacuum, $n=0.5$ unsqueezed, and $n=0.2$ with squeeze parameter $s=0.3$. The squeezed moments are $X=\hbar(n+1/2)e^{2s}/\omega_{\rm prep}$, $Z=\hbar(n+1/2)\omega_{\rm prep}e^{-2s}$, $Y=0$.

The response is then tested against an **externally prescribed homogeneous metric path** about that mean:

\[
g_{00}=-(1+2\varepsilon\nu),\quad
g_{ij}=a^2(1+2\varepsilon\zeta)\delta_{ij},\qquad
T_\varepsilon=T_0+\varepsilon T_1+\tfrac12\varepsilon^2T_2+O(\varepsilon^3).
\tag{30}
\]

The initial covariance is fixed exactly to the coupled solution's initial state. The Hessian implementation now accepts that explicit covariance, including squeezed states; the previous occupation-based interface remains supported.

The compact pulse is $\zeta=\sin^4[\pi(t-0.05T_o)/\tau]$ within its support and zero outside, with $\nu=0.2\zeta$. Durations are $\tau/T_o=0.2,0.5,0.8$. Both amplitude signs are tested at $0.001,0.003,0.01,0.03,0.05,0.1$, giving 27 cases and 324 independent finite histories. The metric signature remains admissible over this grid.

Acceptance requires both:

1. At most **1% total-stress error** in each channel, normalized by that exact channel's maximum absolute value over the sampled history.
2. At most **10% response error**, normalized by the maximum absolute finite change $T_\varepsilon-T_0$ in each channel.

The second criterion prevents a small perturbation from appearing accurate merely because its unperturbed stress is large. A tested bound is the largest contiguous prefix of sampled amplitude magnitudes passing both signs. It is a sampled envelope, not a rigorous error bound between sample points or for arbitrary pulses.

These finite metric paths do not solve the perturbed Einstein equations. This experiment tests the stress functional's Taylor expansion. In particular, short pulses can generate appreciable $\delta H$ and $\delta\dot H$ even at small metric amplitude. A universal amplitude-only validity threshold is not justified.

### 4.2 Distances on the genuinely coupled mean

For observer event $a(t_o)=a_o$, determine each emission time by $a(t_e)=a_o/(1+z)$. In flat geometry,

\[
\chi(z)=\int_{t_e(z)}^{t_o}\frac{dt}{a(t)},\quad
D_C=a_o\chi,\quad D_A=\frac{a_o\chi}{1+z},\quad D_L=a_o(1+z)\chi.
\tag{31}
\]

The geometric lensing-distance ratio is

\[
\frac{D_{ls}}{D_s}=\frac{\chi(z_s)-\chi(z_l)}{\chi(z_s)}.
\tag{32}
\]

The implementation integrates conformal time along with the coupled ODE and solves the emission event at every requested redshift. Independent quadrature of $\int_0^z dz'/H(z')$, observer-endpoint checks and distance reciprocity validate this calculation. A chosen pair $z_l=0.4,z_s=1.2$ is illustrative; it is not an analysis of a particular MACS0416 multiple-image system.

For a separate constraint-preserving nonlinear distance example, change the independently supplied dust density through $\rho_{m,1}(\lambda)=0.8(1+\lambda)$. Keep all mode constants, initial mode covariances, volume and $a_o$ fixed. Re-solve the initial constraint and the full evolution for each $\lambda$. Five-point centered differences estimate first and second **parameter** derivatives, with step-halving checks. These derivatives are not mislabeled as the external metric Hessian. Both emission and observer times shift consistently with the solution.

Comparison to the existing IHD validation background uses its declared $\Omega_m=0.30,\Omega_r=0.00009$ and internally solved bridge parameter. Each curve is shown in its own $H_oD_A$ units. This isolates shape; it does not make the inputs identical or compare absolute calibrated physical distances.

**Disposition 4:** distances and a nonlinear accuracy envelope are implemented for declared examples. A cluster lensing signal still requires the finite-k Weyl response, source/cluster model and observational covariance. Homogeneous background agreement would not by itself determine those perturbative operators. [E2]

## Controls and reproducibility

The frozen calibration $H_0=67.777941,\Omega_m=0.307511457,\Omega_I=0.692398543,\Omega_r=0.00009$ is unchanged and is not an input to the new finite-mode normalization. The historical closure pair, old sharp susceptibility branch, retired frozen accessibility scale, and quarantined matter-fraction trial are not reopened.

| Ledger family | Update in this addendum | Remaining gate |
|---|---|---|
| MF-01–MF-04 | Explicit candidate state/measure/trace and failed stationarity test | Physical channel, independent microscopic PSD and stationary transport |
| P-B1-01–P-B1-04 | A single chosen homogeneous action now generates conserved response and self-consistent mean dynamics | Full covariant spatial action and complete state-dependent stress functional |
| P-B1-05 | Stationary thermal force-channel passivity/FDT checks | Full metric passivity under the chosen physical source prescription |
| P-B1-06–P-B1-10 | No closure claimed | Finite-k constraints, kinetic/gradient analysis, sound speed, gauge G6b and Weyl response |
| P-B1-11–P-B1-12 | Conditional homogeneous distance map | Finite-k ray/lensing prediction and validated observational likelihood |
| FND-01/FND-06 | Conditional homogeneous action/metric variations extended | Covariant microscopic completion |

The controlling master ledger is not silently rewritten. This append-only research disposition records conditional progress and a failed source candidate. No item is called empirically confirmed or IHD-unique-verified.

Run `python run_validation.py` for the full offline suite. Run `python run_causal_completion.py` to reproduce the four ordered examples, the 324-history survey, CSV tables, two-time covariance archive, JSON results and summary figure. The survey takes longer than the test suite. No randomness, network data or cosmological parameter fitting enters these examples.

Implementation: `ihd_causal_completion.py`; state-aware Hessian extension: `ihd_metric_stress_second.py`; independent checks: `test_causal_completion.py`. The previously published example outputs are preserved with their original versions and assumptions.

## References

- **[I1]** IHD Revision 15.4, *Open-Item Closure, Bridge-Corrected DESI Inference, Norm Energy Trace Product, and PSD Gate Freeze*, §§2, 4, 11, 13. [Source](https://chatgpt.com/library?file_id=libfile_5989e8cde1d88191969e85c635a61cf5&account_id=personal).
- **[I2]** IHD Master Open Item and Closure Ledger v1.0, controlled snapshot 2 September 2026. [Source](https://chatgpt.com/library?file_id=libfile_d6ed93896b308191b5777253b4dfe86a&account_id=personal).
- **[I3]** IHD-MEM-003, *Conserved Metric Stress Response*, 27 November 2026. [Source](https://chatgpt.com/library?file_id=libfile_0381cdb88f488191977758fbe81482d7&account_id=personal).
- **[I4]** IHD-MEM-004, *Second Metric Derivative*, 27 November 2026. [Source](https://chatgpt.com/library?file_id=libfile_afba1591141c8191b6c02f6b56592951&account_id=personal).
- **[E1]** B. L. Hu and E. Verdaguer, *Stochastic Gravity: Theory and Applications*, arXiv:0802.0658, especially noise-kernel positivity and the distinction between mean backreaction and fluctuations. [Primary paper](https://arxiv.org/abs/0802.0658). This addendum's finite-mode formulas are derived above; the paper supplies context, not a derivation of IHD's microscopic source.
- **[E2]** G. Gubitosi, F. Piazza and F. Vernizzi, *The Effective Field Theory of Dark Energy*, arXiv:1210.0201, §2.3: background evolution does not determine the higher-order perturbative operators. [Primary paper](https://arxiv.org/abs/1210.0201).

## Reproduced numerical results

The following tables are generated from `causal_completion_results/causal_completion_results.json` after the ordered run. Values retain the conditional units and scope defined above.

### Source and mean dynamics

| Diagnostic | Result |
|---|---|
| epsilon initial | 3.55508474707 |
| epsilon observer | 0.0906436779765 |
| endpoint fractional change | -0.974503089399 |
| max identity residual | 6.93889390391e-16 |
| max abs dlog epsilon dlog a | 4.08911353763 |
| H observer | 0.544653224377 |
| q observer | 0.553627611529 |
| max relative Friedmann residual | 1.64596214818e-13 |
| max relative continuity residual | 1.72254288543e-11 |
| min acceleration coefficient | 2.00257970428 |

The candidate trace falls by **97.45031%**. The independently chosen coupled example is decelerating at the observer. Neither fact is hidden by retuning a state or amplitude.

### Noise and thermal checks

| Diagnostic | Result |
|---|---|
| min block eigenvalue | -7.66170647955e-16 |
| max block eigenvalue | 10.3609729194 |
| positivity relative roundoff | -7.39477512308e-17 |
| final moment max absolute difference | 1.41914258123e-12 |
| Thermal nonzero-line FDT relative error | 0 |
| Observer density noise Nρρ | 0.00279317450083 |
| Observer density–pressure noise Nρp | 0.00124006545371 |
| Observer pressure noise Npp | 0.0013090478282 |

The very small negative eigenvalue is floating-point roundoff relative to the largest eigenvalue; the raw 50×50 covariance is reported without clipping. The test permits a relative negative tolerance of 10⁻¹¹.

The mode-sector instantaneous RMS ratios are σρ/|ρQ| = 0.588920 and σp/|pQ| = 1.139541. The total-density RMS ratio including the deterministic dust/radiation mean is 0.059386. These finite-cell fluctuations are not automatically small. A regular and accurately integrated mean equation does not establish controlled semiclassical metric fluctuations; their constrained propagation and physical coarse-graining remain necessary.

| Cyclic force amplitude | Exact absorbed work | Quadratic work | Relative difference |
|---|---|---|---|
| 0.02 | 1.930447255e-05 | 1.91662284e-05 | 0.0072129 |
| 0.01 | 4.808812395e-06 | 4.7915571e-06 | 0.00360119 |
| 0.005 | 1.200044613e-06 | 1.197889275e-06 | 0.00179928 |
| 0.002 | 1.918001652e-07 | 1.91662284e-07 | 0.000719397 |

### Tested metric-amplitude envelope

| Mode pair | Pulse duration / observer time | Linear bound across all states | Quadratic bound across all states |
|---|---|---|---|
| (1.2, 1.8) | 0.2 | 0.001 | 0.003 |
| (1.2, 1.8) | 0.5 | 0.003 | 0.01 |
| (1.2, 1.8) | 0.8 | 0.01 | 0.03 |
| (2.4, 4.1) | 0.2 | 0.003 | 0.01 |
| (2.4, 4.1) | 0.5 | 0.01 | 0.03 |
| (2.4, 4.1) | 0.8 | 0.01 | 0.05 |
| (6, 9) | 0.2 | 0.01 | 0.03 |
| (6, 9) | 0.5 | 0.03 | 0.05 |
| (6, 9) | 0.8 | 0.03 | 0.1 |

Across all 27 cases and both signs, the contiguous tested bounds are **|ε| ≤ 0.001 for linear response** and **|ε| ≤ 0.003 including the second derivative**. They satisfy both the 1% total-stress and 10% response criteria on the stated sample grids. Larger bounds for individual cases are recorded in the CSV; no universal threshold is asserted.

### Fixed-redshift distances

| z | Coupled D_A | Coupled D_L | Coupled H_o D_A | Reference IHD H_o D_A | Shape difference |
|---|---|---|---|---|---|
| 0.2 | 0.265295660 | 0.382025751 | 0.144494137 | 0.158881840 | -9.0556% |
| 0.5 | 0.444193823 | 0.999436101 | 0.241931598 | 0.293850990 | -17.6686% |
| 1 | 0.526904321 | 2.107617286 | 0.286980138 | 0.385449621 | -25.5467% |
| 1.4 | 0.528358438 | 3.043344605 | 0.287772127 | 0.405820444 | -29.0888% |

At z_l = 0.4, z_s = 1.2, D_ls/D_s = **0.517918954** for the coupled test model and **0.587597156** for the adopted IHD validation background. The different independently specified inputs make this an illustrative disagreement, not an observational model-selection result.

| Fractional dust-density change | Maximum linear distance/ratio error | Maximum quadratic distance/ratio error |
|---|---|---|
| 0.1 | 0.2724178% | 0.01960265% |
| 0.05 | 0.06905267% | 0.002488377% |
| 0.025 | 0.01738587% | 0.000313513% |

Step-halving changes the first numerical parameter derivative by at most 1.7912e-11 and the second by 3.5601e-08 in the declared output units. For a 5% dust-density change, the largest error falls from **0.06905%** at first order to **0.002488%** at second order. These are errors relative to independently integrated finite solutions.

### Verification outcome

**212 tests passed:** 184 prior tests and 28 new checks. No prior source-data file or published example output was recalibrated. Numerical agreement checks the equations and implementation under the declared assumptions; it is not observational confirmation.

The next source-level decision is concrete: derive a microscopic accessibility occupation/transport law that satisfies (5), (11)–(13), or change the proposed homogeneous completion with explicit provenance. A fit to the old floor amplitude alone cannot close that gap.
