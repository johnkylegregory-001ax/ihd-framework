# IHD-WEB-030 — Isolating compression at fixed expansion

Information Horizon Dynamics · 11 December 2026, Pacific · Continuation of WEB-029

**Result.** The missing coefficient is the irreducible clock-rest compression response at fixed expansion perturbation. A projection of the complete metric-response matrix isolates it without confusing it with the expansion stiffness. The stationary native kernel supplied by WEB-028 has zero projection in this direction. That zero does **not** select the physical compression coefficient: the tested canonical source has not matched the adopted cosmological background. An explicit family of actions proves that the background and expansion response leave this coefficient undetermined.

This closes the identification and non-uniqueness calculation. It supplies a concrete measurement prescription for a future coarse state/action, rather than an invented density normalization or another fitted matter component. The derivation stays at the macroscopic effective level.

## 1. Keep the two response channels separate

Use signature $(-+++)$, $c=1$, and the scalar clock $\tau=t+\pi$. The local coarse action from WEB-027–029 is

$$
S_I=\int d^4x\sqrt{-g}\left[P(\tau,X)-\frac{\mathcal B}{2}\mathcal J^2\right],
\qquad X=-g^{\mu\nu}\partial_\mu\tau\partial_\nu\tau,
$$
$$
P=-\mathcal V+\mathcal KX+\frac{\mathcal C_2}{2}(X-1)^2,
\qquad \mathcal J=\frac{\theta}{3}-\bar H(\tau),
\qquad \mathcal A=\mathcal K+2\mathcal C_2.
$$

Here $\theta=\nabla_\mu u^\mu$ for the unit future normal to the clock slices. $\mathcal V$ is the potential coefficient; $V_{\rm cell}$ below is proper cell volume. They are different quantities. The clock has time units, $X$ and $v=\dot\pi-\Psi$ are dimensionless, and $\mathcal J$ has inverse-time units. Thus $\mathcal K,\mathcal V,\mathcal C_2,\mathcal A$ have energy-density units and $\mathcal B$ has energy-density times time squared units.

On the separately conserved adopted background,

$$
\mathcal K=-\frac{\epsilon_I F_I'}6,
\qquad \mathcal V=\epsilon_I\left(F_I+\frac{F_I'}6\right),
\qquad {}'=\frac{d}{d\ln a}.
$$

These relations fix the background coefficients, not $\mathcal C_2$. The new action is a coarse matching target; it is not an additional copy of the earlier failed canonical source.

WEB-029 obtained the clock-rest source

$$
\boxed{\Delta_I\equiv\delta\rho_I-3Hq_I=2\mathcal A v},
\qquad T^0{}_i=\partial_iq_I.
$$

The trace-expansion operator separately contributes $\delta\rho_{\rm exp}=-HU$ and $q_{\rm exp}=-U/3$, so its contribution to $\Delta_I$ cancels. Its dynamics still matter through pressure, momentum, constraints and memory. It cannot be relabeled as an independent missing Poisson density.

## 2. Project the complete metric response

For the homogeneous reference used in WEB-028, perturb lapse and coordinate expansion by $n=1+\eta$ and $h=H(1+\xi)$. At linear order, in unitary clock gauge,

$$
v=-\eta,\qquad J\equiv\delta\mathcal J=H(\xi-\eta),
\qquad
\begin{pmatrix}\eta\\\xi\end{pmatrix}
=T\begin{pmatrix}v\\J\end{pmatrix},
\quad T=\begin{pmatrix}-1&0\\-1&H^{-1}\end{pmatrix}.
$$

At fixed background $H>0$, a contact-complete quadratic response matrix transforms as

$$
\boxed{R_{vJ}=T^TR_{\eta\xi}T.}
$$

This is a statement about a specified linear-source response experiment. All first-variation, measure, reference, and source-path terms must already be assigned consistently when constructing $R$. A Hessian on a nonlinear metric path has additional first-derivative chain-rule terms; the projection does not remove those terms by itself. In a nonstationary two-time response, the corresponding formula is $T(t)^TR(t,s)T(s)$, with differential contacts and endpoints retained.

To test the truncation, allow a diagnostic mixed term:

$$
\frac{L^{(2)}}{V_{\rm cell}}
=\mathcal A v^2+\mathcal C_{vJ}vJ-\frac{\mathcal B}{2}J^2.
$$

Then the local Hessian is

$$
\frac{R_{vJ}}{V_{\rm cell}}
=\begin{pmatrix}2\mathcal A&\mathcal C_{vJ}\\
\mathcal C_{vJ}&-\mathcal B\end{pmatrix}.
$$

The mixed coefficient is a diagnostic, not a newly selected IHD parameter. A nonzero native mixed response would require extending the minimal two-operator truncation. With $d=(1,1)^T$,

$$
\boxed{\mathcal A=\frac{d^TR_{\eta\xi}d}{2V_{\rm cell}},
\qquad
\mathcal C_2=\frac{d^TR_{\eta\xi}d}{4V_{\rm cell}}-\frac{\mathcal K}{2}.}
$$
$$
\boxed{\mathcal B=-\frac{R_{\xi\xi}}{V_{\rm cell}H^2}.}
$$

The compression contraction contains all four matrix entries. For a general causal matrix, use $R_{\eta\xi}+R_{\xi\eta}$ without assuming reciprocity. A frequency-dependent result is a response kernel, not automatically a local coefficient. The displayed coefficient identification requires a controlled low-frequency, low-gradient expansion.

## 3. What the inherited kernel actually contains

WEB-028 supplies, for its stationary finite canonical reference,

$$
R_{\eta\xi}^{\rm native}(\omega)
=[\chi(\omega)-D]
\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

Its contact $D$ and retarded susceptibility $\chi$ were derived from the same Hamiltonian. Therefore

$$
\boxed{d^TR_{\eta\xi}^{\rm native}(\omega)d=0}
$$

at every frequency in that stationary reference. Its projected mixed row also vanishes. Changing positive mode weights rescales the available expansion response but does not change this null direction. The summed source operator is the stationary Hamiltonian, explaining the absence of retarded response in that channel. It does not imply zero energy noise or zero fluctuations.

There is an essential boundary to this result. WEB-022/026 showed that this canonical source dictionary does not supply the required background density and negative pressure simultaneously. Its missing coarse background, state, volume/reference and spatial terms cannot be assumed absent. Consequently the null projection is **not** a physical prediction $\mathcal A=0$, $\mathcal C_2=-\mathcal K/2$, or $\mathcal C_2=0$ for a correctly matched IHD action. It establishes what information this particular supplied kernel lacks.

## 4. A direct proof of non-identifiability

For any smooth function $f(\tau)$, add

$$
\delta P=\frac{f(\tau)}2(X-1)^2.
$$

On $X=1$, both $\delta P$ and its first variation vanish. The adopted background and the pure expansion coefficient remain unchanged. Its second $X$ derivative is $f$, however, so

$$
\mathcal C_2\longrightarrow\mathcal C_2+f,
\qquad \mathcal A\longrightarrow\mathcal A+2f.
$$

This proves that expansion matching alone cannot select the compression response. Stability can constrain an allowed interval; it does not in general select one value. The freedom of operators that begin at quadratic perturbative order is standard in effective field theory [E1]. The construction here specifies that freedom in the retained IHD variables.

Today's inherited coefficients are $\mathcal K/\epsilon_I=0.00106649978655$ and $\mathcal V/\epsilon_I=0.979907408957$. Four illustrative members share exactly the same background density, pressure and chosen expansion coefficient:

| $\mathcal C_2/\mathcal K$ | $\mathcal A/\mathcal K$ | Intrinsic $c_s^2=\mathcal K/\mathcal A$ |
|---:|---:|---:|
| 0 | 1 | 1 |
| 0.5 | 2 | 0.5 |
| 4.5 | 10 | 0.1 |
| 49.5 | 100 | 0.01 |

These are unselected counterexamples, not fits. The common numerical $\mathcal B=0.2$ in the script is a scaled control, not a physical normalization. The intrinsic $P(X)$ sound speed is not the entire gravity-coupled dispersion when the expansion operator is present.

![Same background, different compression response](01_compression_identifiability.png)

## 5. The spatial experiment that would supply the missing coefficient

Use Newtonian scalar potentials and a scalar shift $g_{0i}=\partial_i\beta$. For $\kappa=k/a\ne0$,

$$
J=-\dot\Phi-H\Psi-\dot H\pi+\frac{\kappa^2}{3}(\pi+\beta).
$$

An external metric probe can keep expansion fixed while changing clock compression:

$$
\boxed{\pi=\Phi=0,\qquad \Psi=-v,
\qquad \beta=-\frac{3Hv}{\kappa^2}\quad\Longrightarrow\quad J=0.}
$$

This is an **off-shell source experiment** used to determine the constitutive response. Do not first impose the Einstein constraints; that would mix the material response with gravitational feedback. The shift prescription is for nonzero $k$ and is not a regular $k=0$ limit. The homogeneous algebraic projection is a separate reference construction.

For the minimal action, a zero $J$ history with zero initial expansion memory gives $U=0$. At $\pi=0$, the response is $\delta\rho_I=2\mathcal A v$, $\delta p_I=2\mathcal K v$, $q_I=0$. A mixed $vJ$ operator can excite expansion momentum even at $J=0$; its density and momentum pieces must be combined in $\Delta_I$ before extracting compression. The target remains the full matrix projection, with any additional operators explicitly included.

The matching measurement is

$$
\boxed{\left.\frac{\delta\Delta_I}{\delta v}\right|_J
=2\mathcal A}
$$

in the local instantaneous limit. A nonlocal state instead yields a two-time, finite-$k$ kernel. The source calculation must specify the physical spatial measure, lapse and shift vertices, covariance transport, preparation, contacts and reference prescription. Internal spectral $q$ labels cannot be silently substituted for spatial $k$.

## 6. Verification and disposition

The executed code passes 13 symbolic identities, including the independent lapse variation $d^2[nP(n^{-2})]/dn^2=2\mathcal A$ at $n=1$. Fifty random matrix controls reproduce the congruence with maximum absolute error $1.51\times10^{-13}$. The native compression projection is numerically zero. An independent finite metric derivative of the exact $P(X)$ density agrees with $2\mathcal A$ to $1.32\times10^{-10}$ in the declared scaled units.

The frequency plot uses $\omega+0.01i$ only as a numerical retarded regulator. It is not a measured or derived damping rate. No new calibration, observed image analysis, abundance fit or microscopic mechanism is claimed.

![Projected inherited response](02_projected_native_response.png)

**Closed at this scope:** channel projection, finite-$k$ fixed-expansion probe, counterexample family, and exact identification of the missing constitutive measurement. **Still open:** the physical state/action that supplies that measurement, its normalization, the full spatial causal kernel, and joint growth/lensing validation. The next useful task is to evaluate the fixed-$J$ response from a declared spatial coarse action and transported full covariance. Repeating the background calculation cannot determine it.

## Sources and reproduction

- WEB-027: coarse background stress and the independent $\mathcal C_2$ coefficient. [Source](https://chatgpt.com/library?file_id=libfile_9893761b855481918c52ab473ecad291&account_id=personal).
- WEB-028: joint lapse–expansion response with its contact and null direction. [Source](https://chatgpt.com/library?file_id=libfile_43c98cf2b62081919dea4074bae74957&account_id=personal).
- WEB-029: density–momentum cancellation, full constraints and memory. [Source](https://chatgpt.com/library?file_id=libfile_564c0ae6faf8819188200b3419c9ca70&account_id=personal).
- [E1] G. Gubitosi, F. Piazza and F. Vernizzi, *The Effective Field Theory of Dark Energy*, JCAP 02 (2013) 032, [arXiv:1210.0201](https://arxiv.org/abs/1210.0201). General EFT framework; it is not evidence for an IHD source identification.

Run `python compression_projection.py`. The executed notebook captures actual outputs and both figures. Input hashes, CSV tables, dependency versions, and the continuation record are included in the package. Historical checks are not counted as newly executed checks.
