# IHD-WEB-034 — Gapped bath spectrum, bound modes and metric vertices

Information Horizon Dynamics · 13 December 2026, Pacific · Continuation of WEB-033

**Result.** Revision 16.1's finite Ohmic band can supply a ground-energy shift and an inertial correction while supplying **zero on-shell dissipation below its lower edge**. Its canonical response contains isolated poles as well as a continuum. Both belong in the spectral normalization. The band does not, by relaxation alone, select the occupation of its undamped poles. Finally, identical background spectra and first metric derivatives can have different second metric derivatives. The compression coefficient therefore still requires an independently specified metric coupling.

The study uses the inherited band exactly as a frozen linear Gaussian model. It introduces no new cosmological fit, physical mode density, matter fraction, or microscopic origin. Revision 16.1 already states that the below-band effect is inertial; this continuation derives the retarded spectrum and makes the consequences for damping, state selection and metric matching explicit. Accepted revisions and the frozen WEB-001–030 archive are preserved.

## 1. Start with the inherited kernel

For a retained canonical coordinate with unit inertia, bare frequency $\Omega>0$, and the counterterm convention used in WEB-033, write

$$
D_E(s)=s^2+\Omega^2+s\widehat\gamma_B(s),\qquad \operatorname{Re}s>0,
$$
$$
\widehat\gamma_B(s)=\frac{2\gamma_B}{\pi}
\left[\arctan\frac{\omega_2}{s}-\arctan\frac{\omega_1}{s}\right],
\qquad 0<\omega_1<\omega_2.
$$

This is Revision 16.1 section 13's finite-band formula. We use $\gamma_B$ to distinguish **band strength** from a putative low-frequency friction coefficient. Frequencies and $\gamma_B$ have units of inverse time; $D_E$ and the spectral density below have units of inverse time squared. Computations set $\hbar=1$ and canonical inertia to one. The source-to-coordinate and physical-volume factors must be restored from an actual IHD action before interpreting these controls as gravitational source spectra.

For positive frequency, the convention is

$$
J_B(\omega)=\gamma_B\omega\,\mathbf1_{(\omega_1,\omega_2)}(\omega),
\qquad
\widehat\gamma_B(s)=\frac2\pi\int_{\omega_1}^{\omega_2}
\frac{J_B(\xi)}{\xi}\frac{s\,d\xi}{s^2+\xi^2}.
$$

The counterterm fixes $D_E(0)=\Omega^2$. A different counterterm or metric-dependent reference must be declared and varied explicitly, as in WEB-033. Nothing here removes the reference-bath contribution from the total gravitational source without accounting for it elsewhere.

## 2. Expand below the gap: inertia, not a constant friction term

At $|s|\ll\omega_1$,

$$
\widehat\gamma_B(s)=\delta Z_Bs
-\frac{2\gamma_B}{3\pi}(\omega_1^{-3}-\omega_2^{-3})s^3+O(s^5),
$$
$$
\boxed{\delta Z_B=\frac{2\gamma_B}{\pi}
\left(\frac1{\omega_1}-\frac1{\omega_2}\right)},
\qquad
D_E(s)=\Omega^2+(1+\delta Z_B)s^2+O(s^4).
$$

Thus $\widehat\gamma_B(0)=0$. The leading correction changes the coefficient of acceleration. It is not $\gamma_B\dot Q$ in the low-frequency equation. This is the explicit version of the inherited statement that the band only changes inertia below $\omega_1$.

The conclusion applies to this stationary linear kernel. Time-dependent couplings, frequency mixing, interactions, or an additional low-frequency continuum could change it. Those are additional inputs, not effects already contained in the displayed formula.

## 3. Continue to real frequency

Use $s=0^+-i\omega$, $\chi_R(\omega)=D_R(\omega)^{-1}$, and Fourier transform $\int dt\,e^{i\omega t}$. Away from the ideal band edges, for $\omega>0$,

$$
\operatorname{Re}D_R(\omega)=\Omega^2-\omega^2
-\frac{\gamma_B\omega}{\pi}
\ln\left|\frac{(\omega_2-\omega)(\omega_1+\omega)}
{(\omega_2+\omega)(\omega_1-\omega)}\right|,
$$
$$
\boxed{\operatorname{Im}D_R(\omega)=-J_B(\omega)}.
$$

Within the band,

$$
\operatorname{Im}\chi_R(\omega)
=\frac{J_B(\omega)}{[\operatorname{Re}D_R(\omega)]^2+J_B(\omega)^2}.
$$

Below the gap, the dissipative friction coefficient $J_B(\omega)/\omega$ is zero. This coefficient should not be confused with a pole's amplitude-decay rate, which also depends on the pole and its residue. Here the below-band pole is undamped in either sense.

If the bath is prepared in a KMS state at inverse energy $\beta$, its symmetrized force-noise spectrum is

$$
S_{\xi}^{\rm sym}(\omega)
=\hbar J_B(|\omega|)\coth\frac{\beta\hbar|\omega|}{2},
\qquad
S^{\rm sym}(\omega)=\int dt\,e^{i\omega t}
\frac12\langle\{\delta\xi(t),\delta\xi(0)\}\rangle.
$$

The force-noise spectrum vanishes below the gap in this model. The **coordinate spectrum need not vanish there**: it has the isolated poles described next. Omitting homogeneous/initial-state contributions and writing the entire coordinate spectrum as $|\chi_R|^2S_\xi$ would lose those modes. Global KMS for the coupled system is a separate state-preparation assumption.

## 4. Normalize the poles and continuum together

For $\Omega<\omega_1$, $\operatorname{Re}D_R(0)>0$ and $\operatorname{Re}D_R(\Omega)<0$. There is a positive pole below the bare frequency. At large separation from the band,

$$
\omega_b\simeq\frac{\Omega}{\sqrt{1+\delta Z_B}}.
$$

For an isolated positive root outside the band, the pole weight is

$$
\boxed{Z_b=\left[1+\frac{2\gamma_B}{\pi}
\int_{\omega_1}^{\omega_2}\frac{\xi^2\,d\xi}{(\xi^2-\omega_b^2)^2}\right]^{-1}}.
$$

This follows from $Z_b=-2\omega_b/D_R'(\omega_b)$. A useful antiderivative is

$$
-\frac{\xi}{2(\xi^2-\omega_b^2)}
+\frac1{4\omega_b}\ln\left|\frac{\xi-\omega_b}{\xi+\omega_b}\right|.
$$

For positive frequencies its contribution to $\operatorname{Im}\chi_R$ is $\pi Z_b\delta(\omega-\omega_b)/(2\omega_b)$. Because $\chi_R\sim-1/\omega^2$ at high frequency, the equal-time canonical commutator gives

$$
\boxed{\sum_{\text{all isolated }b}Z_b+
\frac2\pi\int_{\omega_1}^{\omega_2}d\omega\,
\frac{\omega J_B(\omega)}{[\operatorname{Re}D_R(\omega)]^2+J_B(\omega)^2}=1.}
$$

**The abrupt upper edge matters.** This ideal hard band also has a root above $\omega_2$: $D_R$ tends to positive infinity just above that edge and to negative infinity at large frequency. Its weight must be included in the exact sum. It can be exponentially close to the edge and numerically negligible in a weak, high-frequency band. The controls below deliberately resolve it. We do not claim to numerically resolve it for the enormous inherited band. Changing the upper-edge profile can change this feature.

| Scaled control $(\Omega,\gamma_B,\omega_1,\omega_2)$ | Below-band weight | Continuum weight | Upper-edge weight | Sum residual |
|---|---:|---:|---:|---:|
| $(1,2,2,8)$ | 0.641564005 | 0.358308017 | 0.000127979 | $8.08\times10^{-13}$ |
| $(1,4,2,8)$ | 0.482584259 | 0.487148510 | 0.030267232 | $5.33\times10^{-15}$ |
| $(1,8,2,8)$ | 0.326634044 | 0.395974973 | 0.277390983 | $<10^{-12}$ |
| $(1.5,6,3,6)$ | 0.566647072 | 0.234849324 | 0.198503603 | $<10^{-12}$ |

![Canonical spectral weight in a scaled control](01_bound_mode_spectral_weight.png)

In the second control, a continuum-only normalization misses **51.285149%** of the canonical weight. These percentages are a numerical normalization test, **not cosmological mass or energy fractions**.

The commutator sum fixes spectral weight for the declared canonical coordinate. It does not fix occupations. If the bound modes have a stationary Gaussian state diagonal in their normal-mode basis, with $\nu_b=\langle n_b\rangle+1/2$, then

$$
\langle Q^2\rangle_{\rm bound}
=\sum_b\frac{\hbar Z_b\nu_b}{\omega_b}.
$$

Global KMS would set $\nu_b=\tfrac12\coth(\beta\hbar\omega_b/2)$. The gapped bath's linear on-shell channel does not dynamically choose that value. A preparation/initial covariance is needed. General nonstationary or correlated states require the full normal and pair matrices $N,M$, including their cross terms; the scalar controls do not replace them. Neither canonical normalization nor this occupation formula supplies the physical number of modes per volume.

## 5. The energy shift survives the absence of floor damping

Subtracting the uncoupled retained oscillator from WEB-033's total-minus-free-bath ground energy gives

$$
\Delta E_0=\frac{\hbar}{2\pi}\int_0^\infty ds\,
\ln\frac{D_E(s)}{s^2+\Omega^2},
\qquad E_{\rm ex,0}=\frac{\hbar\Omega}{2}+\Delta E_0.
$$

For $\Omega,\gamma_B\ll\omega_1$, the inherited leading band contribution is

$$
\Delta E_0\simeq\frac{\hbar\gamma_B}{2\pi}L,
\qquad L=\ln(\omega_2/\omega_1).
$$

The logarithmic moment that shifts the ground energy differs from the inverse-frequency moment in $\delta Z_B$, and from the on-shell spectral density that produces absorption. A nonzero energy shift therefore does not establish nonzero low-frequency damping.

The code integrates in log frequency, uses a stable positive-axis arctangent identity, and includes the leading high-frequency tail analytically. For the inherited control $\Omega=1$, $\gamma_B=3$, $\omega_1=10^4$, it reproduces the printed values:

| $L$ | $E_{\rm ex,0}-\hbar\gamma_BL/(2\pi)$, $\hbar=1$ | Rev. 16.1 printed | $\delta Z_B$ | Below-band pole |
|---:|---:|---:|---:|---:|
| 5 | 0.499892644410 | 0.499893 | 0.000189699079 | 0.999905163953 |
| 20 | 0.499889060211 | 0.499889 | 0.000190985931 | 0.999904520710 |
| 72.83 | 0.499889060207 | 0.499889 | 0.000190985932 | 0.999904520710 |

The floor-frequency dissipative coefficient is zero throughout these controls. The last case's below-band weight is approximately $0.99980905$. Large-band results above concern the ground integral and low pole; they are not a claim of resolved numerical integration of the full high-band spectral sum.

![Ground shift and inertial correction depend differently on band width](02_shift_and_inertia.png)

The inherited conditional algebra

$$
K=\frac{\gamma_B}{3\pi H_{\gamma,\times}}
$$

remains algebraically valid **if** the floor quantum is identified with that leading band shift. It constrains a band-strength parameter under that identification. It does not derive a floor relaxation rate or justify setting $\gamma_B=3H$. The accepted $K$ remains fitted; no new normalization or cosmological parameter is selected here.

## 6. Vary the kernel with the metric inputs visible

For a constant lapse $\mathcal N$ in a frozen patch, proper frequency is $s=s_c/\mathcal N$, where $s_c$ is coordinate frequency. At fixed coordinate frequency,

$$
\delta D_E=2\Omega\,\delta\Omega
+(2s+\widehat\gamma_B+s\partial_s\widehat\gamma_B)\delta s
+s\left(\partial_{\gamma_B}\widehat\gamma_B\,\delta\gamma_B
+\partial_{\omega_1}\widehat\gamma_B\,\delta\omega_1
+\partial_{\omega_2}\widehat\gamma_B\,\delta\omega_2\right),
$$
$$
\delta s=-s\,\delta\ln\mathcal N,
\qquad
\partial_{\omega_1}\widehat\gamma_B=-\frac{2\gamma_B}{\pi}\frac{s}{s^2+\omega_1^2},
\qquad
\partial_{\omega_2}\widehat\gamma_B=+\frac{2\gamma_B}{\pi}\frac{s}{s^2+\omega_2^2}.
$$

In this scalar stationary setting,

$$
\delta\ln D_E=D_E^{-1}\delta D_E,
\qquad
\delta^2\ln D_E=D_E^{-1}\delta^2D_E-D_E^{-2}(\delta D_E)^2.
$$

For matrices the corresponding log-determinant identity is a trace with ordered matrix products; the scalar calculation is only a control. The first term in the second variation is a contact vertex. It cannot be inferred from the unperturbed susceptibility alone. Counterterm derivatives are included by varying the same kernel that came from the coupled action. The uncoupled reference, physical measure, temperature/preparation path and any geometric dependence of the basis also require their own variations.

For example, holding **proper** $\Omega,\gamma_B,\omega_1,\omega_2$ fixed gives

$$
\Delta E_{0,\rm coordinate}(\mathcal N)
=\frac{\hbar}{2\pi}\int_0^\infty ds_c\,
\ln\frac{D_E(s_c/\mathcal N)}{(s_c/\mathcal N)^2+\Omega^2}
=\mathcal N\Delta E_{0,\rm proper}.
$$

The frequency measure is essential. The code checks five lapse values; maximum absolute scaling residual is $1.78\times10^{-15}$ in the control units. This conditional constant proper-energy term has zero second derivative with respect to the constant lapse. It does not select the compression coefficient of a cosmological action whose metric/state dependence has not been matched.

Volume variation is also not fixed by a one-coordinate determinant. If $\Delta\epsilon_0=\mathfrak n\Delta E_0$, then

$$
\delta\Delta\epsilon_0=\Delta E_0\,\delta\mathfrak n
+\mathfrak n\,\delta\Delta E_0.
$$

A fixed proper density and a fixed total mode count give different volume derivatives. The physical mode measure must specify which variation is intended. The horizon energy-equivalent count of WEB-032 is not automatically this $\mathfrak n$.

## 7. An explicit spectral coupling that leaves compression undetermined

Use the inherited clock $X=-g^{\mu\nu}\partial_\mu\tau\partial_\nu\tau$ and reference $X=1$. Consider the locally positive family

$$
\gamma_B(X)=\gamma_0\left[1+\frac{b_X}{2}(X-1)^2\right].
$$

Every member has the same $\gamma_B(1)=\gamma_0$ and $\gamma_B'(1)=0$, hence the same background spectrum and the same first derivative from this coupling. Its second derivative is $\gamma_0b_X$. Such a change can be realized at the level of the Gaussian coupling by $g_j(X)=g_{j0}\sqrt{\gamma_B(X)/\gamma_0}$, with the counterterm varied consistently. This constructs alternatives; it does not select one or demonstrate complete cosmological stability.

For the explicitly **assumed adiabatic local contribution**

$$
P_{\rm bath}=-\mathfrak n\Delta E_0(\gamma_B(X)),
$$

with fixed $\mathfrak n$ in this counterexample, WEB-030's convention gives

$$
\boxed{\Delta\mathcal C_2=-\mathfrak n\,b_X\gamma_0
\frac{\partial\Delta E_0}{\partial\gamma_B}}.
$$

The derivative is evaluated directly from the convergent determinant integral:

$$
\frac{\partial\Delta E_0}{\partial\gamma_B}
=\frac{\hbar}{2\pi}\int_0^\infty ds\,
\frac{s\,\partial_{\gamma_B}\widehat\gamma_B(s)}{D_E(s)}>0.
$$

For $\Omega=1$, $\gamma_0=3$, $\omega_1=10^4$, $L=20$, the same background spectrum admits:

| $b_X$ | $\partial_X^2\Delta E_0$ | $\Delta\mathcal C_2/\mathfrak n$ |
|---:|---:|---:|
| $-0.5$ | $-4.77456122747$ | $+4.77456122747$ |
| $0$ | $0$ | $0$ |
| $+0.5$ | $+4.77456122747$ | $-4.77456122747$ |

The calculated second derivatives agree with the chain-rule result to $1.77\times10^{-11}$ in control units. The units of $\mathcal C_2$ are energy density, since $X,b_X$ are dimensionless and $\mathfrak n$ is a proper mode density.

This is a concrete non-uniqueness result within the inherited spectral coupling. It is not an identification of the physical IHD pressure with the assumed $P_{\rm bath}$. A static Euclidean energy Hessian is not automatically the real-time, contact-complete compression response. WEB-030's matching condition remains

$$
\mathcal C_2=\frac{d^TR_{\eta\xi}d}{4V_{\rm cell}}-\frac{\mathcal K}{2},
\qquad d=(1,1)^T,
$$

with its declared source path, measure, contacts, reference terms and controlled local limit. Absence of absorption below the band does **not** imply absence of elastic/virtual response or $\mathcal C_2=0$.

## 8. Geometric Hubble damping does not identify bath friction

The following conventional scalar-coordinate example is a diagnostic, not a replacement for the native MEM action:

$$
S_Q=\frac12\int dt\,a^3(t)(\dot Q^2-\Omega^2Q^2).
$$

It gives $\ddot Q+3H\dot Q+\Omega^2Q=0$ even when there is no bath. Its canonical momentum is $P=a^3\dot Q$. With $y=a^{3/2}Q$,

$$
\ddot y+\left[\Omega^2-\frac32\dot H-\frac94H^2\right]y=0.
$$

The apparent friction in $Q$ is compatible with unitary canonical evolution. A constant-$H$ numerical control preserves the symplectic form and a pure Gaussian state's symplectic eigenvalue $1/2$, while the coordinate response decays. It does not acquire a selected bath-noise spectrum merely from the coefficient $3H$.

Standard scalar-field treatments separately display geometric $3H$ and dissipative $\Upsilon$, with a specified stochastic source [E1, E2]. Expansion can produce squeezing; tracing or coarse-graining additional modes can produce effective noise. Those operations require a declared state and subsystem. Matching the shape of a mean equation alone does not justify importing an Ohmic fluctuation–dissipation kernel or setting its band strength equal to $3H$.

## 9. What this closes, and the next required input

| Item | Result |
|---|---|
| Inherited finite-band integral | Printed Revision 16.1 controls reproduced |
| Low-frequency dissipative interpretation | Band strength separated from below-gap friction; the latter is zero in the frozen model |
| Canonical spectral normalization | Isolated poles plus continuum satisfy the sum rule |
| Bound-mode state | Open; full preparation/covariance is required |
| Metric vertices | Explicit chain rule and contact structure established; physical parameter dependence remains open |
| Compression $\mathcal C_2$ | Open; same background spectrum permits different second metric variations |
| Physical mode density and gravitational amplitude | Open; no count or abundance was fitted |
| Continuum PSD-8 | Open; a convergent finite-band frequency control is not the complete IHD continuum |

The next finite target is to declare the **coarse clock/metric dependence of the existing bath coupling and its physical mode measure**, including what is held fixed under compression. That supplies the first and second source vertices to test against WEB-030. It should be accompanied by the retained bound-sector initial covariance, or an explicit physical channel that relaxes it. Adding an arbitrary damping constant or choosing a coupling to reproduce a desired mass fraction would not derive these inputs.

The entropy–energy bound of WEB-032 remains valid for its stated fixed positive canonical Hamiltonian. Nothing here establishes that horizon entropy is the retained-state entropy, or that the bath-subtracted energy is the complete metric density. The accepted background, conservation requirements, and previous source-match failures remain in force. No lensing or growth prediction is newly claimed.

## 10. Reproduction and provenance

Run from the repository root:

```bash
python analysis/web/studies/IHD-WEB-034/gapped_bath_metric.py
```

The script checks seven symbolic identities; four complete pole/continuum sums; retarded analytic-continuation signs; three inherited energy controls; 24 first/second kernel variations; five lapse scalings; three coupling-curvature controls; and a 101-point closed-expansion covariance control. Maximum sum-rule residual is $8.08\times10^{-13}$, maximum second kernel-variation residual is $1.08\times10^{-9}$, and maximum pure-state symplectic-weight residual is $2.22\times10^{-16}$. Numerical agreement is validation of these specified controls, not evidence that the physical IHD inputs have been supplied.

The [executed notebook](IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.ipynb) contains actual code-cell outputs and embedded figures. Its cells were executed sequentially in local CPython, not through an IPython kernel; the execution method and versions are recorded. [results.json](results.json), [spectral_weights.csv](spectral_weights.csv), [environment.json](environment.json), [provenance.json](provenance.json) and [manifest.json](manifest.json) preserve numerical outputs and source/file identity. AI assistance was used for derivation, code, checks and documentation; the conditional assumptions and open physical inputs are stated explicitly.

Internal sources:

- [Accepted baseline](../../../../corpus/CURRENT_STATUS.md).
- [Revision 16.1, section 13](../../../revision/IHD_Revision_16_1_Microscopic_Spectrum_Open_Item_Closure_and_Energy_Floor_Closure.tex): determinant energy, finite band, inertial regime, printed controls and conditional $K$ relation.
- [WEB-030](../IHD-WEB-030/IHD-WEB-030_Compression_Response.md): contact-complete compression projection and non-identifiability.
- [WEB-031](../IHD-WEB-031/IHD-WEB-031_Spectral_Normalization.md): covariance normalization and stationary spectral weight.
- [WEB-032](../IHD-WEB-032/IHD-WEB-032_Horizon_Normalization.md): horizon count and conditional entropy–energy bound.
- [WEB-033](../IHD-WEB-033/IHD-WEB-033_Coarse_State_and_Metric_Energy.md): coupled action, counterterm, partition ratio and metric-source dictionary.

External primary context:

- **E1.** H. Olbermann, *States of Low Energy on Robertson-Walker Spacetimes*, [arXiv:0704.2986](https://arxiv.org/abs/0704.2986), equation (28): geometric scalar-field operator. This does not identify its state construction with the IHD state.
- **E2.** S. Bartrum, A. Berera and J. G. Rosa, *Fluctuation-dissipation dynamics of cosmological scalar fields*, [arXiv:1412.5489](https://arxiv.org/abs/1412.5489), equations (1)–(3): geometric expansion, dissipative coefficient, noise and energy exchange treated separately. The model is contextual support, not an imported IHD mechanism.
