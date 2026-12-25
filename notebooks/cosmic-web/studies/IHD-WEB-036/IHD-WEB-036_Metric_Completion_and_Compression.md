# IHD-WEB-036 — Metric completion, source contacts and compression

Information Horizon Dynamics · 17 December 2026, Pacific · Continuation of WEB-035

**Result.** A declared proper-volume, single-clock completion of the inherited bath energy gives an explicit stress tensor and compression coefficient. If its local energy function is $U(\tau,X)$, then

$$
\rho=U-2XU_X,\qquad p=-U,\qquad
\mathcal C_2=-U_{XX}\big|_{X=1}.
$$

The finite Gaussian calculation evaluates these derivatives with the complete source, counterterm, reference subtraction and change of state. For a common physical rescaling of the spectrum, an apparent squared-slope term cancels between contact and susceptibility, leaving the curvature of the rescaling as the static compression contribution. The retarded source retains low-mode pair poles, so a high bath cutoff alone does not justify an instantaneous local response.

This supplies a **conditional covariant completion and a tested matching calculation**. It does not derive which mode measure or clock coupling nature selects. The fixed proper-volume measure used below is an explicit assumption. Conserved-count and clock-scaled alternatives give different stress even with the same reference per-mode energy.

## 1. Start with the inherited action, and say what is held fixed

Use signature $(-+++)$, $c=1$, and the existing coarse clock

$$
X=-g^{\mu\nu}\nabla_\mu\tau\nabla_\nu\tau>0,
\qquad u_\mu=-\nabla_\mu\tau/\sqrt X.
$$

There is no factor of $1/2$ in $X$. The reference is $\tau=t$, $X=1$. The internal oscillator coordinates are not identified with this clock.

A proper-time form of WEB-033's finite Gaussian action, along a specified coarse trajectory, is

$$
S_{\rm cell}=\frac12\int ds\,
\left[\left(\frac{dY}{ds}\right)^T\left(\frac{dY}{ds}\right)
-Y^T\mathsf K(\tau,X)Y\right],
$$
$$
\mathsf K=
\begin{pmatrix}
\Omega^2+\sum_jg_j^2/\omega_j^2&-g_j\\
-g_i&\delta_{ij}\omega_j^2
\end{pmatrix}.
$$

The frequencies and couplings are proper-time parameters, specified as scalar functions of the clock/geometry when physical dependence is intended. The counterterm remains inside $\mathsf K$. With constant proper parameters, changing the coordinate lapse changes coordinate frequencies, not the physical oscillator model.

For the coupling-induced ground shift, retain the same reference rule as WEB-035:

$$
e(\tau,X)=\frac{\hbar}{2}
\left[\operatorname{Tr}\sqrt{\mathsf K(\tau,X)}
-\sum_j\omega_j(\tau,X)-\Omega(\tau,X)\right].
$$

This is total minus free bath minus the uncoupled retained oscillator. The bath-excess energy of WEB-033 additionally retains the last half-quantum. These are different accounting choices. Reference-sector stress must be restored or counted elsewhere exactly once when constructing the total gravitational source.

Covariantizing a single oscillator does not specify the number of oscillators per proper volume. Multiplying an oscillator Lagrangian by a volume prefactor does not by itself define that count or its quantum measure. A physical cutoff, mode measure and reference prescription are still needed. For the following local matching branch, **declare**

$$
U(\tau,X)=\mathfrak n(\tau,X)e(\tau,X),\qquad
\Gamma_{\rm loc}=-\int d^4x\sqrt{-g}\,U(\tau,X).
$$

Here $\mathfrak n$ is a proper-volume multiplicity. The finite controls hold it fixed; none selects its value. This is the leading adiabatic density term of a proposed completion, not an automatic consequence of tracing an arbitrary cosmological state. Additional local terms, spatial operators and nonlocal influence terms require separate matching.

## 2. Derive the metric source

The variation $\delta X=-\nabla_\mu\tau\nabla_\nu\tau\,\delta g^{\mu\nu}$ gives

$$
\boxed{T_{\mu\nu}=-U g_{\mu\nu}
-2U_X\nabla_\mu\tau\nabla_\nu\tau.}
$$

Writing this in the clock rest frame yields

$$
\boxed{\rho=U-2XU_X,\quad p=-U,\quad \rho+p=-2XU_X.}
$$

The same signs follow independently from a homogeneous lapse $N$ and proper spatial volume $V$:

$$
L=-NVU(\tau,N^{-2}),\qquad
\rho=-V^{-1}\frac{\partial L}{\partial N}\bigg|_{N=1},
\quad p=N^{-1}\frac{\partial L}{\partial V}.
$$

Thus a positive reference energy $U$ is not, by itself, the complete density when the physical spectrum or measure depends on $X$. The explicit clock coupling supplies the extra source term.

For arbitrary spectral parameters $p_a(X)$ and multiplicity $\mathfrak n(X)$, the required derivatives are

$$
U_X=\mathfrak n_Xe+\mathfrak n\sum_a e_{,a}p_a',
$$
$$
U_{XX}=\mathfrak n_{XX}e+2\mathfrak n_X\sum_a e_{,a}p_a'
+\mathfrak n\left[\sum_{ab}e_{,ab}p_a'p_b'+\sum_a e_{,a}p_a''\right].
$$

The full spectral integral, its measure, edges and references are varied. A logarithmic reference change from WEB-035 is only a coordinate transformation; it cannot generate any of these physical derivatives. Genuine metric dependence of the band edges must not be dropped by holding numerical log-bin boundaries fixed.

## 3. Extract compression and spatial response

Expand the declared local action about $X=1$:

$$
P=-U=-\mathcal V+\mathcal KX+\frac{\mathcal C_2}{2}(X-1)^2+\cdots.
$$

Matching the value and derivatives gives

$$
\boxed{\mathcal K=-U_X,\qquad
\mathcal V=U-U_X,\qquad
\mathcal C_2=-U_{XX},\qquad
\mathcal A=\mathcal K+2\mathcal C_2=-U_X-2U_{XX}.}
$$

All are evaluated at $X=1$ and have energy-density units. The independent lapse Hessian obeys

$$
\boxed{\frac1V\frac{d^2L}{dN^2}\bigg|_1=2\mathcal A.}
$$

For $\tau=t+\pi$ in a frozen local inertial patch, the quadratic clock action is

$$
\Gamma^{(2)}_{\rm loc}=\int d^4x\,
\left[\mathcal A\dot\pi^2-\mathcal K(\boldsymbol\nabla\pi)^2\right],
\qquad c_s^2=\frac{\mathcal K}{\mathcal A}.
$$

Positive kinetic and gradient coefficients require $\mathcal A>0$ and $\mathcal K>0$ for this two-derivative truncation. These are necessary local sign checks, not a proof of stability of the complete gravity-coupled model. If $U_X=0$, a nonzero $U_{XX}$ alone does not supply the leading spatial gradient term; additional operators may matter. Standard single-clock stress and intrinsic sound-speed formulas are contextualized in [E1], with its different signature and factor-of-two convention translated to the present definitions.

For a conserved cosmological background, the inherited variables $v=\dot\pi-\Psi$ and $T^0{}_i=\partial_iq$ give

$$
\delta\rho=2\mathcal A v+\dot{\bar\rho}\pi,
\qquad \delta p=2\mathcal K v+\dot{\bar p}\pi,
\qquad q=-2\mathcal K\pi,
$$
$$
\boxed{\Delta_I=\delta\rho-3Hq=2\mathcal A v.}
$$

The last equality uses $\dot{\bar\rho}=-6H\mathcal K$. This is the contribution to WEB-030's fixed-expansion compression experiment from the declared local term. The expansion operator, mixed terms, additional gradients and causal memory must still be retained when present. No gravitational constraint or lensing equation has been solved here.

## 4. Conservation is part of the completion

For $P=-U(\tau,X)$, the clock equation is

$$
\mathcal E_\tau=-U_\tau-2\nabla_\mu(U_X\nabla^\mu\tau)=0,
\qquad
\nabla^\mu T_{\mu\nu}=\mathcal E_\tau\nabla_\nu\tau.
$$

On the homogeneous reference $\tau=t$, $X=1$,

$$
\mathcal E_\tau=-U_\tau+2U_{\tau X}+6HU_X
=-[\dot\rho+3H(\rho+p)].
$$

Therefore covariance gives the conservation identity, while conservation on an actual history requires the clock equation and any exchange terms. Frozen synthetic coefficients with nonzero $\mathcal K$ are local source controls; they are not a global expanding solution with $\tau=t$ and constant coefficients. A time-dependent energy assignment cannot bypass this requirement.

## 5. The mode measure changes the pressure

At the same reference per-mode energy $e_0$, compare explicitly different assumptions:

| Declared prescription | Energy density | Pressure | Consequence |
|---|---|---|---|
| Fixed proper-volume multiplicity, constant proper spectrum | $\mathfrak n_*e_0$ | $-\mathfrak n_*e_0$ | Vacuum-form local term; this piece has $\mathcal K=\mathcal C_2=0$ |
| Conserved count $N_c$, constant per-mode proper energy | $N_ce_0/V$ | $0$ | Pressureless comoving contribution; $\rho\propto V^{-1}$ |
| Fixed proper multiplicity, $e(X)=e_0\sqrt X$ | $0$ | $-\mathfrak n_*e_0\sqrt X$ | Lapse-independent ground action in unitary clock gauge; not a positive-density floor |

The conserved-count result follows from $L=-N N_ce_0$: varying the volume at fixed count gives zero pressure. It corresponds to a material-count/worldline completion, with its own transport variables; it is not a different equation of state secretly generated by the same fixed-density $P(X)$ action. A physical conserved count has not been derived for IHD.

The square-root example occurs when proper frequencies are assigned to scale with the clock rate $u^\mu\nabla_\mu\tau=\sqrt X$. In unitary gauge, $N e(N^{-2})=e_0$, so the ground action has zero lapse derivative. Holding coordinate spectral energies fixed while varying the lapse can implicitly make precisely this different physical assignment. A coordinate redshift is not an independently derived clock coupling. This example is an off-shell diagnostic, not a conserved cosmological solution with the desired density.

## 6. A concrete coupling family compatible with the inherited spectrum

Take a positive scalar $s(\tau,X)$, with $s(\tau,1)=1$, and scale the proper parameters together:

$$
\Omega\mapsto s\Omega_0,\quad \omega_j\mapsto s\omega_{j0},
\quad g_j\mapsto s^2g_{j0}.
$$

Then $\mathsf K(X)=s^2\mathsf K_0$, including the counterterm, and all normal frequencies scale by $s$. The inherited continuum band has the corresponding completion

$$
(\Omega,\gamma_B,\omega_1,\omega_2)=s(X)
(\Omega_0,\gamma_0,\omega_{10},\omega_{20}).
$$

Its Euclidean kernel satisfies $D_s(\nu)=s^2D_0(\nu/s)$. Substitution in the determinant, including $d\nu=s\,d(\nu/s)$, gives the exact identity

$$
\boxed{e(X)=s(X)e_0.}
$$

The logarithmic width is unchanged. The proper-frequency spectrum translates in log space, while its energy scale changes. This is a physical parameter change with a fixed reference unit, not the reference-coordinate change tested in WEB-035.

Define $a=s_X(1)$ and $b=s_{XX}(1)$; these are dimensionless coupling derivatives, not the cosmological scale factor or inverse temperature. With fixed proper multiplicity $U_0=\mathfrak n_*e_0$,

$$
\boxed{\rho_0=U_0(1-2a),\quad p_0=-U_0,
\quad \mathcal K=-aU_0,\quad\mathcal C_2=-bU_0,
\quad\mathcal A=-(a+2b)U_0.}
$$

For $U_0>0$, the local sign conditions become $a<0$ and $a+2b<0$. The intrinsic speed is $c_s^2=a/(a+2b)$. If one additionally restricts this simple local branch to $0<c_s^2\le1$, then $b\le0$. This restriction does not select a particular curvature.

Four local controls with $a=-0.01$ share $\rho_0/U_0=1.02$ and $p_0/U_0=-1$:

| $b$ | $\mathcal C_2/U_0$ | $\mathcal A/U_0$ | $c_s^2$ | Local sign test |
|---:|---:|---:|---:|---|
| 0 | 0 | 0.01 | 1 | Positive kinetic and gradient terms |
| −0.02 | 0.02 | 0.05 | 0.2 | Positive kinetic and gradient terms |
| −0.05 | 0.05 | 0.11 | 0.090909 | Positive kinetic and gradient terms |
| +0.01 | −0.01 | −0.01 | −1 | Kinetic sign fails |

![Metric coupling curvature and compression](01_metric_curvature_and_compression.png)

This family is a declared covariant completion, not a uniquely selected IHD law or an extrapolation to every cosmic epoch. Background matching can fix the value and first derivative of $U$; it cannot select $b$. No coefficient is chosen to reproduce a desired mass fraction.

## 7. Compute the second derivative with the state response included

For a real symmetric positive finite stiffness matrix, write the proper Hamiltonian as

$$
H(X)=\tfrac12P^TP+\tfrac12Y^T\mathsf K(X)Y.
$$

In its unique Gaussian ground state,

$$
\Sigma_{QQ}=\frac\hbar2\mathsf K^{-1/2},\qquad
\Sigma_{PP}=\frac\hbar2\mathsf K^{1/2},\qquad
E=\frac\hbar2\operatorname{Tr}\sqrt{\mathsf K}.
$$

The first derivative and second-variation contact are

$$
E_X=\tfrac12\operatorname{Tr}(\mathsf K_X\Sigma_{QQ}),
\qquad C_X=\langle H_{XX}\rangle
=\tfrac12\operatorname{Tr}(\mathsf K_{XX}\Sigma_{QQ}).
$$

In a normal basis with frequencies $\omega_r$, let $V_{rs}=(O^T\mathsf K_XO)_{rs}$. The retarded susceptibility of $H_X$, with convention appropriate to a perturbation $+\delta XH_X$, is

$$
\boxed{\chi^R_{XX}(z)=\frac\hbar4\sum_{rs}
\frac{|V_{rs}|^2(\omega_r+\omega_s)}
{\omega_r\omega_s[(\omega_r+\omega_s)^2-z^2]},
\qquad z=\omega+i0^+.}
$$

It is defined so that the state contribution to $\delta\langle H_X\rangle$ is $-\chi^R_{XX}\delta X$. The static identity is

$$
\boxed{E_{XX}=C_X-\chi^R_{XX}(0)
=\frac\hbar4\operatorname{Tr}(\mathsf K^{-1/2}\mathsf K_{XX})
-\frac\hbar4\sum_{rs}\frac{|V_{rs}|^2}{\omega_r\omega_s(\omega_r+\omega_s)}.}
$$

The second term is the response of the state. All counterterm derivatives are already included in $\mathsf K_X,\mathsf K_{XX}$. The calculation subtracts the corresponding free-bath and uncoupled-retained source terms to obtain derivatives of $e$. Such a difference is not a separate positive noise spectrum; the reference contributions have to be included consistently in the total source.

These identities use a unique gapped ground state. They do not replace the thermal canonical/BKM Hessian by an isolated retarded limit in a state with unspecified stationary covariance. WEB-031's zero-frequency qualification remains active. In the numerical controls the full $\Sigma$, normal matrix $N$ and pair matrix $M$ are retained; diagonalizing the stiffness for calculation does not discard their off-diagonal entries in the original basis.

For the common scaling of section 6,

$$
\mathsf K_X=2a\mathsf K_0,\qquad
\mathsf K_{XX}=2(a^2+b)\mathsf K_0.
$$

For each sector and for their consistent difference,

$$
C_X=(a^2+b)e_0,\qquad \chi^R_{XX}(0)=a^2e_0,
\qquad \boxed{e_{XX}=be_0.}
$$

The $a^2$ term cancels. Using only the explicit contact would instead give $\mathcal C_2=-U_0(a^2+b)$, which is wrong for this specified ground state and coupling. In the control $a=-0.1$, $b=-0.02$, $e_0=0.177050983125$, the complete result is $\mathcal C_2/\mathfrak n_*=0.00354101966250$; the contact-only calculation gives half that value.

## 8. Check the lapse source and the range of a local coefficient

At fixed proper spatial volume, the coordinate Hamiltonian is $\mathcal H_N=N H(X=N^{-2})$. At $N=1$,

$$
\partial_N\mathcal H_N=H-2H_X,\qquad
\partial_N^2\mathcal H_N=2H_X+4H_{XX}.
$$

The conserved ground-state Hamiltonian has no off-diagonal transition matrix elements, so the connected susceptibility of the first lapse vertex is $4\chi^R_{XX}$. The quadratic local-action source is therefore

$$
R_{NN}(z)=-\mathfrak n_*[2e_X+4(C_X-\chi^R_{XX}(z))].
$$

For this homogeneous finite control, define

$$
\mathcal C_2(z)=-\mathfrak n_*[C_X-\chi^R_{XX}(z)],
\qquad \mathcal A(z)=-\mathfrak n_*e_X+2\mathcal C_2(z),
$$

so that $R_{NN}(0)=2\mathcal A$. This is a source kernel at nonzero frequency, not automatically a local coefficient or a complete finite-spatial-wave-number response. For the ground state, its poles occur at sums of normal frequencies with nonzero source matrix elements.

The inherited two-oscillator control has $\widetilde\omega_- =0.775663164259$ and $\widetilde\omega_+=2.578438801991$. The first source pole for common scaling is at $2\widetilde\omega_-=1.55132632852$, even though the bath reference oscillator is higher. The plotted response stays below that pole and introduces no damping parameter.

![Frequency dependence of the metric source](02_metric_source_frequency_response.png)

Consequently, a controlled local approximation needs probe frequencies small compared with the relevant source-transition scales, not merely with the lower bath cutoff. The below-band mode identified in WEB-034 remains important. If an IHD probe varies on a scale comparable with a retained mode, the full causal kernel and actual state must be used. Finite-temperature or nonstationary states can introduce additional transitions and stationary contributions; the ground-state threshold must not be generalized to them without calculation.

## 9. Verification and disposition

The code verifies 12 symbolic identities, 24 full-matrix finite bath/source controls, five finite common scalings and five wide-band common scalings. Direct finite differences of normal-mode ground energies are compared with the independently assembled contact-minus-susceptibility derivatives and with lapse derivatives. The full covariance example is recorded in results.json.

| Check | Maximum observed residual |
|---|---:|
| Ground-energy first derivative | $1.59\times10^{-11}$ |
| Ground-energy second derivative | $2.09\times10^{-9}$ |
| Lapse density derivative | $1.89\times10^{-11}$ |
| Lapse Hessian | $1.84\times10^{-9}$ |
| Global Gaussian purity identity | $6.67\times10^{-16}$ |
| Wide-band common scaling | $1.07\times10^{-14}$ |

These are numerical consistency checks in scaled units. No new cosmological fit, physical amplitude, microscopic species, horizon-state identification or lensing signal is claimed. The accepted background and earlier conservation/source restrictions remain in force.

**What is now concrete:** a declared proper-time coupling, a visible choice of mode measure, the resulting covariant local stress and spatial compression equations, full Gaussian source derivatives, and a retarded control delimiting the static approximation.

**What remains physical input:** which measure and functions of $X$ apply to IHD, their normalization, the actual coarse state, and the finite-$k$ causal completion. A useful next test is to apply an independently justified clock/metric response law to the existing bath and evaluate these source vertices. Choosing $b$ to obtain a desired cluster fraction would be a fit, not a derivation.

## Reproduction and sources

Run from the repository root:

```bash
python analysis/web/studies/IHD-WEB-036/metric_completion.py
```

The [executed notebook](IHD-WEB-036_Metric_Completion_and_Compression.ipynb) contains actual code-cell outputs and embedded figures. Cells were run sequentially in local CPython, not through a Jupyter kernel. [results.json](results.json), [gaussian_metric_controls.csv](gaussian_metric_controls.csv), [coupling_candidates.csv](coupling_candidates.csv), [metric_frequency_response.csv](metric_frequency_response.csv), [environment.json](environment.json), [provenance.json](provenance.json) and [manifest.json](manifest.json) preserve outputs and identities. AI assistance was used for derivation, implementation, numerical checks and documentation.

Internal sources:

- [Accepted baseline](../../../../corpus/CURRENT_STATUS.md): active theory and open physical gates.
- [WEB-027](../IHD-WEB-027/IHD-WEB-027_Coarse_Action_and_Metric_Response.md) and [WEB-030](../IHD-WEB-030/IHD-WEB-030_Compression_Response.md): clock convention, stress, conservation and compression matching target. Their historical numerical background coefficients are not recalibrated or migrated here.
- [WEB-033](../IHD-WEB-033/IHD-WEB-033_Coarse_State_and_Metric_Energy.md): finite coupled action, counterterm, reference dictionary and complete source variation.
- [WEB-034 code](../IHD-WEB-034/gapped_bath_metric.py): finite-band determinant and low-mode limitations.
- [WEB-035](../IHD-WEB-035/IHD-WEB-035_Logarithmic_Spectral_Measure.md): logarithmic measure and distinction between coordinate changes and physical energy allocations.

External primary context:

- **E1.** J. Garriga and V. F. Mukhanov, *Perturbations in k-inflation*, Physics Letters B 458 (1999) 219–225, [arXiv:hep-th/9904176](https://arxiv.org/abs/hep-th/9904176), equations (1)–(4) and (10). Used for the standard scalar-action stress and intrinsic sound-speed context; its inflationary model is not adopted as IHD physics.
