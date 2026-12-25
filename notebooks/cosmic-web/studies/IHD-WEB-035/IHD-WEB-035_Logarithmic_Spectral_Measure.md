# IHD-WEB-035 — Logarithmic spectral measure and energy per decade

Information Horizon Dynamics · 17 December 2026, Pacific · Continuation of WEB-034

**Result.** Equal logarithmic intervals provide a useful representation of the inherited wide spectrum while preserving its integrals. The canonical continuum density acquires the appropriate Jacobian; isolated poles retain their discrete weights. A separately defined allocation of the coupled ground-energy shift to real bath-frequency bins is exactly additive for a declared coupling path. Its leading high-band limit gives approximately equal energy shift per decade. The coordinate change does not determine the physical mode measure, state or metric coupling.

This implements the author's proposed logarithmic energy organization. It is a finite representation and integral study, with no new observational fit. The accepted band width is used explicitly; earlier calculations and accepted revisions are preserved.

## 1. Equal ratios, equal fractional resolution

Let $\varepsilon=\hbar\omega>0$ and choose a fixed reference $\varepsilon_r=\hbar\omega_r$. Then

$$
x=\log_{10}(\varepsilon/\varepsilon_r)=\log_{10}(\omega/\omega_r),
\qquad \omega=\omega_r10^x,
\qquad d\omega=\ln(10)\omega\,dx.
$$

Equal steps $\Delta x$ give boundaries $\varepsilon_i=\varepsilon_{\min}10^{i\Delta x}$ and a constant fractional width

$$
\frac{\varepsilon_{i+1}-\varepsilon_i}{\varepsilon_i}=10^{\Delta x}-1.
$$

| Bins per decade | Fractional width of a full bin |
|---:|---:|
| 1 | 900% |
| 10 | 25.892541% |
| 100 | 2.329299% |
| 1000 | 0.230524% |

The implementation anchors the grid at the lower band edge. Full bins have width $1/N$ decades; the last bin is shortened when the upper edge is not an exact multiple. Each displayed average is divided by its **actual** width, including that final bin. Binning is an analysis choice; it does not impose equal physical level spacings or improve an instrument's intrinsic resolution.

The accepted baseline records $L=\ln(\omega_2/\omega_1)=73.028468$. This is

$$
\boxed{\log_{10}(\omega_2/\omega_1)=\frac{73.028468}{\ln10}=31.7158606742\text{ decades}.}
$$

One bin per decade gives 31 full bins and one partial bin. Ten bins per decade gives 318 bins in total. The historical $L=72.83$ crossing-scale regression in WEB-034 is not silently substituted for this accepted width. The present study uses the accepted width as a numerical range; its scaled oscillator parameters are not a new physical floor calibration.

## 2. Transform the measure, including the discrete modes

For a continuous measure $dW=f_\omega(\omega)d\omega$, the density per decade is

$$
\boxed{f_x(x)=\ln(10)\omega f_\omega(\omega).}
$$

The factor is required to preserve bin integrals. A logarithmic horizontal axis with unchanged vertical values is a display choice, but its plotted area is not generally the original integral. For a stationary matrix-valued spectrum with one frequency argument, the same positive scalar Jacobian multiplies every matrix entry; Hermiticity and positive semidefiniteness are preserved. General nonstationary covariance with two frequency arguments requires transforming both measures. The scalar controls here do not replace the full IHD normal and pair covariance matrices or impose a diagonal state on them.

WEB-034's unit-inertia canonical measure is

$$
dW=\sum_b Z_b\delta(\omega-\omega_b)d\omega
+\frac2\pi\omega\operatorname{Im}\chi_R(\omega)\,d\omega\bigg|_{\rm continuum}.
$$

Therefore

$$
\boxed{w_x(x)=\frac{2\ln10}{\pi}\omega^2\operatorname{Im}\chi_R(\omega),}
\qquad
dW=\sum_bZ_b\delta(x-x_b)dx+w_x(x)dx,
$$
$$
\boxed{\sum_bZ_b+\int_{x_1}^{x_2}w_x(x)dx=1.}
$$

The transformation of the delta distribution cancels its Jacobian: an isolated mode's integrated weight stays $Z_b$. The figure shows these atoms on a separate panel because their weights are not finite continuum heights. If a discrete mode is assigned to a histogram bin, its integrated weight must be added once; the resulting displayed height depends on that bin's width. A genuinely zero-frequency atom cannot be mapped to a finite logarithmic coordinate and must remain an explicitly separate term.

Changing $\omega_r$ shifts every $x$ without changing physical frequencies or weights. We check reference factors $10^{-8},1,10^8$, and also check the natural-log form $dW/d\ln\omega=\omega f_\omega$. A change in reference cannot create a physical metric response. If a future reference is allowed to depend on geometry, its moving-coordinate and bin-boundary terms must be distinguished from actual changes to the spectrum.

![Canonical continuum and isolated weights on a logarithmic frequency axis](01_canonical_weight_per_decade.png)

For the inherited scaled control $(\Omega,\gamma_B,\omega_1,\omega_2)=(1,4,2,8)$:

| Component | Integrated canonical weight |
|---|---:|
| Below-band pole | 0.482584258664 |
| Continuum | 0.487148509543 |
| Above-band pole | 0.030267231794 |
| Total | 1 within numerical tolerance |

These are canonical weights, not cosmological abundances. The ideal hard upper edge and its additional pole retain the limitations recorded in WEB-034.

## 3. Ground-energy shift is a different measure

The inherited determinant gives

$$
\Delta E_0=\frac{\hbar}{2\pi}\int_0^\infty d\nu\,
\ln[1+A(\nu)],
\qquad A(\nu)=\frac{\nu\widehat\gamma_B(\nu)}{\nu^2+\Omega^2},
$$
$$
\widehat\gamma_B(\nu)=\frac{2\gamma_B}{\pi}
\left[\arctan\frac{\omega_2}{\nu}-\arctan\frac{\omega_1}{\nu}\right].
$$

Here $\nu$ is the positive Euclidean frequency of the determinant integral. It is not a label for a real-frequency bath excitation. Transforming this integral alone gives the valid computational density

$$
\frac{d\Delta E_0}{d\log_{10}(\nu/\nu_r)}
=\frac{\hbar\ln10}{2\pi}\nu\ln[1+A(\nu)].
$$

That is an integration density, not a measured real-frequency energy spectrum. It must also not be confused with the canonical response weight of section 2. To allocate the shift across actual bath frequencies, we now state an additional, explicit accounting prescription.

## 4. An additive allocation across real bath-frequency bins

For the inherited spectral density $J_B(\omega)=\gamma_B\omega$ inside the band,

$$
A(\nu)=\int_{\omega_1}^{\omega_2}a(\nu,\omega)d\omega,
\qquad
a(\nu,\omega)=\frac2\pi\frac{J_B(\omega)}{\omega}
\frac{\nu^2}{(\nu^2+\Omega^2)(\nu^2+\omega^2)}.
$$

Choose the path $J_B\mapsto\lambda J_B$, $0\le\lambda\le1$, turning on every spectral component by the same factor. In the underlying Gaussian action this corresponds to scaling couplings by $\sqrt\lambda$ and the associated counterterm by $\lambda$, consistently with WEB-034. This is an interpolation used for allocation, not a proposed time evolution or state preparation.

Since

$$
\ln(1+A)=\int_0^1\frac{A\,d\lambda}{1+\lambda A},
\qquad \mathcal L(A)=\frac{\ln(1+A)}{A},\quad \mathcal L(0)=1,
$$

a bath-frequency bin $B_i=[\omega_i,\omega_{i+1}]$ receives

$$
A_i(\nu)=\int_{B_i}a(\nu,\omega)d\omega,
\qquad
\boxed{\Delta E_i=\frac{\hbar}{2\pi}\int_0^\infty
A_i(\nu)\mathcal L(A(\nu))\,d\nu.}
$$

For a partition of the band, $\sum_iA_i=A$, hence

$$
\boxed{\sum_i\Delta E_i=\Delta E_0.}
$$

This is exactly additive and nonnegative for this positive bath and declared uniform coupling path. The reported per-decade bin average is $\Delta E_i/\Delta x_i$. The pointwise allocation is

$$
\mathcal E_x(x)=\frac{\hbar\ln10}{\pi^2}J_B(\omega)
\int_0^\infty d\nu\,
\frac{\nu^2\mathcal L(A(\nu))}{(\nu^2+\Omega^2)(\nu^2+\omega^2)}.
$$

No new mode population is introduced. The poles required in the canonical response sum are not added again as extra energy increments to this allocation: the coupled determinant already contains their effect on the total-minus-reference energy shift.

## 5. Derive the nearly constant contribution per decade

To first order in the band strength, $\mathcal L(A)=1+O(\gamma_B)$. The required elementary integral is

$$
\int_0^\infty\frac{\nu^2\,d\nu}
{(\nu^2+\Omega^2)(\nu^2+\omega^2)}
=\frac{\pi}{2(\Omega+\omega)}.
$$

Thus the real bath-frequency allocation has leading density

$$
\boxed{\mathcal E_x^{(1)}(x)=
\frac{\hbar\gamma_B\ln10}{2\pi}\frac{\omega}{\Omega+\omega}.}
$$

Its bin integral is

$$
\Delta E_i^{(1)}=\frac{\hbar\gamma_B}{2\pi}
\ln\frac{\Omega+\omega_{i+1}}{\Omega+\omega_i}.
$$

When $\omega_1\gg\Omega,\gamma_B$, this approaches

$$
\boxed{\mathcal E_x\simeq\frac{\hbar\gamma_B\ln10}{2\pi}},
\qquad
\Delta E_0\simeq\frac{\hbar\gamma_B}{2\pi}
\ln\frac{\omega_2}{\omega_1}.
$$

The roughly constant contribution per decade follows from the **inherited spectral density and this regime**, rather than from changing coordinates. Near the retained frequency the factor $\omega/(\Omega+\omega)$ matters; at stronger coupling the $\mathcal L(A)$ factor also suppresses the contribution relative to first order. The canonical response spectrum need not be flat even when the high-band ground-shift allocation is almost flat.

![Ground-energy allocation per decade for scaled and wide-band controls](02_ground_shift_per_decade.png)

The wide control uses $\Omega=1$, $\gamma_B=3$, $\omega_1=10^4$ and $L=73.028468$, with $\hbar=1$. Its leading plateau is $1.09940339832$ energy units per decade. Its results are:

| Quantity | Value in control energy units |
|---|---:|
| Full determinant shift | 34.8684140660922 |
| Sum of 318 logarithmic-bin allocations | 34.8684140660922 |
| First order in $\gamma_B$, retaining $\Omega$ | 34.8684772617891 |
| Leading high-band logarithmic formula | 34.8685250058849 |

This is a numerical control, not a fitted cosmological energy density. Bath absorption below the gap remains zero in the inherited frozen model; the logarithmic representation does not change that result.

## 6. What is fixed, and what depends on the allocation path

The total energy shift is fixed by the specified determinant. Its split among interacting bath-frequency sectors is not uniquely an observable. For the scaled $(1,4,2,8)$ control, split the band at $\omega=4$. Turning both halves on uniformly, the lower half first, or the upper half first gives:

| Coupling path | Lower-band allocation | Upper-band allocation | Total |
|---|---:|---:|---:|
| Uniform | 0.285978440797 | 0.339273964628 | 0.625252405425 |
| Lower first | 0.301785294769 | 0.323467110655 | 0.625252405425 |
| Upper first | 0.269830828055 | 0.355421577370 | 0.625252405425 |

The interaction makes the allocations differ while the final determinant is identical. Our figures use the uniform path stated above. They therefore provide reproducible accounting, not a claim that an instrument measures this particular split. A measurement would require a specified observable, detector response and state. The linear-order expression is additive without this interaction ambiguity at that order.

## 7. Numerical checks and practical binning

The calculation checks five symbolic identities, 16 canonical log-bin cases across four inherited controls, 12 changes of reference, a change of logarithm base, six complete energy allocations, and three coupling paths. It also records the error of a simple midpoint sample of each canonical bin.

| Check | Maximum observed residual |
|---|---:|
| Log-bin continuum integral vs WEB-034 linear-frequency result | $8.00\times10^{-13}$ |
| Poles plus log-bin continuum vs unity | $1.37\times10^{-14}$ |
| Change of frequency reference | $8.33\times10^{-13}$ |
| Sum of allocated energies vs determinant integral | $7.11\times10^{-15}$ |

These are consistency residuals, not independent error bounds. The wide determinant's quadrature error estimate is about $1.67\times10^{-12}$; bin sums and the reference calculation share the inherited kernel and some quadrature structure. They validate coordinate and allocation identities within the controls, not the physical IHD normalization.

The hard-edge continuum can have sharp structure inside a small logarithmic interval. Midpoint estimates have appreciably larger errors, and the error is not monotone under every tested refinement. The implemented tables use adaptive integration **within** fixed logarithmic bins. A finer display grid alone does not ensure an accurate integral. Discrete modes remain explicit throughout, and no rescaling is applied to force the final sum to one.

## 8. What this adds to the next physical calculation

We now have a consistent positive-energy coordinate, a canonical measure with discrete and continuous parts, and an explicit way to display the ground shift across real bath frequencies. This is ready for comparing spectral shapes across decades without losing weights or confusing different integrals.

The physical mode measure, bound-sector state and full $N,M$ covariance, independent band strength, metric dependence of couplings and band edges, compression response, and complete continuum PSD-8 remain open. Equal logarithmic bins do not supply any of these. The next physical task remains the declared coarse clock/metric coupling and the compression path from WEB-034. The coordinate transformation should be kept fixed while those genuine physical variations are evaluated, or its moving-coordinate terms must be included explicitly.

## Reproduction and provenance

From the repository root:

```bash
python analysis/web/studies/IHD-WEB-035/log_spectral_measure.py
```

The script imports WEB-034's functions without rewriting its files. It generates [results.json](results.json), [canonical_log_bins.csv](canonical_log_bins.csv), [canonical_convergence.csv](canonical_convergence.csv), [ground_shift_log_bins.csv](ground_shift_log_bins.csv), [environment.json](environment.json) and two individual figures. The [executed notebook](IHD-WEB-035_Logarithmic_Spectral_Measure.ipynb) includes actual code-cell outputs and embedded figures. Its cells were executed sequentially in local CPython; no Jupyter-kernel execution is claimed.

Source identities are recorded in [provenance.json](provenance.json), and all study files except the manifest itself are covered by [manifest.json](manifest.json). AI assistance was used for the derivation, code, checks and documentation.

Sources are the repository's [accepted baseline](../../../../corpus/CURRENT_STATUS.md), [WEB-034 derivation](../IHD-WEB-034/IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.md), its [code](../IHD-WEB-034/gapped_bath_metric.py) and [numerical controls](../IHD-WEB-034/results.json). The new relations in this study are derived from those supplied formulas; no external paper or observation is used as a new physical input.
