# IHD-WEB-003 — Coupled growth, metric response, and large-scale lensing

John Kyle Gregory / Krazetinks · 9 December 2026

This finite block evolves matter, the reconstructed background scalar, perfect-fluid radiation, and the metric together. It produces linear matter/velocity/Weyl transfer functions, effective dynamical and lensing couplings, a lensing-to-velocity statistic, and band-limited tomographic convergence kernels. All numerical results are conditional predictions for the retained parameters, not measured constraints or a fit to Abell 3128.

## 1. Scope and controlled comparison

The inherited parameters are $\alpha=0.2$, physical field length $L=0.03$ Mpc, and $\zeta=G_*/G_{\rm lab}=1/(1+2\alpha^2)=0.925925926$. The same reviewed Rev 15.3 active-theory background adapter is used in its `validation_only` namespace, with $H_0=67.777941$ km/s/Mpc, $\Omega_{m0}=0.307511457$, and $\Omega_{r0}=0.00009$. No frozen cosmological calibration or formal framework revision is edited.

The primary domain is $0.1\le a\le1$ and $0.005\le k\le0.1$ comoving Mpc$^{-1}$; the grid extends to $0.2$ Mpc$^{-1}$ as a linear-response diagnostic. These are not $h$/Mpc units. At the lowest sampled $k$, $ck/(aH)\ge12.58$. Nonlinear evolution is not included, and linearity near the upper end is an application-dependent assumption.

Three comparisons answer different questions:

| Calculation | Purpose |
|---|---|
| Coupled candidate versus WEB-002-style smooth-source ODE | Measures the combined effect of scalar/radiation perturbations and relativistic metric terms |
| Coupled candidate with versus without its extra heavy-field force | Isolates the scale-dependent force contribution at fixed $\zeta$ and background source |
| Coupled candidate versus coupled GR control | Compares observable transfers at the same expansion history and initial matter normalization |

The GR control sets $\alpha=0$, hence $G_*=G_{\rm lab}$, and reconstructs its own canonical residual source to preserve the same $H(a)$. It is a matched-expansion GR control, **not a standard Lambda-CDM prediction**. Both models start with comoving matter contrast $\Delta_m(a_i)=1$ and $\Delta'_m(a_i)=0.9509627073$ at $a_i=0.1$. Unit contrast denotes a transfer-function normalization: any sufficiently small physical initial amplitude multiplies the linear solution. This finite-time convention does not specify primordial fluctuations or imply an observed order-unity initial perturbation.

## 2. Coupled perturbation equations

Use $N=\ln a$, primes $d/dN$, $E=H/H_0$, $h=H'/H$, $m=\Omega_{m0}a^{-3}$, and $r=\Omega_{r0}a^{-4}$. In units $c=1$, the Einstein-frame metric has equal potentials:

$$ds^2=-(1+2\Phi)dt^2+a^2(1-2\Phi)d\mathbf x^2.$$

We neglect anisotropic stress in this block. Define $K=ck/(aH)$, $u_j=\theta_j/\mathcal H$ with $\mathcal H=aH$ in $c=1$ units, $x=\bar\phi_B/M_{\rm lab}$, $s=\delta\phi_B/M_{\rm lab}$, and $v=V/\rho_{c0}$. The quantities $x'(N)$, $v_x(N)$ and $v_{xx}(N)$ follow from WEB-002's reconstructed potential. Let $t=s'$.

The metric momentum equation is

$$\boxed{\Phi'=-\Phi+\frac{3\zeta}{2E^2K^2}\left(mu_m+\frac43ru_r\right)+\frac\zeta2x's.}$$

Dust evolves as

$$\delta'_m=-u_m+3\Phi',\qquad
u'_m=-(2+h)u_m+K^2\Phi-\frac{3m}{2E^2}(\mu-\zeta)\Delta_m,$$

where $\Delta_m=\delta_m+3u_m/K^2$ is the comoving matter contrast. The inherited heavy-field response is

$$\mu=\zeta[1+2\alpha^2F(k,a)],\qquad F=\sum_iw_i\frac{k^2}{k^2+a^2\kappa_i^2}.$$

The last Euler term is switched off in the force-isolation control. The metric time derivative in the continuity equation is retained; it matters when comparing tiny source corrections with a Newtonian growth equation.

Radiation is approximated as a perfect fluid:

$$\delta'_r=-\frac43u_r+4\Phi',\qquad
u'_r=-(1+h)u_r+K^2\left(\frac{\delta_r}4+\Phi\right).$$

The canonical background field is perturbed dynamically:

$$\boxed{s''+(3+h)s'+\left(K^2+\frac{3v_{xx}}{E^2}\right)s
=4x'\Phi'-\frac{6v_x}{E^2}\Phi.}$$

The friction, potential-curvature, metric-driving, and propagating $K^2s$ terms are all retained. Thus the background field is not artificially held smooth. The fluid/metric structure follows standard conformal-Newtonian perturbation equations [1]; the canonical perturbed Klein-Gordon equation is also given explicitly in [2]. The potential and heavy-field response here are the inherited candidate, not those papers' models.

This is an exact linear GR matter/canonical-field/perfect-radiation system when the extra Euler force is absent. With that force present, it is the **inherited quasistatic heavy-field response approximation**: the tiny heavy-field background, stress-energy, and frame-transfer terms are not evolved. We monitor the resulting Einstein energy-constraint defect rather than claiming an exact horizon-scale completion of that response law.

## 3. Initial conditions and independent consistency checks

The initial scalar seed approximates the forced particular solution. Write $s=A_s\Phi$, with

$$A_s=\frac{4x'(f_i-1)-6v_x/E^2}{K^2+3v_{xx}/E^2},\qquad
s'=[A_s'+(f_i-1)A_s]\Phi.$$

Here $f_i=0.9509627073$ is held fixed when differentiating the seed. Radiation starts from $\delta_r=-4\Phi$, $u_r=6(f_i-1)\Phi$. These are finite-time, approximately forced/hydrostatic seeds, not primordial adiabatic conditions. We solve a three-by-three linear system for $\delta_m,u_m,\Phi$ to impose $\Delta_m=1$, $\Delta_m'=f_i$, and the Einstein energy constraint simultaneously. A second run with $s=s'=0$ measures scalar-initial-condition sensitivity.

The scalar density perturbation in units of $\rho_{c0}$ is

$$\delta R_B=\frac{E^2}3(x's'-x'^2\Phi)+v_xs.$$

The independently monitored energy constraint is

$$K^2\Phi+3(\Phi'+\Phi)
=-\frac{3\zeta}{2E^2}(m\delta_m+r\delta_r+\delta R_B).$$

Its residual is normalized to $(3\zeta/2E^2)m\Delta_m$. The maximum across the grid is $6.11\times10^{-10}$ for the force-augmented candidate and $8.75\times10^{-15}$ for the GR control. The finite candidate defect is consistent with the omitted heavy-field terms; it is a useful diagnostic, not a rigorous bound on every omitted physical effect. Tiny differences below approximately $10^{-9}$ should not be interpreted physically within this closure.

Independent checks recover exact Einstein-de Sitter comoving growth and a constant potential, verify initial normalization, tighten ODE tolerances, halve the potential sampling resolution, and test transfer interpolation at a wavenumber withheld from the grid. The actual results and thresholds are recorded in `results/summary.json`.

## 4. From the evolved source to the Weyl potential

Combining the energy and momentum constraints gives

$$-K^2\Phi=\frac{3\zeta}{2E^2}
\left[m\Delta_m+\delta R_B+E^2x's+r\left(\delta_r+\frac{4u_r}{K^2}\right)\right].$$

The scalar source that matters for this relation is its comoving density perturbation $\delta R_B+E^2x's$, not merely the Newtonian-gauge density term $\delta R_B$.

In the retained conformal response, the physical potentials are $\Psi_{\rm dyn}=\Phi+q$ and $\Phi_{\rm spatial}=\Phi-q$. Consequently the Weyl potential is

$$W\equiv\frac{\Psi_{\rm dyn}+\Phi_{\rm spatial}}2=\Phi,$$

while $K^2q=-(3m/2E^2)(\mu-\zeta)\Delta_m$. The direct conformal contribution cancels from light deflection, but the changed matter and scalar distributions still change lensing. This distinction is standard in conformally coupled lensing calculations [3].

Define the couplings relative to the comoving matter source:

$$\boxed{\Sigma_{\rm eff}=-\frac{K^2W}{(3m/2E^2)\Delta_m},\qquad
\mu_{\rm dyn}=\Sigma_{\rm eff}+\mu-\zeta.}$$

Equivalently, up to the monitored constraint defect, $\Sigma_{\rm eff}=\zeta(1+\epsilon_B+\epsilon_r)$, where the two epsilons are the scalar and radiation comoving sources divided by $m\Delta_m$. This connects the solved field response to a lensing observable without assigning apparent image features a mass by eye.

## 5. Growth and lensing results

The present-day transfers are:

| $k$ (Mpc$^{-1}$) | $D/D_{\rm GR}$ | $W/W_{\rm GR}$ | Coupled growth correction over smooth ODE | Scalar comoving source / matter |
|---:|---:|---:|---:|---:|
| 0.005 | 0.928060 | 0.859375 | +0.062233% | $7.47\times10^{-5}$ |
| 0.02 | 0.927543 | 0.858840 | +0.003859% | $4.66\times10^{-6}$ |
| 0.1 | 0.927522 | 0.858817 | +0.000154% | $1.86\times10^{-7}$ |

For $k=0.02$ Mpc$^{-1}$, $D(1)=7.11994919$, $f=d\ln\Delta_m/d\ln a=0.49589504$, and $\Sigma_{\rm eff}=0.92593030$. The same common initial power gives matter-power ratio $0.8603365$ and equal-time Weyl-power ratio $0.7376063$. The latter is **not** the full projected convergence-power ratio: projection samples multiple redshifts and wavenumbers.

The large amplitude difference from matched GR is dominated by the assumed local-gravity normalization. The new coupled-source correction is much smaller and approximately decreases as $k^{-2}$ on these subhorizon scales. The inherited finite-range force correction increases roughly as $k^2$ while the sampled scales remain longer than its ranges. Their opposite trends are visible separately in the second diagnostic plot; neither should be mistaken for an independently fitted detection.

At $k=0.02$, replacing the forced scalar seed with zero scalar perturbations changes final growth by $1.10\times10^{-7}$ fractionally. At $k=0.005$ the change is $2.69\times10^{-5}$, so the largest-scale correction is more sensitive to initial field waves. Radiation is a perfect-fluid approximation; neutrino anisotropic stress, a Boltzmann hierarchy, nonlinear evolution, and baryonic feedback are outside this block.

## 6. The lensing integral and tomographic predictions

For a source plane at comoving distance $\chi_s$, dimensionless $W$ gives the lensing potential

$$\psi(\hat{\mathbf n})=2\int_0^{\chi_s}d\chi\,
\frac{\chi_s-\chi}{\chi_s\chi}\,W(\chi\hat{\mathbf n},z),\qquad
\kappa=\frac12\nabla_\theta^2\psi.$$

The Born and Limber approximations give the convergence power [3]

$$C_\ell^{\kappa\kappa}\simeq[\ell(\ell+1)]^2
\int_0^{\chi_s}d\chi\,\frac{(\chi_s-\chi)^2}{\chi_s^2\chi^4}
P_W\left(\frac{\ell+1/2}{\chi},z\right).$$

With the transfer normalized to $\Delta_i=1$, $P_W=T_W^2P_i(k)$, where $P_i$ is the initial comoving matter power at $a_i=0.1$, in Mpc$^3$. At equal geometry and common initial power, the ratio of lensing-power integrands is therefore

$$\boxed{\mathcal R_\ell(z)=\left[\frac{T_W(k_\ell,z)}{T_{W,\rm GR}(k_\ell,z)}\right]^2,\qquad k_\ell=\frac{\ell+1/2}{\chi(z)}.}$$

This ratio requires no invented spectrum normalization. The output includes both $\mathcal R_\ell(z)$ and the absolute kernel multiplying an externally supplied $P_i(k)$, including $d\chi/dz=c/H$.

For an **illustrative source plane $z_s=2$**, we retain only lens samples $0.1\le z\le1.99$ and $0.005\le k_\ell\le0.1$ Mpc$^{-1}$:

| Multipole | Retained lens-redshift samples | Sampled integrand-ratio range |
|---:|---:|---:|
| 20 | 0.100–1.308 | 0.7411–0.7811 |
| 50 | 0.119–1.990 | 0.7418–0.7970 |
| 100 | 0.242–1.990 | 0.7462–0.7968 |

For any common nonnegative initial spectrum, the ratio of the corresponding **discretized, band-limited integrals** lies between these sampled extrema. This is a roughly 20–26% suppression of this selected contribution under the assumed normalization. It is not a forecast for the complete survey spectrum; omitted redshifts/scales, the real source distribution, nonlinear power, and projection accuracy must be supplied before that claim. The lowest multipole is a Limber illustration, not a precision low-$\ell$ calculation.

`projection.project_band(initial_power, ell=50)` evaluates the stored candidate and GR integrals for a supplied spectrum. Its validation uses an explicitly synthetic unit spectrum solely to test the integral and positivity bounds; no synthetic spectrum is represented as cosmological data. The routine rejects negative/nonfinite power and returns the retained redshift and wavenumber limits.

## 7. A joint lensing–velocity test

Define the velocity growth transfer $f_\theta=-u_m/\Delta_m$. The ideal linear lensing-to-velocity statistic is

$$\boxed{E_G(k,z)=\frac{\Omega_{m0}\Sigma_{\rm eff}(k,z)}{f_\theta(k,z)}.}$$

This is the theoretical ratio underlying the $E_G$ observable introduced in [4]. We retain $f_\theta$ rather than silently identifying it with $d\ln\Delta_m/d\ln a$; their difference is small but calculable here. The common initial amplitude cancels. A survey estimator still requires galaxy-bias control, redshift kernels, velocity/RSD modeling, and covariance.

At $k=0.02$ Mpc$^{-1}$ and $z=0$,

$$E_G^{\rm candidate}=0.5741904,\qquad E_G^{\rm GR}=0.5916098,$$

a difference of approximately $-2.94\%$. Thus the joint test remains informative even when an overall power-spectrum amplitude is marginalized. This is a conditional model difference, not a significance or exclusion level.

## 8. Deliverables, validation, and the next observational input

The package contains the coupled solver, executed notebook, four independent PNGs, complete sampled transfer arrays, CSV summaries, lensing kernels, and the band-projection API. **64 checks pass**, including the physical GR limit, normalization, numerical convergence, metric constraints, interpolation, inherited source hashes, and a synthetic projection test. The matched-background comparison changes the perturbation physics while retaining the reference expansion. The old source and cosmological calibration remain intact.

The next LSS input is a specified common initial matter spectrum and an observed source-redshift distribution (plus their uncertainties). Those turn the existing kernels into absolute convergence, clustering, and cross-correlation predictions. A real joint likelihood would then compare those predictions with measured shear and velocities/RSD. No microscopic-origin work is required for that next calculation.

## 9. Primary references

1. C.-P. Ma and E. Bertschinger, *Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges*, [arXiv:astro-ph/9506072](https://arxiv.org/pdf/astro-ph/9506072). Standard metric and fluid conventions; our radiation treatment is deliberately simpler than their Boltzmann hierarchy.
2. J. Magana et al., *Structure formation with scalar field dark matter: the field approach*, [arXiv:1204.5255](https://arxiv.org/pdf/1204.5255), especially Eq. (4.9). Used for the canonical perturbation equation, not that paper's dark-matter potential or phenomenology.
3. J. Harnois-Deraps et al., *Testing Modified Gravity with Cosmic Shear*, [arXiv:1506.06313](https://arxiv.org/pdf/1506.06313), especially the conformal-potential discussion and Eqs. (31)–(33). Supports the Weyl-potential projection and distinction between force and light deflection.
4. P. Zhang, M. Liguori, R. Bean and S. Dodelson, *A discriminating probe of gravity at cosmological scales*, [arXiv:0704.1932](https://arxiv.org/pdf/0704.1932). Primary definition and observational motivation for $E_G$.

All candidate-specific numbers above come from this block. The inherited WEB-002 report and modules are retained as immutable input snapshots, with hashes in `inputs/provenance.json`. The package does not download observational data or use the Roman/Abell image as a calibrated mass map.
