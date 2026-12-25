# IHD-WEB-004 — Can the retained response replace an inferred matter excess?

John Kyle Gregory / Krazetinks · 10 December 2026

**Result: the retained MAP/WEB candidate fails this baryonic-source check.** An exact static bound prevents its unscreened conformal force from exceeding Newtonian gravity normalized to the measured laboratory G. A coupled calculation with baryons as the only pressureless material component also fails to reproduce the previous growth and lensing transfers under the same expansion and initial matter-contrast conditions. This is a result about a specific conditional local-parent model, not a no-go theorem for all IHD responses or a demonstration that dark-matter particles exist.

## 1. What was actually tested

We recovered the saved MAP-002 and WEB-003 packages, inspected the current observable registry, and preserved their inputs as immutable snapshots. The registry identifies the local two-field parent as a diagnostic with an exact-IHD-matching obstruction; it is not a completed IHD theory. Our test therefore cannot be generalized to every response in the framework.

The retained assumptions are universal unscreened conformal matter coupling, positive static residues, the local two-field susceptibility, alpha=0.2, and physical length L=30 kpc. The resulting ranges are approximately 25.292 and 10.234 kpc. The background remains the reviewed active-theory validation adapter used in WEB-003. No frozen Redshift SOP parameter or prior artifact is changed.

For a baryon-density benchmark we use the light-element analysis of Schoneberg [1], omega_b = Omega_b h^2 = 0.02218 +/- 0.00055. At H0=67.777941 km/s/Mpc this gives

$$\Omega_{b0}=0.04828195\pm0.00119725.$$

This is a conditional standard-BBN input, not a model-independent measurement or an early-universe IHD validation. We also test a wider illustrative range 0.04 <= Omega_b0 <= 0.06. The benchmark includes gas and other ordinary baryons, not only optically luminous stars. Its use does not identify the previous total matter parameter with measured ordinary matter.

The old pressureless source is Omega_m0=0.307511457. Its removal is explicit: every pressureless density and perturbation source in the new run uses Omega_b0 instead. The expansion history itself is held fixed to isolate the change in source physics.

## 2. A static obstruction that cannot be removed by changing alpha or L

MAP-002 derives positive residues w_i summing to one. In the static Fourier response,

$$F(k,a)=\sum_iw_i\frac{k^2}{k^2+a^2\kappa_i^2},\qquad0\le F\le1.$$

Laboratory calibration in the retained unscreened model gives

$$G_{\rm lab}=G_*(1+2\alpha^2),\qquad
\mu_{\rm stat}=\frac{1+2\alpha^2F}{1+2\alpha^2}.$$

Therefore,

$$\boxed{\frac1{1+2\alpha^2}\le\mu_{\rm stat}\le1.}$$

For alpha=0.2, the interval is [0.925926,1]. The scalar force is attractive relative to the bare Einstein coupling G_*, but its attraction is already included in the locally measured G_lab. At longer separations its contribution declines. The laboratory-normalized response cannot provide an excess above Newtonian gravity in this static Fourier setting.

For an isolated point source, MAP-002 gives the exact static force ratio

$$\gamma_r\equiv\frac{g(r)}{G_{\rm lab}M/r^2}
=\frac{1+2\alpha^2\sum_iw_i(1+\kappa_i r)e^{-\kappa_i r}}{1+2\alpha^2}.$$

Since the derivative of (1+x)e^{-x} is -xe^{-x}, its value lies between zero and one for x>=0. Consequently the same bound holds for gamma_r. This conclusion is independent of the positive ranges and coupling magnitude. A scan checks the implementation, but the inequality itself is analytical.

At an illustrative separation of 10,000 AU, gamma_r=0.9999999999998065: effectively Newtonian. The reported wide-binary central enhancement of about 1.60 [2] is inaccessible to this static point-source branch. This is not an individual-binary fit or a conclusion that the observational anomaly is settled. The latest paper reports substantial sensitivity to two systems. Nor does this bound apply to every arbitrary extended-source force ratio: Yukawa outer-shell contributions require the extended kernel.

The leading fixed-density Weyl coupling is Sigma=zeta=G_*/G_lab=0.925926, because the direct conformal scalar contribution cancels from the Weyl potential. Retuning alpha or L within the same assumptions cannot produce the required simultaneous static enhancement of dynamics and lensing. A different environmental calibration, matter coupling, or gravitating response stress would change the model and needs its own equations.

## 3. Quantifying the required response

For equal matter density contrast and the same expansion, matching the old GR pressureless source with baryons requires, at leading subhorizon order,

$$\mu_b\Omega_{b0}=\Omega_{m0},\qquad
\Sigma_b\Omega_{b0}=\Omega_{m0}.$$

Thus the equal-contrast source target is

$$\boxed{\mu_b\simeq\Sigma_b\simeq\frac{\Omega_{m0}}{\Omega_{b0}}=6.36908.}$$

This is a benchmark target for reproducing the old model's source, not a measured universal gravity multiplier, a galaxy-by-galaxy baryon discrepancy, or an observational exclusion statistic. It neglects the small reference residual-source perturbations when writing the simple equality. For Omega_b0 in [0.04,0.06], the target remains between 5.13 and 7.69, while the retained static mu cannot exceed one.

If the enhancement instead comes from an extra comoving field source delta rho_B,com inside the Einstein constraint with G_*, equal-contrast matching requires

$$\frac{\delta\rho_{B,\rm com}}{\rho_b\Delta_b}
\simeq\frac{\Omega_{m0}}{\zeta\Omega_{b0}}-1=5.87860.$$

This is a target for the response equations to produce. Naming it an effective density does not supply those equations. Relative to a laboratory-G Poisson equation, the required extra response is approximately (6.36908-1) times the baryonic source. These two numbers use different gravitational normalizations and should not be conflated.

## 4. Giving the background field the opportunity to compensate

The retained canonical background component is reconstructed again using the baryonic pressureless source. With E=H/H0, h=d ln H/d ln a, and radiation r=Omega_r0 a^{-4},

$$R_B=\frac{E^2}{\zeta}-\Omega_{b0}a^{-3}-r,\qquad
P_B=-\frac{E^2}{\zeta}\left(1+\frac{2h}{3}\right)-\frac r3.$$

Here R_B and P_B are in units of today's laboratory critical density. Compared with WEB-003,

$$R_{B,\rm new}=R_{B,\rm old}+(\Omega_{m0}-\Omega_{b0})a^{-3},\qquad
P_{B,\rm new}=P_{B,\rm old}.$$

The removed homogeneous matter density has therefore been transferred into the reconstructed field's mean energy. It has not vanished from the expansion equation. Today R_B=1.03162805 and P_B=-0.74616223, giving w_B=-0.72328610. R_B greater than one does not violate flatness: these are laboratory critical-density units, and the Einstein coupling is zeta G_lab.

This is a baryonic-pressureless-matter plus canonical-field model, not a stress tensor containing only baryons and radiation. We deliberately allow the reconstructed field to preserve H(a), giving it an opportunity to replace the removed clustering source too. Its positive kinetic term permits the canonical reconstruction, but its rest-frame sound speed remains one. Background density replacement is not automatically replacement of matter clustering.

The new code subclasses the existing coupled solver without altering the inherited source files. It replaces the matter density in the background and perturbed equations and reconstructs the scalar potential derivatives consistently. The baryon growth, velocity, scalar perturbation, perfect-fluid radiation, and metric are then evolved together as in WEB-003. The inherited heavy-field response remains quasistatic; its omitted stress/frame terms retain the previous approximation scope.

## 5. Executed growth and lensing comparison

The controlled run uses a_i=0.1, Delta_b(a_i)=1, and Delta_b'(a_i)=0.9509627073, exactly the previous common matter-contrast normalization. Unit contrast is a transfer normalization. The actual perturbation amplitude can be small. No primordial spectrum or observed shear data are fitted.

| k (comoving Mpc^-1) | Baryonic D(1) | Previous candidate D(1) | D_b / D_previous | W_b / W_previous |
|---:|---:|---:|---:|---:|
| 0.005 | 2.76203 | 7.12410 | 0.38770 | 0.06092 |
| 0.02 | 2.77115 | 7.11995 | 0.38921 | 0.06111 |
| 0.1 | 2.77177 | 7.11977 | 0.38931 | 0.06112 |

At k=0.02, the new growth is 36.10% and its Weyl amplitude 5.25% of the matched-expansion total-matter GR control. These are transfer comparisons at fixed initial density contrast, not measured suppression factors or a completed likelihood. Different initial amplitudes can rescale some power amplitudes; that freedom must be tested jointly with initial-spectrum shape, velocities, baryonic tracers, and lensing. It does not evade the static force bound.

The computed present scalar comoving source divided by the baryonic source is only 5.06e-5 at k=0.02, compared with the equal-contrast GR target 5.8786. The large mean field density does not generate a comparable clustered perturbation under the declared seeds. At k=0.005 the ratio is 8.40e-4; at k=0.1 it is 2.03e-6.

The matter-era limit explains the slow growth. On the prescribed matter-like reference expansion, the pressureless source fraction is Omega_b0/Omega_m0, so

$$p_\pm=\frac{-1\pm\sqrt{1+24\zeta\Omega_{b0}/\Omega_{m0}}}{4}
=0.279686,\;-0.779686.$$

The previous long-range powers were 0.954736 and -1.454736. This is the fixed-expansion, smooth-source limit, not a self-consistent dust-only background.

## 6. Sensitivity and acceptance

For Omega_b0 from 0.04 to 0.06, the common-initial-slope run gives D(1)=2.67–2.92, still far below the old candidate's 7.12. Choosing each baryonic case's own local growing-root initial slope gives D(1)=1.64–1.96; the central case is 1.77312. Thus the high common initial growth rate was already generous to the baryonic branch.

Replacing the approximately forced scalar seed with s=s'=0 changes final growth by 2.59e-7 fractionally at k=0.02, and 6.43e-5 at k=0.005. These test two stated seed choices, not every possible isocurvature initial state. An arbitrarily imposed large independent field perturbation would be a new source assumption, not a baryon-sourced prediction established here.

**27 numerical/provenance checks pass; the scientific replacement criterion fails.** The checks cover source hashes, bounds, recovery of WEB-003 when Omega_b is restored to Omega_m, the mean-source replacement identity, initial conditions, tolerance convergence, and metric constraints. The baryonic run's maximum normalized energy-constraint residual is approximately 1.08e-10. Numerical consistency and physical success are separate questions.

This audit neither proves dark matter nor dismisses IHD. It establishes that the already implemented unscreened conformal two-field branch plus canonical smooth background cannot perform the requested replacement under this comparison. The previous total-matter success must not be described as a baryon-only success.

## 7. The specific large-scale open item

An alternate response must provide a positive, sufficiently large baryon-to-metric response in both the dynamical and Weyl channels, with consistent conservation and initial conditions. The current fixed-density Weyl cancellation and laboratory-normalized static upper bound prevent that in the tested branch. A new response cannot be obtained merely by increasing alpha or relabeling the mean field energy.

The useful next target is the conserved inhomogeneous response stress already identified as open in the registry: determine whether it supplies the required comoving clustering and Weyl source from ordinary matter. Its spatial response, effective pressure/anisotropic stress, and causal evolution must be specified together. This is an LSS field-response question. No microscopic-origin detour is required, and no new kernel is inserted as though already derived.

## 8. Sources and reproducibility

1. N. Schoneberg, *The 2024 BBN baryon abundance update*, [arXiv:2401.15054v3](https://arxiv.org/html/2401.15054v3). Baryon-density benchmark and nuclear-rate sensitivity; not an IHD-specific early-universe prior.
2. K.-H. Chae et al., *Detection of Gravitational Anomaly at Low Acceleration from a Highest-quality Sample of 36 Wide Binaries with Accurate 3D Velocities*, [arXiv:2601.21728v5](https://arxiv.org/html/2601.21728v5). Reported binary enhancement only; no catalog fit is attempted here.
3. Saved MAP-002 and WEB-003 derivations and modules, copied byte-for-byte and hashed in `inputs/provenance.json`. Current observable registry v1.11, especially its classification of the local-parent diagnostic, was also consulted.

Run `python run_analysis.py` to regenerate results, or `python build_notebook.py` to rebuild the executed notebook. The package contains the numerical comparison CSV, full sampled arrays, three standalone PNGs, source snapshots, software versions, and a manifest. Frozen calibration and earlier artifacts remain unchanged.
