# IHD-WEB-005 — Developing the clustered information response

John Kyle Gregory / Krazetinks · 10 December 2026

**Finite result:** a conserved low-pressure response can recover the reference growth and Weyl potential at the amplitude identified by WEB-004. A pressureless, initially tracking component does so exactly within the chosen reference equations. We derive its required constitutive behavior and the first variation of the existing information-energy trace. The physical IHD spectrum, its slow response mode, and the initial correlations have not yet been derived. This is an inverse target and a route to constitutive closure, not an independent prediction of the matter fraction.

## 1. Starting from Information Horizon Dynamics

The source is not an arbitrary new scalar. The adopted IHD Norm Energy Trace Product is

$$\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),\qquad
\widehat N_I=\frac{1}{2\pi}\int d\omega\,\widehat S_I(\omega),\qquad
\widehat E_A=E_*\widehat A^{1/2}.$$

The existing background construction is $\rho_I^{(E)}=\epsilon_I F_I(\Delta)$, with the prescribed accessibility function. The present task is to identify the spatial energy, momentum and stress response this machinery must supply. A source trace alone does not determine every stress component.

We retain the reviewed IHD expansion history and the WEB-004 benchmark $\Omega_b=0.048281949664$, $\Omega_m=0.307511457$. Their difference is

$$\Omega_C=0.259229507336,\qquad \Omega_C/\Omega_b=5.369077039.$$

This amplitude is an inverse requirement. It is not derived by the calculations below from a channel or spectrum.

The dynamical benchmark uses $G_*=\zeta G_{\rm lab}$ with $\zeta=0.925925926$. The earlier heavy-field fifth-force term is disabled in both benchmark and reference: its omitted exchange/stress terms would obscure exact conservation. The reference is the inherited total-pressureless-matter plus canonical residual-field solution with this same coupling, not laboratory-G GR. At $k=0.02\,{\rm Mpc}^{-1}$ its final growth differs from the earlier force-enabled candidate by about $5.12\times10^{-7}$ fractionally. Exact recovery below applies to this explicitly named conserved reference.

WEB-004's 5.8786 source ratio was the equal-contrast target for laboratory-G GR with a weaker $G_*$. It is a different normalization and must not be interchanged with the present same-$G_*$ target 5.3691.

## 2. The conserved inverse stress target

Use $c=1$ in perturbation equations and $N=\ln a$. Let $B$ denote the old smooth residual field and $C$ the required clustered response. The necessary mean bookkeeping on the retained background is

$$\bar\rho_I=\bar\rho_B+\bar\rho_C,\qquad
\bar p_I=\bar p_B,\qquad
\bar\rho_C=\rho_{c,\rm lab,0}\Omega_C a^{-3}.$$

In critical-density units this is exactly the reconstructed mean information-sector density already used in WEB-004:

$$R_I=E^2/\zeta-\Omega_b a^{-3}-\Omega_r a^{-4}.$$

No density is added on top of this mean. We change its internal perturbation response. This reconstructed $R_I$ is a required replacement-sector background; it is **not already proved equal to the original fixed-$\epsilon_I F_I$ source** after removing the old matter term. The spectral construction must ultimately reproduce both this mean requirement and its perturbations, or predict and test a different expansion history.

For constant $\Omega_C$ and a pressureless geodesic flow,

$$T_C^{\mu\nu}=\rho_C u_C^\mu u_C^\nu,\qquad
\nabla_\mu(\rho_Cu_C^\mu)=0,\qquad
u_C^\mu\nabla_\mu u_C^\nu=0.$$

These imply $\nabla_\mu T_C^{\mu\nu}=0$. Therefore $T_I^{\mu\nu}=T_B^{\mu\nu}+T_C^{\mu\nu}$ is conserved if the retained $B$ source is conserved. This defines a complete inverse target for energy, momentum and stress, rather than a density-only enhancement. Its pressureless limit is mathematically the same clustering behavior as an extra dust component; calling it informational does not establish a distinct mechanism.

In conformal Newtonian gauge,

$$ds^2=a^2[-(1+2\Psi)d\eta^2+(1-2\Phi)d\mathbf x^2],$$

define $\mathcal H=aH$, $u_i=\theta_i/\mathcal H$, $K=k/\mathcal H$ in $c=1$ units, and $\Delta_i=\delta_i+3u_i/K^2$ for pressureless backgrounds. The no-anisotropic-stress benchmark has $\Phi=\Psi$. The clustering source supplied by $C$ is $\bar\rho_C\Delta_C$, while its momentum source is $\bar\rho_Cu_C$. Both enter the Einstein constraints. Momentum cannot be omitted while maintaining the same metric response.

## 3. Constitutive behavior required of the information sector

Consider a **conditional long-wavelength closure** with a physical conserved current $J^\mu=nu^\mu$ and energy density $\mathcal E_C(n)$ at fixed entropy per carrier. Varying $E=V\mathcal E_C(N_C/V)$ at fixed $N_C$ gives

$$p_C=-\left.\frac{\partial E}{\partial V}\right|_{N_C}
=n\mathcal E_C'(n)-\mathcal E_C(n),\qquad
c_{a,C}^2=\frac{dp_C}{d\mathcal E_C}
=\frac{n\mathcal E_C''(n)}{\mathcal E_C'(n)}.$$

Hence the pressureless target requires

$$\boxed{\mathcal E_C(n)=e_C n,\quad e_C>0,\quad p_C=0,\quad c_{a,C}^2=0.}$$

This is a constitutive requirement to test against the information-energy trace, not a claim that IHD already possesses this current. The reviewed ledger keeps the physical information charge/current contingent. A Shannon entropy or a changing accessibility count is not automatically conserved. If the energy per conserved carrier changes as $e_C\propto a^{-1}$, the separately conserved component instead has $w_C=1/3$; ordinary spectral redshifting does not automatically produce dust.

At the spectral level, a candidate channel must support approximately linear energy-density dependence on a transported occupation density, with small compressional curvature. The simple finite-dimensional illustration $\widehat N_C=n\widehat N_0$, fixed $\widehat E_A$, yields this scaling, but a physical channel must justify the fixed energy weights, the current, and its spatial transport. The product $e_C n_0/c^2$ must then equal the required present mass-equivalent density without calibrating both factors to that target.

A positive rest-frame pressure response can be introduced as a **phenomenological sensitivity test**, independently of the zero background pressure:

Before introducing that scan, the spectral version of the mean-pressure condition is worth making explicit. Suppose an excitation channel has a transported comoving occupation operator $\widehat{\mathcal N}_C$ that is constant along the homogeneous expansion, so its physical-density operator is $a^{-3}\widehat{\mathcal N}_C$. With the physical energy weights $\widehat E_A(a)$, including any running energy scale,

$$\mathcal E_C(a)=a^{-3}\operatorname{Tr}[\widehat E_A(a)\widehat{\mathcal N}_C],$$
$$\boxed{w_C=-\frac13\frac{\operatorname{Tr}[(\partial_{\ln a}\widehat E_A)\widehat{\mathcal N}_C]}{\operatorname{Tr}[\widehat E_A\widehat{\mathcal N}_C]}.}$$

This follows by differentiating the trace and applying separate energy conservation. It is a conditional large-scale constitutive result: nearly constant energy per transported occupation gives matter-like mean dilution; weights scaling as $a^{-1}$ give radiation-like dilution. Changes of occupations, accessibility support, volume convention or boundary flux add terms. This occupation channel and its transport law still need to be identified in the IHD source. A small background pressure alone does not fix the rest-frame perturbation pressure.

For the numerical sensitivity scan we use

$$\delta p_C=c_s^2\bar\rho_C\Delta_C.$$

Here $c_s^2$ is dimensionless in units of $c^2$. For $c_s^2>0$ and $w_C=c_{a,C}^2=0$, the closure has an intrinsic nonadiabatic pressure perturbation. It is not the barotropic law $\mathcal E_C=e_Cn$ itself. Sound speed and anisotropic stress require a full constitutive model; the scan does not derive them from IHD.

The conserved equations used in the numerical scan are

$$\delta_{C,N}=-u_C+3\Phi_N-3c_s^2\delta_C-9c_s^2u_C/K^2,$$
$$u_{C,N}=-(2+h-3c_s^2)u_C+K^2(c_s^2\delta_C+\Psi),\qquad h=d\ln H/dN.$$

Baryons obey these equations with $c_s^2=0$. Perfect-fluid radiation, the retained canonical residual field and the metric evolve together. These are linear relativistic fluid equations; there is no quasistatic elimination of $C$. The numerical pressure scan is not a nonlinear galaxy/cluster simulation.

## 4. Why the slow mode and the initial state matter

At $c_s^2=0$, set $d=\delta_C-\delta_b$ and $v=u_C-u_b$. Subtracting the two conservation systems gives

$$v_N+(2+h)v=0,\qquad d_N=-v.$$

Therefore

$$v(N)=v_i e^{-\int_{N_i}^N(2+h)dN'},$$
$$d(N)=d_i-v_i\int_{N_i}^N e^{-\int_{N_i}^{s}(2+h)dN'}ds.$$

If density and velocity initially track, $d_i=v_i=0$, then $\Delta_C=\Delta_b$ at every later time. The total pressureless source is exactly $\Omega_m a^{-3}\Delta_b$, recovering the reference metric and growth without altering the mean expansion. Conservation proves the tracking solution; it does not predict its normalization or prepare that initial state.

Equivalently, in conformal time for the pressureless response,

$$\theta_C'+\mathcal H\theta_C=k^2\Psi,$$
$$\theta_C(\eta)=\frac{a_i}{a}\theta_{C,i}
+\frac{k^2}{a(\eta)}\int_{\eta_i}^{\eta}a(s)\Psi(s)ds,$$
$$\delta_C(\eta)=\delta_{C,i}+3[\Phi(\eta)-\Phi_i]
-\int_{\eta_i}^{\eta}\theta_C(s)ds.$$

This is a retarded response with explicit initial data. With frozen $\mathcal H$ and omitting the explicit $\Phi'$ drive for illustration, its Laplace-domain density response to $\Psi$ contains $-k^2/[s(s+\mathcal H)]$. The zero-frequency pole expresses a persistent density mode. It is not provided by merely increasing the amplitude of the previously tested gapped static Yukawa susceptibility. In the self-consistent problem the metric is coupled back to this density, producing gravitational growth.

The new numerical counterexample sets $\delta_C=u_C=0$ at $a_i=0.1$ while retaining the same baryon initial comoving contrast and growth slope. It recovers only 15.69% of the reference Weyl amplitude today at $k=0.02$. Thus a response activated with no prior perturbation at $z=9$ is insufficient in this declared benchmark. This is not a universal exclusion of later activation: a different source/exchange law would be a different calculation. The missing prehistory is an actual boundary condition of the spectral response, not a disposable integration constant.

## 5. First variation of the information-energy source

Let $X=\widehat A^{1/2}$ on a strictly positive operator subspace, and hold $E_*$, the integration measure and support, and the physical-volume normalization convention fixed. The source variation is

$$\boxed{\delta\epsilon_I=
\frac{E_*}{2\pi}\int d\omega\,
\operatorname{Tr}\left[X\,\delta\widehat S_I
+\delta X\,\widehat S_I\right].}$$

The first term describes a spectral-state/occupation change; the second describes a change in accessibility weights. They must both be retained. When the operators do not commute, $\delta X\ne\tfrac12A^{-1/2}\delta A$. Instead,

$$X\delta X+\delta X X=\delta A,$$
$$\boxed{(\delta X)_{ij}=\frac{(\delta A)_{ij}}{\sqrt{\lambda_i}+\sqrt{\lambda_j}}}$$

in the eigenbasis of $A$. Zero eigenvalues require separate domain/regularity treatment. If the energy scale, volume measure or support varies, its variation and boundary terms must be added. The implemented noncommuting two-channel check verifies this derivative by a centered finite difference; it is a mathematical benchmark, not an astrophysical spectrum.

If the existing background product is promoted to a local scalar constitutive ansatz, its first variation is

$$\delta\rho_I^{(E)}=F_I\delta\epsilon_I+\epsilon_I F_I'\delta\Delta.$$

This promotion is an additional hypothesis. With all quantities transformed to the same information-sector comoving slicing, the inverse matching condition is

$$F_I\delta\epsilon_{I,\mathrm{com}}+\epsilon_I F_I'\delta\Delta_{\mathrm{com}}
=c^2\left[\delta\rho_{B,\mathrm{com}}+\bar\rho_C\Delta_C\right].$$

The right side is now calculable for the target solution. The equation specifies the required spectral trace moment; it does not uniquely determine $\delta S_I$ or $\delta A$. The spectral response must also produce the required momentum and pressure, not only this one moment. A covariant causal influence functional and its metric variation, including state dependence and contact terms, are the route from the source to the full stress response. The prior homogeneous metric-variation work supplies part of that route; spatial conservation and constitutive closure remain to be completed.

## 6. Executed results and the cosmic-time target

The run uses $a_i=0.1$, $\Delta_b(a_i)=1$ as a transfer normalization, and the same initial slope 0.9509627073 as WEB-004. Unit-normalized transfer functions do not imply physically nonlinear initial perturbations.

At $k=0.02\,{\rm Mpc}^{-1}$:

| Response condition | Present baryon growth | Weyl amplitude / reference |
|---|---:|---:|
| $c_s^2=0$, initially tracking | 7.11995 | 1.00000 |
| $c_s^2=10^{-8}$, initially tracking | 7.11989 | 0.99996 |
| $c_s^2=10^{-6}$, initially tracking | 7.11443 | 0.99578 |
| $c_s^2=10^{-4}$, initially tracking | 6.60715 | 0.64379 |
| $c_s^2=0$, zero density/velocity seed | 2.98619 | 0.15692 |

For this fixed mean, constant-sound-speed model and these initial conditions, the first five-percent present-Weyl-loss threshold is $c_s^2\simeq1.2071\times10^{-5}$ at $k=0.02$, and $4.8287\times10^{-7}$ at $k=0.1$. These correspond to $c_s/c\simeq0.00347$ and $0.000695$. They are conditional numerical design targets, not observational bounds or a derivation of an IHD sound speed. Changing the sound-speed history, initial state, shear stress or mean source requires recomputation.

The same reconstructed mean sector supports a changing internal clustered fraction:

| Redshift | Clustered share of required information-sector mean | Total information-sector $w$ |
|---:|---:|---:|
| 9 | 91.07% | -0.00259 |
| 3 | 87.66% | -0.03995 |
| 1 | 68.58% | -0.24803 |
| 0 | 25.13% | -0.72329 |

These are fractions within the reconstructed replacement sector, not fractions of the whole universe or measured cosmic inventories. The clustered-to-baryon mean-density ratio remains 5.3691 because both dilute as $a^{-3}$. The total sector has negative pressure at late times while retaining a clustering subcomponent. This explains why replacing its entire perturbation dynamics with one smooth canonical scalar lost the desired response.

## 7. What this step closes and what comes next

The package verifies conservation, exact reference recovery at zero sound speed with tracking initial data, the retarded relative-density identity, pressure sensitivity, and the noncommuting source derivative. **44 checks** cover provenance, these identities, numerical convergence and the threshold root solves; the executed summary records each tolerance and outcome. None is an observational detection test.

The precise next closure target is a long-wavelength information-channel model whose spectral variations produce:

1. The independently normalized mean energy assigned to the clustered part, together with the retained background response.
2. A transported slow occupation/accessibility mode with sufficiently small pressure response and controlled anisotropic stress.
3. The corresponding momentum response and correlated initial state, or a derived earlier history that prepares it.
4. The density trace moment above and consistent metric feedback, without inserting the required amplitude as though predicted.

We now have a concrete conserved target for that derivation. A dust-equivalent phenomenology alone would be a relabeling; the independent spectral/current derivation is what would make the result an IHD explanation.

## 8. Sources and reproduction

- Current IHD source and classification: [Observable Registry v1.11](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), especially sections 4–6 and 17–22; [source trace audit](https://chatgpt.com/library?file_id=libfile_b1c98c1e37088191870b7f57840428d7&account_id=personal), energy-floor section.
- Information-energy and accessibility lineage: [Revision 9](https://chatgpt.com/library?file_id=libfile_1361f63cb03481918c13cdb86be24c02&account_id=personal), sections 17–19. Later source definitions and normalization restrictions control the present use.
- Current/publicly recovered closure boundary: [Master Open Item Ledger](https://chatgpt.com/library?file_id=libfile_d6ed93896b308191b5777253b4dfe86a&account_id=personal), MF, P-B1 and information-current entries. No inaccessible later revision is presumed closed or reopened.
- W. Hu, [Structure Formation with Generalized Dark Matter](https://background.uchicago.edu/~whu/Papers/gdm.pdf), ApJ 506, 485 (1998): background equation of state, rest-frame pressure and anisotropic stress are distinct properties.
- C.-P. Ma and E. Bertschinger, [Cosmological Perturbation Theory in the Synchronous and Conformal Newtonian Gauges](https://arxiv.org/abs/astro-ph/9506072), ApJ 455, 7 (1995): perturbation conventions and fluid/metric conservation equations.

Install `requirements.txt`, then run `python run_analysis.py`. The ZIP includes hashed unchanged WEB-004 source modules, the new conserved response solver, numerical tables and sampled curves, two PNGs, and an executed notebook. The finite interval is $0\le z\le9$; no primordial/CMB, nonlinear-cluster or measured-shear likelihood is run.
