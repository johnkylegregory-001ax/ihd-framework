# IHD-WEB-002 — ODE solutions and a reconstructed background source

John Kyle Gregory / Krazetinks · 9 December 2026

**Result:** the inherited linear growth equation now has an explicit analytic solution in two useful limits and a complete numerical solution basis on the reviewed background. A canonical scalar potential also supplies the required background density and pressure over the tested interval. This is a conditional reconstruction, not a microscopic derivation of IHD, an observational fit, or a nonlinear cosmic-web calculation.

## 1. Equation, normalization, and scope

Use $N=\ln a$, with a prime denoting $d/dN$. The WEB-001 equation is

$$D''+P(N)D'-Q(k,N)D=0,\qquad P=2+h,\quad Q=\frac32\Omega_{m,\mathrm{lab}}\mu,\quad h=\frac{H'}H.$$

Here $\Omega_{m,\mathrm{lab}}=\Omega_{m0}a^{-3}/E^2$ and $E=H/H_0$. The conditional force response is

$$\mu(k,a)=\zeta\left[1+2\alpha^2\sum_i w_i\frac{k^2}{k^2+a^2\kappa_i^2}\right],\qquad \zeta=\frac{G_*}{G_{\rm lab}}=\frac1{1+2\alpha^2}.$$

We retain $\alpha=0.2$, physical length $L=0.03$ Mpc, and $\zeta=0.9259259259$. The two ranges and weights are inherited without modification from WEB-001. These are illustrative assumptions, not measured or fitted parameters. The background is the reviewed **Rev 15.3 active-theory adapter, validation_only**, with $H_0=67.777941$ km/s/Mpc, $\Omega_{m0}=0.307511457$, and $\Omega_{r0}=0.00009$. It is not the frozen Redshift SOP calibration. No frozen constants or formal framework revision are changed.

All computations cover $0.1\le a\le1$ (redshifts 9 to 0). Wavenumbers are comoving Mpc$^{-1}$, not $h$/Mpc. Large-$k$ solutions below demonstrate the differential equation; applying linear growth to nonlinear structure is not justified by this calculation.

## 2. Explicit matter-era solutions

For the prescribed matter-like expansion, $h=-3/2$, $\Omega_{m,\mathrm{lab}}\simeq1$, and approximately constant $\mu$, substitute $D=a^p=e^{pN}$. Then

$$p^2+\frac12p-\frac32\mu=0,$$

so the general solution is

$$\boxed{D(a)=C_+a^{p_+}+C_-a^{p_-},\qquad p_\pm=\frac{-1\pm\sqrt{1+24\mu}}4.}$$

At short wavelengths compared with both physical response ranges, $\mu\to1$ and the usual powers are $1,-3/2$. At long wavelengths, $\mu\to\zeta$ and

$$p_+=0.9547360246,\qquad p_-=-1.4547360246.$$

Thus the long-range growing solution is slower than $a$. This uses the fixed reference expansion and the local-gravity normalization. It is not the result for a dust-only universe whose expansion is recomputed with $G_*$ and no compensating source.

For initial $D_i,D_i'$ at $a_i$, use modes $(a/a_i)^{p_\pm}$. Their amplitudes are $A_+=(D_i'-p_-D_i)/(p_+-p_-)$ and $A_-=(p_+D_i-D_i')/(p_+-p_-)$.

## 3. Exact dust-plus-Lambda comparator

There is also a closed form beyond matter domination if $\mu$ is constant and $E^2=\Omega_{m0}a^{-3}+\Omega_{\Lambda0}$, with $\Omega_{\Lambda0}=1-\Omega_{m0}$ and radiation omitted. For either root $p=p_\pm$, set $x=-(\Omega_{\Lambda0}/\Omega_{m0})a^3$ and $D=a^pF(x)$. Substitution reduces the ODE to Gauss's equation

$$x(1-x)F_{xx}+[C-(A+B+1)x]F_x-ABF=0,$$

where $A=p/3$, $B=(p+2)/3$, and $C=(4p+7)/6$. Hence

$$\boxed{D_p(a)=a^p\,{}_2F_1\left(\frac p3,\frac{p+2}3;\frac{4p+7}6;-\frac{\Omega_{\Lambda0}}{\Omega_{m0}}a^3\right).}$$

For the parameters used here the two branches are independent. The numerical implementation checks both branches against their ODE and a separate initial-value integration. For GR the decaying branch is proportional to $H(a)$, which is another check. This comparator does **not** replace the scale-dependent equation on the IHD reference background.

## 4. Complete numerical solution on the reference background

Define $U(N_i)=1,U'(N_i)=0$ and $V(N_i)=0,V'(N_i)=1$. Then every solution is

$$\boxed{D(N)=D_iU(N)+D_i'V(N).}$$

Abel's identity gives a useful normalization check:

$$W[U,V](N)=UV'-U'V=\exp\!\left[-\int_{N_i}^N(2+h)ds\right]=\frac{a_i^2H_i}{a^2H}.$$

Once a nonzero growing solution $D_g$, normalized to one at $N_i$, is known, reduction of order gives the same second fundamental solution:

$$V(N)=D_g(N)\int_{N_i}^N\frac{a_i^2H_i}{a(s)^2H(s)D_g(s)^2}\,ds.$$

For visualization we also construct a growing and a decreasing basis. We integrate $D_g$ forward with $D_g(N_i)=1$ and initial slope $[-P_i+\sqrt{P_i^2+4Q_i}]/2$. We integrate a second solution backward from $a=1$ with logarithmic slope $[-P_f-\sqrt{P_f^2+4Q_f}]/2$, then normalize it to $D_d(N_i)=1$. Both are positive; $D_g'>0$ and $D_d'<0$ throughout the interval.

These are explicit **finite-interval boundary conventions**, not a claim to have selected the unique primordial growing mode or the asymptotic future decaying mode. A linear combination of independent modes remains possible; early-time or future boundary physics is needed to privilege one decomposition.

| Comoving $k$ (Mpc$^{-1}$) | $D_g(1)$ | $D_d(1)$ | $C_g$ for old $(D_i,D_i')=(1,1)$ | $C_d$ |
|---:|---:|---:|---:|---:|
| 0.1 | 7.11984217 | 0.02621422 | 1.02031511 | -0.02031511 |
| 1 | 7.13604764 | 0.02619650 | 1.01922845 | -0.01922845 |
| 10 | 7.50283115 | 0.02552566 | 1.00451726 | -0.00451726 |

The old initial condition is reproduced by $C_gD_g+C_dD_d$. Its previous growth factors therefore differ from the newly normalized $D_g$ values for a transparent reason: the initial slopes differ. The fundamental basis, Wronskian, reduction-of-order integral, old initial condition, and tighter integrations agree within the recorded tolerances.

## 5. The background source required by the normalization

Set $c=1$, $M_{\rm lab}^2=(8\pi G_{\rm lab})^{-1}$, and $\rho_{c0}=3M_{\rm lab}^2H_0^2$. Define $m=\Omega_{m0}a^{-3}$, $r=\Omega_{r0}a^{-4}$. The flat Friedmann and acceleration equations with $G_*=\zeta G_{\rm lab}$ require

$$\boxed{R\equiv\frac{\rho_B}{\rho_{c0}}=\frac{E^2}{\zeta}-m-r,\qquad P_B\equiv\frac{p_B}{\rho_{c0}}=-\frac{E^2}{\zeta}\left(1+\frac{2h}3\right)-\frac r3.}$$

These equations specify the **entire required residual background sector**. It replaces the residual sector in the reference expansion; adding it on top would double count that sector. At this leading order we neglect the inherited homogeneous Q/X corrections: WEB-001 estimated their conformal shift below $1.05\times10^{-9}$ on this interval and their present potential energy at approximately $1.60\times10^{-13}\rho_{c0}$.

Relative to the reference residual sector defined using $G_{\rm lab}$, the additional correction is only

$$\Delta R=(\zeta^{-1}-1)E^2=0.08E^2,\qquad \Delta P_B=-0.08E^2\left(1+\frac{2h}3\right).$$

| Present-day quantity | In units of $\rho_{c0}$ |
|---|---:|
| Total source density $R_0$ | 0.7723985430 |
| Total source pressure $P_{B0}$ | -0.7461622263 |
| Additional density over reference | 0.0800000000 |
| Additional pressure over reference | -0.0552690538 |

The total source has $w_{B0}=P_{B0}/R_0=-0.9660326693$. The value 0.772398543 is a density in **lab critical-density units**, not its fraction of the sum of all physical energy densities when $G_*\ne G_{\rm lab}$.

Differentiating $R$ yields $R'=(2hE^2/\zeta)+3m+4r$, and consequently $R'+3(R+P_B)=0$. Thus the required stress-energy is separately conserved at this order; an arbitrary density correction without its associated pressure would not suffice.

## 6. A physical field realization of that source

Throughout the tested interval, $R+P_B>0$. We can therefore construct a minimally coupled canonical scalar with action

$$S_B=\int d^4x\sqrt{-g}\left[-\frac12g^{\mu\nu}\partial_\mu\phi_B\partial_\nu\phi_B-V(\phi_B)\right].$$

This is a new phenomenological component, with no direct coupling to the inherited Q field. Scalar reconstruction from an expansion history is an established method [1]; the present construction applies it to the specific required source above.

The scalar stress-energy gives $\dot\phi_B^2=\rho_B+p_B$ and $V=(\rho_B-p_B)/2$. With $x=\phi_B/M_{\rm lab}$ and $v=V/\rho_{c0}$, its explicit parametric solution is

$$\boxed{x(a)-x(a_i)=\int_{\ln a_i}^{\ln a}\sqrt{\frac{3[R(s)+P_B(s)]}{E(s)^2}}\,ds,\qquad v(a)=\frac{R(a)-P_B(a)}2.}$$

Choose $x(a_i)=0$ and the positive branch; reversing the field sign changes no background observable. Since $x$ is monotonic, this supplies a single-valued $v(x)$ on the sampled field interval. The CSV and NPZ contain the full numerical potential, not only its value today.

At $a=1$:

$$x_0=1.0234878400,\quad \frac{V_0}{\rho_{c0}}=0.7592803846,\quad \frac{\dot\phi_{B0}^2/2}{\rho_{c0}}=0.0131181584.$$

This excursion uses $M_{\rm lab}$, not the Planck mass defined with $G_*$. The potential decreases over the reconstructed interval. The positive kinetic term and canonical action give a healthy kinetic sign and rest-frame sound speed $c_s^2=1$ for this isolated scalar; that does not establish global stability or an attractor for the entire proposed theory.

We tested more than substitution into the requested $H(a)$. Using a spline of $v(x)$, we independently solved the scalar and Friedmann equations:

$$E^2=\frac{\zeta[m+r+v(x)]}{1-\zeta x'^2/6},\qquad h=-\frac{3\zeta}{2E^2}\left[m+\frac43r+\frac{E^2x'^2}3\right],$$

$$x''=-(3+h)x'-\frac{3v_x}{E^2}.$$

With the reconstructed initial field position and velocity, the maximum fractional disagreement in $H$ is $2.055\times10^{-11}$; halving the potential sampling resolution also passes the stated $10^{-8}$ tolerance. The reconstructed Klein-Gordon residual is below $1.1\times10^{-14}$ after division by $E^2$. These are numerical consistency errors, not physical accuracy or observational uncertainty.

## 7. What closes here, and what remains open

The ODE solution space and the leading homogeneous source are now explicit. The source need not remain an unspecified bookkeeping term: one canonical action and a tabulated potential realize it on $0.1\le a\le1$. The construction is not unique across possible field theories, and the potential outside the reconstructed interval is not determined. The coupling $\alpha$ and length $L$ remain assumed; this calculation does not derive their normalization from IHD microphysics.

The growth solutions still use the **smooth-source approximation**. A canonical scalar has perturbations; setting $\delta\phi_B=0$ identically is not the exact coupled solution. The dimensional estimate for the metric contribution $-\dot\phi_B^2\Psi$ to its density perturbation, relative to matter clustering, is

$$\zeta\frac{3(R+P_B)}{2E^2}\left(\frac{aH}{ck}\right)^2.$$

It reaches about $4.38\times10^{-5}$ at $k=0.02$ Mpc$^{-1}$ on this interval. This is one-term scale estimation, **not** a computed full scalar perturbation, error bound, or cancellation analysis. Small source perturbations can matter when the candidate scale-dependent signal is itself tiny. The next physical extension is the coupled scalar–matter–metric perturbation system and a joint growth/lensing comparison. Early-universe consistency, primordial initial conditions, and nonlinear structure formation remain untested. At the early end of this interval the source has nearly matter-like background pressure but unit rest-frame sound speed; those are distinct properties and must be retained in that extension.

**Validation:** 36 checks pass. These cover inherited-source hashes, analytic modes, independent numerical modes, the Wronskian, reduction of order, initial-condition reconstruction, convergence, source conservation, background normalization, kinetic positivity, the scalar equation, and independently evolved expansion. No galaxy images, catalogs, shear measurements, or observed kinematics were fitted in this block.

**WEB-001 display erratum:** its field-equation display omitted a plus sign before the stiffness matrix. The intended term is $\delta\ddot{\mathbf q}+3H\delta\dot{\mathbf q}+K\delta\mathbf q$. Its implementation already used the positive stiffness term, so this is a typesetting correction and does not change those numerical results. The inherited report is retained unaltered for provenance.

## 8. Sources and reproducibility

1. A. A. Starobinsky, *How to determine an effective potential for a variable cosmological term*, [arXiv:astro-ph/9810431](https://arxiv.org/pdf/astro-ph/9810431). Primary reference for canonical scalar reconstruction from expansion or growth information; it does not establish IHD or validate the present parameters.
2. Inherited WEB-001 model and reviewed background adapter, copied byte-for-byte into this block; SHA-256 hashes appear in `inputs/provenance.json`.

The constant-$\mu$ hypergeometric expression above is derived by substitution here and checked computationally. Numerical claims in this document are generated by this block, not taken from the cited paper. Run `python run_analysis.py` from the extracted package. `python build_notebook.py` rebuilds the executed notebook using in-process IPython with real captured outputs. No network access is needed. All plots, numerical tables, checks, and the environment version record are included.
