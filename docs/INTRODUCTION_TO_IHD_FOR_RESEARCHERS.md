# An Introduction to Information Horizon Dynamics (IHD) for Researchers

**An Open Invitation to Explore, Test, Critique, and Advance a Horizon-Information Framework for Cosmology, Gravity, and Fundamental Physics**

---

## Dear Fellow Researcher,

Whether you spend your days computing black hole perturbation spectra, mapping the large-scale structure of the universe with galaxy surveys and gravitational lensing, probing quantum open systems and superfluid phases, or hunting for clean mathematical structures that connect gravity and information—**welcome**.

**Information Horizon Dynamics (IHD)** is a living, open, and self-auditing research program founded by **John Kyle Gregory** and developed in an open human-led, multi-agent research workflow. Its core question is simple to state and deep to work out:

> *What happens to gravity, quantum statistics, black hole horizons, and cosmic expansion when operational **information accessibility**—how much of a physical state remains accessible to an observer or channel—is treated as a primary dynamical variable rather than a post-hoc bookkeeping footnote?*

Just as important as what IHD *proposes* is **how it is practiced**. We do not ask anyone to accept IHD on faith, nor do we hide null results, broken approximations, or open bottlenecks. Across more than fifty numbered revisions—from the early *Jewel* statistical foundations through **Revisions 16–16.3** (the accepted horizon and band baseline) and **Revisions 17–17.3** (coarse-action, Kerr–Weyl, and SPT-3G/ACT audits)—every shortcut that failed an audit has been openly retired, every assumption has been tagged with its evidence class, and every unresolved physical input has been localized into an explicit **open gate**.

**Our invitation to you is genuine:** read the theorems, test them in your own code, try to break them with real observatory data, close an open gate, or prove a sharper no-go result. A framework succeeds scientifically whether independent scrutiny sharpens it, extends it, or falsifies a branch cleanly.

---

## 1. What Is Information Horizon Dynamics?

At its foundation, IHD begins with **one operational accessibility kernel** and builds **four connected physical sectors** on top of it.

### The Primitive Kernel (Revisions 12–13, Decision `D12`)
For any declared physical channel $c$ (a cosmological mode band, a black hole exterior observer, a condensed-matter condensate fraction, or a quantum subsystem), IHD introduces a positive accessibility effect operator $0 \preceq \hat E_{\mathrm{acc}}^{(c)} \preceq \mathbb I$ acting on a quantum state $\rho$:

$$f^{(c)} = \mathrm{Tr}\!\left(\rho \hat E_{\mathrm{acc}}^{(c)}\right) \in [0,1], \qquad D_I^{(c)} = -\ln f^{(c)} \ge 0, \qquad g_I^{(c)} = 1 - f^{(c)} = 1 - e^{-D_I^{(c)}}.$$

- $f^{(c)}$ is the **accessible fraction** surviving the channel gate.
- $D_I^{(c)}$ is the **accessibility depth** (information deficit), whose covariant derivatives define accessibility currents and gravitational response $\mathcal A_{\mu\nu} = 2\,\delta D_I / \delta g^{\mu\nu}$.
- $g_I^{(c)}$ is the bounded **accessibility burden**.
- **Channel-Indexing Rule (`D12`):** Nothing downstream of $\hat E_{\mathrm{acc}}^{(c)}$ is assumed universal across unrelated physical systems. Cosmology, black hole horizons, and condensed matter share the same mathematical kernel while carrying distinct physical channel scales $E_*^{(c)}$.

---

### The Four Physical Sectors Built on the Kernel

#### 1. Cosmology & Large-Scale Structure (`FE Rev 7.1`, `Rev 9–17.3`, Calibration Series)
In homogeneous FLRW spacetime, the accessibility scale is dynamically dressed by cosmic expansion, $(E_{\mathrm{eff}}^*)^2 = (E_0^*)^2 + 4\hbar^2 H^2$, defining the **Dressed Spacetime Transform**:

$$\Delta(z) = \left(1 + \frac{4\hbar^2 H(z)^2}{(E_0^*)^2}\right)^{-1/2} = \left(1 + x_0 E(z)^2\right)^{-1/2}, \qquad F_I(\Delta) = 1 - \frac{\operatorname{artanh}\Delta + \Delta}{L_{\log}},$$

where the accepted spectral band width (`Rev 16.1`, `D16.1-1`, $\hbar$ convention) is fixed externally by Planck and CMB photon temperatures—**not fitted**:

$$L_{\log} = \ln\!\left(\frac{T_P}{T_\gamma}\right) = 73.028468 \pm 0.000209.$$

With the single dimensionless rate ratio $r = H_\epsilon / H_0 = \sqrt{\alpha_I}$ (where $H_\epsilon^2 = 8\pi G\epsilon_I/(3c^2)$ sets the **Gamma Energy Floor** $\epsilon_I$), the expansion history closes in the master variable $\Delta$:

$$E^2(z) = \Omega_{m0}(1+z)^3 + \Omega_{r0}(1+z)^4 + \alpha_I F_I(\Delta), \qquad \Omega_I(\Delta) = \frac{\Delta^2}{1-\Delta^2}F_I(\Delta), \qquad 1 - \Omega_I = \Omega_m + \Omega_r.$$

- **Dynamical near-$\Lambda$ behavior without a bare cosmological constant:** Today $w_{I0} \approx -0.9978$, evolving smoothly toward a late-time information-dominated de Sitter fixed point ($\Omega_I \to 1$, $H_\infty \approx 0.831\,H_0$).
- **Conserved linear perturbations (`Rev 16`, `D16-13/14`):** The accepted expansion-only `P-B1` cuscuton closure satisfies $\mu = \Sigma = \gamma_{\mathrm{slip}} = 1$ and $c_T = 1$, keeping growth and gravitational lensing locked together ($\Phi = \Psi$, `Rev 13.3`). `Rev 17` extends this conditionally via a coarse clock action $S_I = \int\sqrt{-g}\,[-\mathcal V + \mathcal K X + \frac{\mathcal C_2}{2}(X-1)^2 - \frac{1}{2}\mathcal B\mathcal J^2]$, showing exact expansion density–momentum cancellation $\Delta_I = 2\mathcal A v$.

#### 2. Black Hole Horizons & Gravitational Waves (`Rev 16–16.3`, `Rev 17.1–17.3`)
- **Binary Absorbing Film Stack (`Rev 16–16.1`):** A response strictly on the horizon leaf ($d \to \infty$) is proved unobservable from the exterior (`D16-1`). The accepted horizon model replaces it with a **binary stack of Ohmic absorbing films** ($J_j(\nu) = 2y_j\nu$) spaced by $\ln 2 / \kappa$ at heights $h_j = 2^j\ell_P$ above an absorbing floor at $1\,\ell_P$, with halving film strengths and **one free parameter $y_0$**. Prompt ringdown stays GR; the signature is late-time echoes (e.g., for GW250114: 30 films, onset $231.6\text{ ms}$ under the $\hbar$ band) and returned light.
- **Kerr State-Count & Weyl Structure (`Rev 17.1–17.2`):** Under the horizon normalization $G_N = c^3/(4\hbar\rho_I^H)$ ($S_H = k_B\rho_I^H A = k_B\ln W_H$), the Kerr mass formula becomes the two-channel **Horizon Mass State Count**,

  $$M^2 = \frac{\rho_I^H}{c^2}\left[\frac{\hbar^2}{\pi}\ln W_H + \frac{4\pi J^2}{\ln W_H}\right] \equiv M_Q^2 + M_J^2,$$

  whose derivatives reproduce exact Kerr $T_H$, $\Omega_H$, the first law, and the Smarr relation, and whose minimal Hilbert-space rotation $U_H(n_H)$ ($n_H = 2\pi J/(\hbar\ln W_H)$) matches the pole structure of the vacuum Kerr Weyl scalar $\Psi_2^H$.
- **Four predeclared observational searches (`Rev 16–16.1`):** Three LIGO/Virgo gravitational-wave echo searches (including the 7-merger parameter-free *cells-law* test, combined $p = 0.996$) and one Cyg X-1 returned-light search all returned **NULL** results. Both `CS-ECHO` and `CS-LIGHT` remain honestly at maturity **`H2`** until theory derives a lower bound on $y_0$.

#### 3. *Jewel* Accessibility Statistics & Condensed Matter (`Jewel Rev 1–10`)
- Conditioning state-space exclusion self-consistently on the *actual* available fraction yields the unconditionally stable quadratic occupancy law:

  $$y_g(n) = 1 - g_0 n - \frac{\lambda}{2}g_0(1-g_0)n^2, \qquad a_g(n) = g_0 + \lambda g_0(1-g_0)n, \qquad 0 < \lambda \le \frac{1+g_0}{2g_0},$$

  recovering **Haldane–Wu fractional exclusion statistics** strictly as the $\lambda \to 0$ limit, with microscopic amplitude closure $\lambda = D'(0)/g_0 = J_I/g_0$.
- Applied to **superfluid $^4\mathrm{He}$ (He II)** (`Jewel Rev 10`), the framework separates quantum and thermal accessibility depths $D_{\mathrm{total}}(T,P) = D_Q(P) + D_T(T,P)$, introduces the Shear Compression Integral (SCI), and sets a sharp 3D-XY critical falsifier $p_{\mathrm{crit}} = 2\beta/\nu \approx 1.038$.

#### 4. Accessibility Geometry & Gravitational Collapse (`Rev 11`, Collapse Review)
- Operational redshift elasticity $X_A = dD_I/d\ln(1+z)$ and spatial accessibility gradient $G_A^\mu = h^{\mu\nu}\nabla_\nu D_I$ lead to the **Freely Collapsing Surface Condition** ($\ell|d\ln(1+z)/d\ell| \to 2$ vs. $1$ for static hovering observers) while proving that local free-fall curvature remains finite at horizon formation ($r_s^2\Xi_R \to 0.483949$), cleanly separating local geometry from exterior transfer loss.

---

## 2. Internal Theorems & Exact Results You Can Audit or Build On

| Theorem / Structural Result | Core Mathematical Statement | Scope & Status | Source |
|---|---|---|---|
| **Theorem A: IHD Newtonian Correspondence** | $U_k^{\mathrm{grav}} = -\frac{4\pi G_N a^2}{k^2}G(k,a)$, with $G(k,a) = 1 + c_2\left(\frac{aH}{k}\right)^2 + \cdots \to 1$ as $k/(aH)\to\infty$; $c_2^{\min} = \frac{3}{2}\Omega_I\frac{1+w_I}{c_s^2}$ | **Closed** for retained local/quadratic response; recheck if nonminimal spatial operators are added | `Rev 17.1` |
| **Theorem B: Geometric Horizon Gate** | $\ln W_H \ge \frac{2\pi|J|}{\hbar} \iff |n_H| \le 1$, strictly distinct from the observer **Access Denied Gate** $\Gamma_{\mathfrak A}^{\mathrm{acc}} = W_{\mathfrak A}/W_H$ | **Closed** as IHD corollary of GR area–angular-momentum inequality (Dain–Reiris / Jaramillo) | `Rev 17.1` |
| **Kerr Weyl-Root & Kappa Transform Lock** | $\frac{\Im(-\Psi_2^H)^{1/3}}{\Re(-\Psi_2^H)^{1/3}} = n_H\cos\theta$; complex transform $\mathfrak C_H = \Delta e^{i\theta_H}$ lies on $\Delta = \cos\theta_H$ for bare vacuum Kerr | **Exact** in vacuum Kerr principal type-D frame; general IHD transform is 2D unless dynamics enforce lock | `Rev 17.2` |
| **Physical Two-Field Mode Spectrum** | Normalized Hessian $\widetilde{\mathbb H}_I = I + \Delta P$ ($P^2=I$) closes dynamically as $\omega_\pm^2 = \Omega_H^2(1\pm\Delta)$ with invariant 1-excitation subspace | **Closed** at quadratic order; residual local coefficients reduced to $\mu_0$ and $\delta M_{YY,0}^2$ | `Rev 17.1–17.2` |
| **Information–Geometry Balance (`IGB`) Boundary** | At $A=C \iff \Delta = 1/\sqrt{2}$ ($\kappa_I=1$, $\epsilon_I=Q_H$), $\lim_{A\to C}\omega_+^2\omega_-^2 = -\mathcal R_*(c_Q^2 p^2 + m_Q^2) < 0$ | **Conditional theorem:** genuine perturbative branch boundary unless gyroscopic residue $2-C_*+Mr_Sv_S=0$ | `Rev 17.2` |
| **One-Input Rate & Bridge Theorem** | $S_L(z)=H^2(z)$ entailed 3 ways; $E_0^* = 2\hbar H_\epsilon$; $B_I(z) = \frac{3(1+w_I)}{2\epsilon_H}$ identically; $\Omega_{m0}^{\mathrm{blind}}(H_0)$ governed by single ratio $r = H_\epsilon/H_0$ | **Closed** on retained FLRW branch; reduces de-ancestry to determining $\epsilon_I$ (NETP) to $<0.33\%$ | `Rev 14`, `15.3`, `15.5` |
| **Expansion Cancellation & $\mathcal C_2$ Non-Identifiability** | Comoving source $\Delta_I = 2\mathcal A v$; shifting $\delta P = \frac{1}{2}f(\tau)(X-1)^2$ leaves background unchanged while altering perturbed response | **Exact** for declared coarse clock action; proves background/expansion data alone cannot fix $\mathcal C_2$ | `Rev 16`, `17`, `WEB-030` |
| **Marginal-Slope, Centering & Covariance Laws** | Self-consistent $y_g = 1-g_0n-\frac{B}{2}n^2$ is unconditionally stable for $\lambda>0$; $\sum p_i J_i = 0$; $J_I = \mathrm{Cov}_p(w,J)/\langle w\rangle_p$ | **Proved** in Jewel kernel; Anghel (2010) reduces Gate `FES-A` to diagonal-exclusion check | `Jewel Rev 4, 6, 8, 9`, `Rev 15.6` |

### What Has Been Explicitly Retired (So You Don't Waste Time on Dead Ends)
- **Retired:** Old band width $L_{\log} = 73.94740646$ (superseded by $73.028468$, `D16.1-1`; see [IHD-CAL-016](../framework/calibration/IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf)).
- **Retired:** `Rev 7.1 eq. 13` curvature/shear couplings, running tensor mass $M_T$, and tensor friction (`D16-14`; $c_T = 1$ holds).
- **Retired:** Leaf-level QNM pole shifts, memory index $\eta$, and kernel-mode observables `CS-11/11a/11b` (`D16-12`).
- **Withdrawn:** The `Rev 16` retro-reflector statement on returned light (`Rev 16.2` relaxes Cyg X-1 bound to $y_0 < 0.31$ at best).
- **Rejected shortcuts:** Treating equal-occupation $Q_S/Y$ mode ratios ($68.22\%/31.78\%$ at $z=0$) or $1/3$ gradient participation as cosmic mass fractions (`Rev 17.3`, `HOR-050–052`); treating the `Rev 17.2` baryon ratio candidate $\Omega_b/\Omega_m \stackrel{?}{=} 1/(2\pi)$ as a theorem (ACT DR6 exact-chain posterior gives $f_b = 0.1538 \pm 0.0028$, $\Pr(f_b > 1/(2\pi)) = 0.0223$, `HOR-046`).

---

## 3. How You Can Use IHD in Your Research

1. **Large-Scale Structure, Cosmology & Dark-Sector Confrontation:**
   - Test the frozen background and the Planck-fitted registered theory branch (`c = π²/4`, $H_0 = 67.89 \pm 0.03$) against DESI DR2, SDSS, Pantheon+/Union3/DES-Dovekie, ACT DR6, and SPT-3G (once v3.1.0 unblocks). See [framework/calibration/README.md](../framework/calibration/README.md).
   - Compare against locked blind **Euclid 2027** predictions (`IHD-CAL-054`) and our ongoing **Vera Rubin Problem** galaxy-rotation studies ([figures/galaxy-rotation/README.md](../figures/galaxy-rotation/README.md)).
   - Investigate the $6.9\sigma$ local distance-ladder tension (`IHD-CAL-027`, `034–035`, `055–058`), where uniform accessibility dimming of all nearby light has already been ruled out at $5.5\sigma$.
2. **Black Hole Ringdown, Echoes & Numerical Relativity:**
   - Test the binary film stack against loud O4/O5 mergers (such as GW250114), extract horizon-going merger energy (`N2`) from SXS numerical-relativity simulations, and derive Kerr spin-phase wave boundary conditions (`N12`).
3. **Fundamental Physics & Open Quantum Systems:**
   - Attack physical spectral normalization and UV convergence (`PSD-3`/`PSD-8`), derive floor-mode friction $\gamma = 13.16\,H_{\gamma,\times}$ (`CL-ε`), construct a single covariant S/I parent action fixing $\mathcal C_2$, $\mu_0$, and $\delta M_{YY,0}^2$, or test Jewel statistics in superfluid $^4\mathrm{He}$ (He II).

---

## 4. Priority Open Scientific Gates

| Priority Gate | Physical Question | The Exact Missing Input | Disciplines Needed |
|---|---|---|---|
| **`PSD-3` / `PSD-8`** *(Primary next target)* | Can a physical microscopic spectrum derive $\epsilon_I = T_{\mathrm{NE}}$ to $<0.33\%$ and converge in the UV? | A declared microscopic response $\chi_I''(\omega,q)$, operator dictionary, physical measure, and state avoiding the Lorentzian $1/|\omega|$ UV divergence of $S_{\mathrm{sym}}$ | Quantum open systems, QFT in curved spacetime, statistical physics |
| **`N1` ($y_0$ lower bound)** | Can `CS-ECHO` and `CS-LIGHT` graduate from `H2` to true `H3` falsifiers? | A first-principles derivation or lower bound on the outermost film strength $y_0$ | Black hole thermodynamics, quantum gravity, membrane paradigm |
| **`CL-ε` (Floor friction $\gamma$)** | Why do data prefer $K = 1.396 \pm 0.007$ ($\gamma = 13.16\,H_{\gamma,\times}$), $4.39\times$ bath-only friction? | A non-fitted physical mechanism for floor-mode damping at the one-bit crossing | Cosmology, dissipative quantum dynamics |
| **`N2`, `N11`, `N12` (Horizon observables)** | What are the exact amplitudes, Kerr phases, and X-ray geometries of horizon echoes and returned light? | Horizon-going merger wave energy from NR (`N2`), Kerr wave film BC & spin phase (`N12`), and spinning X-ray corona geometry (`N11`) | Numerical relativity (SXS), GW data analysis, X-ray astrophysics |
| **Covariant S/I Parent Action & `WEB-039`** | What single covariant action fixes $\mathcal C_2$, $\mu_0$, $\delta M_{YY,0}^2$, and internal mode exchange? | A single conserved S/I parent action resolving the clock-identification obstruction (`HOR-055`), closing $\mu_0$ & $\delta M_{YY,0}^2$, and testing the `WEB-039` quartic pair interaction | Effective field theory, scalar-tensor / DHOST gravity |
| **Baryon Projector & $\delta_\phi^{(2)}$** | Is there a physical matter-sector projector behind $\Omega_b/\Omega_m$, and what is its second-order orbit shift? | Physical $m=\pm 2$ normalization and causal second metric-stress vertex $\Gamma_H^{+-}$ (`HOR-047`) before re-testing against ACT/Planck/DESI/FRB | Mathematical relativity, cosmology, Bayesian chain analysis |
| **Halt vs. Bounce & `N3`** | What happens inside a collapsing star past horizon formation, and what microscopic states give $1/4$? | An interior bulk constitutive EOS $g:\epsilon_I \mapsto (p_{r,I}, p_{t,I})$ and microscopic horizon state counting | General relativity, compact objects, quantum information |
| **SPT-3G Release Gate** | Can high-$L$ CMB lensing residuals be confronted cleanly once v3.1.0 is released? | Official SPT-3G v3.1.0 likelihood release plus full IHD perturbation $P_\Phi(k,z)$ | CMB lensing, Boltzmann solvers (CAMB / CLASS) |

---

## Where to Start Today

- **Latest integrated revision:** [Revision 17.3](../framework/cosmology/rev17/IHD_Revision_17.3.pdf) and [IHD-CAL-016 (Band Migration)](../framework/calibration/IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf)
- **Empirical confrontation & posters:** [Calibration Series](../framework/calibration/README.md) · [Figure Galleries](../figures/README.md) · [Known Issues](../KNOWN_ISSUES.md)
- **Compute with IHD:** [`ihd-cosmo`](https://github.com/johnkylegregory-001ax/ihd-cosmo), a Python package, command line and local workbench
- **Galaxy rotation:** [The Vera Rubin Problem, working papers](../framework/vera-rubin/README.md)
- **Collaboration, Stewardship & Data Infrastructure:** [Collaboration & Database Guide](COLLABORATION_AND_DATABASE_GUIDE.md) · [Contributing Guidelines](../CONTRIBUTING.md)
- **Citation & Licences:** [CITATION.cff](../CITATION.cff) · Code: [MIT](../LICENSE) · Docs & Figures: [CC BY 4.0](../LICENSE-docs)

The universe still holds deep mysteries—from the microscopic origin of horizon entropy and the cosmic energy floor to the true nature of the dark sector and the local expansion rate. We are building IHD in the open because questions this big belong to the whole scientific community. **Pull up a chair, clone the repo, challenge the equations, and let's explore together.**
