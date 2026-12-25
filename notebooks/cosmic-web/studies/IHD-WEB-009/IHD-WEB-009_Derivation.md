# IHD-WEB-009 — Testing a vacuum/Higgs origin of the clustered response

10 December 2026 · Information Horizon Dynamics

**Result:** the free massive-scalar vacuum channel, evaluated at the Higgs mass, does not provide the required slow clustered component. Its pair spectrum is gapped and its subtracted long-wavelength response is analytic. An actual population of Higgs excitations is a different hypothesis and is short-lived. A massless conformal spectral limit is also reproduced, but a projected pole cannot be inserted directly as a cold density response. This finite calculation does not exclude every quantum-vacuum mechanism or evaluate the full Standard Model in cosmology.

## 1. Test and assumptions

The working hypothesis is that an induced quantum-field stress could supply the additional clustered source required in WEB-005/008. We test a calculable baseline: one real scalar of mass m in the Minkowski vacuum, at one loop. The local weak-curvature approximation is appropriate for testing the enormous gap between Higgs and galactic scales, but it does not supply a cosmological state or boundary conditions. The curvature coupling xi is unspecified; xi=0 and xi=1/6 are controls, not measured Higgs couplings to curvature.

The actual object needed is the causal metric stress response, including its local terms. Schematically,

$$\delta\langle T_{\mu\nu}\rangle_{\rm ren}
=\Pi^R_{\mu\nu}{}^{\alpha\beta}*\delta g_{\alpha\beta}
+\text{local metric terms}+\text{state variation}.$$

An overall vertex convention is absorbed into Pi here. The correlator alone is insufficient: the metric contact terms and total conservation identities must be included. A bare zero-point energy integral is not a prediction of extra halo mass, and shifts already absorbed into measured particle masses or gravitational couplings must not be counted twice.

## 2. The massive vacuum spectral test

For a free scalar, a quadratic stress operator acting on the vacuum creates a pair, with minimum energy at external spatial momentum k:

$$\omega_{\min}(k)=2\sqrt{m^2+k^2/4},\qquad
s\equiv\omega^2-k^2\ge4m^2,$$

in hbar=c=1 units. Difference-frequency terms require populated modes; the vacuum has no such occupation contribution. An elementary independently checked loop control is

$$F_{\phi^2}(z)=-\int_0^1dx\,\ln[1-zx(1-x)-i0]
=\frac z6+\frac{z^2}{60}+\frac{z^3}{420}+\cdots,$$

where z=s/m² and the imaginary prescription shown is for positive frequency. This is a once-subtracted scalar composite loop, not the full stress tensor. It illustrates the analytic low-frequency response and pair threshold. Direct parameter integration agrees with its dispersion representation.

For the stress calculation we implement the published free-scalar spectral functions from Anderson, Molina-París and Mottola [1], Appendix B, Eq. B37, using their projector normalization:

$$\rho_S(s)=\frac{\Theta(s-4m^2)}{24\pi^2}
\sqrt{1-\frac{4m^2}{s}}
\left[m^2+\frac{(1-6\xi)s}{2}\right]^2,$$
$$\rho_T(s)=\frac{\Theta(s-4m^2)}{60\pi^2}
\sqrt{1-\frac{4m^2}{s}}\left(\frac s4-m^2\right)^2.$$

Both vanish below threshold. These standard QFT expressions are not new IHD results. Positivity, threshold support, and the conformal limit are checked in the code. The plotted threshold factors remove the overall and polynomial normalization; they are not mass-density estimates.

The conclusion is limited to this free massive channel. The full interacting Standard Model contains lighter and massless fields, decay continua, mixing and additional vertices. It does not have a universal 2m_H gap. Those contributions require separate calculations; the present test cannot rule them out collectively.

## 3. Reproduce the conformal spectral limit without losing a prefactor

Mottola's November 9, 2026 paper [2], Eqs. 8.9 and 9.1–9.6, analyzes a useful conformal spectral measure. The text following Eq. 9.6 explicitly distinguishes its projected pole from the full four-dimensional two-point response; the anomaly pole appears explicitly at three-point order. We retain that distinction.

At xi=1/6, define

$$\sigma_m(s)=\frac{\rho_S(s)}{s^3}
=\frac{m^4}{24\pi^2s^3}\sqrt{1-\frac{4m^2}{s}}\Theta(s-4m^2),$$
$$C=\int_0^\infty\sigma_m(s)ds=\frac1{1440\pi^2}.$$

Our reproduction uses s=4m²/(1-v²), giving the normalized measure

$$\frac{\sigma_m(s)ds}{C}=\frac{15}{2}v^2(1-v^2)dv\equiv w(v)dv,$$

whose integral over 0<=v<=1 is exactly one. For spacelike squared momentum Q², write kappa=Q²/m². Then

$$\mathcal F(Q^2)=Q^2\int_0^\infty\frac{\sigma_m(s)}{Q^2+s}ds,$$
$$\boxed{\frac{\mathcal F}{C}=\int_0^1dv\,w(v)
\frac{\kappa(1-v^2)}{4+\kappa(1-v^2)}.}$$

The integral yields two different limits:

$$\mathcal F/C=\kappa/7+O(\kappa^2)\quad(\kappa\ll1),\qquad
\mathcal F/C\to1\quad(\kappa\to\infty).$$

The projected kernel K=F/Q² therefore tends to C/(7m²) when Q→0 at fixed nonzero m. It has no infrared pole in that limit. Taking m→0 first at fixed Q instead gives K→C/Q², while F→C. The momentum prefactor matters: these are different response objects. Neither C nor the projected pole residue is a cosmological density fraction.

As an independent check of the distributional limit, integrate sigma/C against exp(−s/Q²). At m/Q=1, 0.1, 0.01, 0.001, the values are 0.003285, 0.910721, 0.999002, 0.999990. They approach the test function's value at s=0. A second parameter integral independently reproduces the form factor.

This supplies a verified mathematical control for a possible future anomaly calculation. It does not establish a dust sound speed, a conserved occupation current, or a large lensing source. A scalar massless pole by itself is not proof of a cold fluid.

## 4. Restore Higgs units

Use m_H c²=125 GeV and the Standard Model predicted width Gamma_H=4.1 MeV from the PDG review [3]. The width is a prediction for a real excitation, not a lifetime assigned to virtual particles. Our conversions give

$$\lambda_H=\frac{\hbar c}{m_Hc^2}=1.5786\times10^{-18}\,\mathrm m,$$
$$\tau_H=\frac{\hbar}{\Gamma_H}=1.6054\times10^{-22}\,\mathrm s.$$

The first is the direct massive-exchange range. A short exchange range does not prevent an independently stable population of massive particles from clustering gravitationally. The lifetime test is the separate obstacle to identifying such a population with ordinary Higgs bosons.

For an inverse spatial length L, define the momentum energy Q_E=hbar c/L; this convention does not include a 2pi wavelength factor.

| L | Q_E | (Q_E / m_H c²)² |
|---|---:|---:|
| 1 kpc | 6.395e-27 eV | 2.617e-75 |
| 10 kpc | 6.395e-28 eV | 2.617e-77 |
| 100 kpc | 6.395e-29 eV | 2.617e-79 |
| 1 Mpc | 6.395e-30 eV | 2.617e-81 |

At 10 kpc the conformal control has F/C approximately 3.739e-78. This is a subtracted form-factor ratio, **not** a computed missing-mass fraction or a model-independent bound on gravity. Renormalized local curvature coefficients, the full tensor structure, and the metric equations still determine the physical response. Arbitrarily large additional curvature couplings are not constrained by this calculation.

As a separate real-particle hypothesis, maintaining Higgs excitations at the WEB-005 target density would require enormous replenishment. Using the retained lab-critical-density convention gives rho_C=2.237e-27 kg/m³ and epsilon_C=2.010e-10 J/m³. The estimated injection rate epsilon_C/tau_H is 1.252e12 W/m³. This is an inverse energy-budget estimate for actual unstable Higgs particles, not a vacuum-fluctuation energy loss and not an observed luminosity. No such pumping mechanism is proposed here.

## 5. Decision for the IHD target

The baseline gives no slow massive-vacuum occupation mode and no persistent ordinary-Higgs population. It therefore fails the specific route tested. It does not supply the source B_C D_target derived in WEB-008.

The viable next question is narrower: can a specified collective, non-equilibrium, or curvature-dependent state produce a low-frequency **conserved metric stress response** with independently normalized density, momentum and initial amplitude? If an anomaly sector is selected, its full effective action, contact terms, state and higher metric variations must be carried into the cosmological equations. The massless projected integral cannot be substituted directly for that derivation. State, transport, counterterms and curvature couplings cannot be chosen merely to reproduce the target fraction.

**19 checks pass**, covering spectral support and positivity, sum-rule normalization, two independent form-factor quadratures, low- and high-momentum limits, a distributional check, elementary loop coefficients, and physical unit conversions. These verify equations and implementation. No full Standard Model computation, IHD source closure, cosmological growth/lensing integration, or observational likelihood is claimed.

## Reproduction and references

Run `python vacuum_response.py` with numpy, scipy, sympy and matplotlib. The notebook contains the same runnable code, results, and two standalone plots. Previously completed IHD files and frozen calibration are unchanged.

[1] P. R. Anderson, C. Molina-París, E. Mottola, *Linear Response, Validity of Semi-Classical Gravity, and the Stability of Flat Space*, Phys. Rev. D 67, 024026 (2003), [arXiv:gr-qc/0209075](https://arxiv.org/pdf/gr-qc/0209075). Appendix B, B37–B45 supplies the spectral normalization and subtracted response conventions.

[2] E. Mottola, *Gravitational vacuum polarization: Decoupling and the conformal anomaly*, Phys. Rev. D 114, 105010 (2026), published November 9, 2026, [journal PDF](https://journals.aps.org/prd/pdf/10.1103/zfr1-2dwf). Inspected Sections VIII–IX, especially 9.6 and the following paragraph; the formulas above are reproduced with explicit attribution, not claimed as IHD discoveries.

[3] Particle Data Group, *Status of Higgs Boson Physics*, 2025 update, [review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-higgs-boson.pdf), Sections 11.2 and 11.3.8. Approximate 125 GeV mass and predicted 4.1 MeV width are used for scale estimates.

[4] [IHD-WEB-007](https://chatgpt.com/library?file_id=libfile_c0904de55008819195835f92fc11b1df&account_id=personal) and [IHD-WEB-008](https://chatgpt.com/library?file_id=libfile_d5c8256391848191807e15ef53731c2a&account_id=personal): prior compression, initial-state and required-source tests. No inferred amplitude is promoted to an independent prediction.
