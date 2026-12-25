# IHD-WEB-007 — Spectral channel audit for clustered response

10 December 2026 · Information Horizon Dynamics · Conditional theoretical investigation

**Result.** A quadratic system has a slow occupied-density channel at difference frequencies, distinct from its fast pair/stiffness response. However, the native IHD inverse spectrum, interpreted as a conserved occupation gas on a frozen background, fails the cold-compression test: at its minimum the mean pressure is zero but the compression derivative is 2/9. More generally, any positive fixed occupation mixture with zero mean pressure has a derivative between 1/9 and 2/9. A gapped local parent can admit cold occupations, but SPR-003 is already known not to reproduce the full IHD operator. None of these statements establishes a physical IHD current, the missing gravitational amplitude, or an observational fit.

## 1. Which spectrum is being investigated?

The IHD source remains the physical information-energy trace,

$$\epsilon_I=\operatorname{Tr}(\widehat E_A\widehat N_I),\qquad
\widehat E_A=E_*\sqrt{\widehat A}.$$

Rev9.1 gives, on flat FLRW,

$$A_q=\left(\frac{\hbar c q}{aE_*}\right)^2+
\left(\frac{aH}{cq}\right)^2.$$

Here q is the comoving accessibility label in that construction. Identifying it with physical spatial transport is an additional assumption. The frequency interpretation also assumes the indicated quadratic kernel is the action Hessian. Positivity of this spectrum does not establish a transported occupation charge or its stress tensor. A detector PSD is a representation, not an independently normalized source.

For the diagnostic below, use c=hbar=1, p=q/a, freeze H and E*, and write

$$\omega_p^2=p^2+\frac{M^4}{p^2},\qquad M^4=E_*^2H^2.$$

M has inverse-length/frequency units in this convention. It is a scale introduced to express the existing spectrum, not a new fitted mass. K below denotes the external density-perturbation wavenumber and must not be confused with the carrier p.

## 2. The slow channel is occupation redistribution

For a stationary quadratic normal-mode Hamiltonian,

$$H_0=\sum_p\hbar\omega_p(a_p^\dagger a_p+1/2),$$

a homogeneous quadratic stiffness operator contains pair terms oscillating at 2 omega. That is the sector probed by the earlier homogeneous memory kernel. By contrast, the number-density Fourier bilinear

$$n_K=\sum_p a_p^\dagger a_{p+K}$$

contains frequency differences,

$$\Delta\omega=\omega_{p+K}-\omega_p
=\mathbf v_g\cdot\mathbf K+O(K^2).$$

Thus fast individual oscillators can support a much slower modulation of their occupied density. A finite-K quadratic stress operator generally contains both sum- and difference-frequency contributions; classifying the entire quadratic response as fast would miss the second part.

An explicit normalization check uses two modes. Set O=a1†a2 and B=O+O†. For a diagonal state with occupations f1,f2 and a perturbation H'=−J(t)B, linear response is

$$\delta\langle B(t)\rangle=\int dt'\,R_{BB}(t-t')J(t'),$$
$$R_{BB}(t)=\frac{i}{\hbar}\Theta(t)\langle[B(t),B(0)]\rangle
=\frac{2(f_1-f_2)}{\hbar}\Theta(t)\sin[(\omega_2-\omega_1)t].$$

This follows directly from [O,O†]=N1−N2. It is verified by finite Fock-space matrices, with states below the truncation boundary. B is dimensionless; J has energy units; the time-domain kernel has inverse-action units. Energy-density response requires additional energy/stress vertices and physical-volume factors.

The number-density bilinear annihilates the vacuum, so its vacuum response vanishes. Vacuum pair response cannot simply be relabeled an occupied cold density. At K=0 the total free occupation number is conserved; this alone does not establish a local physical IHD current. On an evolving background even mode occupation conservation requires an adiabatic/state argument. A collisionless populated channel also has a velocity and anisotropic-stress hierarchy, not automatically a barotropic perfect-fluid description.

## 3. Test the native inverse spectrum under compression

Assume positive occupation weights, fixed fractions in comoving momentum cells, isotropic compression, and fixed M. Physical number density is n, and carrier momenta scale as p proportional to n^(1/3). The energy density is

$$\mathcal E(n)=n\langle\hbar\omega[p(n)]\rangle.$$

The brackets average over the fixed occupation fractions. The WEB-006 barotropic test then gives

$$P=n\mathcal E'-\mathcal E=\frac n3\langle\hbar p\omega'\rangle,$$
$$w=\frac{\langle p\omega'\rangle}{3\langle\omega\rangle},\qquad
q_{\rm comp}\equiv\frac{dP}{d\mathcal E}
=\frac{\langle p^2\omega''+4p\omega'\rangle}
{3\langle3\omega+p\omega'\rangle}.$$

q_comp equals c_s²/c² only if the assumed barotropic closure is valid. Otherwise it is a specified isotropic compression derivative, not a complete kinetic dispersion relation.

Let x=p/M and s=d ln omega/d ln p=(x^4−1)/(x^4+1). Define energy-weighted moments m1=<s>_E and m2=<s²>_E. Since ds/d ln p=2(1−s²),

$$\boxed{w=\frac{m_1}{3},\qquad
q_{\rm comp}=\frac{2-m_2+3m_1}{3(3+m_1)}.}$$

At zero mean pressure m1=0 and 0<=m2<=1, so

$$\boxed{\frac19\le q_{\rm comp}\le\frac29\quad(P=0).}$$

The lower bound is approached by energy-weighted mixtures near the extreme slopes. Finite carrier support generally makes it strict. At the spectral minimum x=1, the group velocity and pressure vanish, but m2=0 and q_comp=2/9. Compression moves the occupied modes away from the minimum; its curvature creates a restoring stress. Small group velocity is therefore insufficient for a cold compressible medium.

For a single isotropic shell,

$$q_{\rm comp}(x)=\frac{2x^8+3x^4-1}{3(x^4+1)(2x^4+1)}.$$

It tends to −1/3 in the infrared and +1/3 in the ultraviolet. The zero of this derivative occurs at x=[(sqrt(17)−3)/4]^(1/4), where w is approximately −0.187, not zero. The negative derivative signals instability of the assumed barotropic closure, not an instability proved for the original internal accessibility operator.

As a scale comparison only, WEB-005's conditional constant-sound-speed benchmark was q*=4.82865149e−7 at external k=0.1 Mpc−1. Even 1/9 is about 230,000 times that value. This is not a new observational bound or a new lensing integration: the present energy law also changes the background and generally the stress closure. It does show that the frozen conserved-gas interpretation cannot inherit the previous cold-fluid success.

Holding physical p fixed while increasing n would instead make this test energy linear in n. That requires a different transport/compression law; it cannot be assumed without identifying the momentum exchange and its stress.

## 4. The local-parent control case

SPR-003 supplied a stable canonical two-field diagnostic with

$$D(p)=\begin{pmatrix}p^2+2&g\\g&0.25p^2+2\end{pmatrix},
\qquad g=\sqrt{0.75(1.3034)}=0.9887112824.$$

Its eigenvalues are omega_±². At small p,

$$\omega_\pm^2=m_\pm^2+v_{\rm eff}^2p^2+O(p^4),\quad
m_\pm^2=2\pm g,\quad v_{\rm eff}^2=0.625.$$

For occupied low-momentum shells,

$$w\simeq\frac{v_{\rm eff}^2p^2}{3m_\pm^2},\qquad
q_{\rm comp}\simeq\frac{5v_{\rm eff}^2p^2}{9m_\pm^2}.$$

Both can be small. This is a useful control demonstrating that the compression test distinguishes a genuinely cold kinematic limit from a zero-slope minimum. The code evaluates the exact eigenvalue derivatives, not just the series. It also reports the carrier momentum giving q* in the arbitrary SPR-003 units; these values are not physical cosmological mass constraints. In expansion, conserved comoving carriers have larger p at earlier times, so a present-day test is insufficient.

SPR-003 proved this canonical two-field model cannot exactly reproduce p²+M⁴/p² over an open interval, and its finite-transfer curvature vertex differs. It is therefore a candidate mechanism to compare against, not an established IHD spectral channel. For real fields, free normal-mode occupation conservation is not by itself a local exact U(1) symmetry; interactions and expansion can change it.

## 5. Why canonical energy is not yet the gravitational source

The existing lapse-varied homogeneous IHD diagnostic has

$$F=u+\frac{e_0^2H^2+rH^4}{u},\quad u=(\kappa/a)^2,$$
$$\rho=\frac1{2V}\sum[Z+(F-HF_H)X],\qquad
P=\frac1{6V}\sum[-aF_aX+D(F_HX)].$$

Here X=<Q²>, Z=<P_Q²>, V=V_c a³, and D is proper-time differentiation. The symbol r in this paragraph is the running-prescription coefficient, not the spectral logarithmic slope s. These are the previously derived metric source expressions; they are not obtained by treating omega as a geometry-independent particle energy.

For one instantaneous diagonal mode with Z=FX,

$$\frac{\rho}{\epsilon_{\rm canonical}}
=1-\frac{HF_H}{2F}
=\frac{u^2-rH^4}{u^2+e_0^2H^2+rH^4}.$$

At the illustrative minimum with H=1, e0²=0.7, r=4, this ratio is 0.0744681. The instantaneous state assumption does not imply that the state remains diagonal or stationary in expansion. This example demonstrates why multiplying an occupation count by hbar omega is not sufficient to infer its gravitational density.

The native internal energy-transport equation in Rev9.1 conserves an energy-weighted trace under its stated boundary conditions. It is not the same assertion as conservation of the physical-space number density assumed in section 3. The previous canonical trial state also failed the stationary-floor test. Neither failure is erased by the existence of a slow density bilinear.

## 6. The next physical calculation is now specified

The quantity needed is the finite-K retarded **metric stress response**, including density, momentum, pressure, anisotropic stress, and contact terms. A conditional occupation contribution has the schematic operator form

$$\delta\widehat\epsilon_K\supset
\sum_{p,s,s'}\Gamma^{00}_{ss'}(p,K)
a^\dagger_{s,p-K/2}a_{s',p+K/2}.$$

The corresponding slow response depends on occupied-state differences and difference-frequency denominators. The vertices Gamma must follow from the physical metric variation; they cannot be chosen solely to recover a desired mass fraction. Pair terms, state evolution, and contact terms must also be retained where relevant. Stress conservation constrains this matrix of responses.

Three inputs remain unresolved by the inspected files: a physical spatial transport law for N_I; its state and normalization; and a spatial metric completion fixing the finite-K vertices. Once supplied, compute the source compression along that actual transport law, test the full conservation identities, and evolve the density and shear with the growth/lensing system. This remains a large-scale response task; no particular microscopic origin is assumed.

The previous required Omega_C=0.259229507336 is a matching target, not a prediction of the spectral audit. The occupied source must be normalized independently and distinguished from the retained stationary information floor to avoid double counting.

## 7. Reproduction and provenance

Run `python spectral_audit.py` with numpy, scipy, sympy, and matplotlib. It produces three standalone plots and results.json. The notebook contains the same runnable analysis and its recorded results. **18 checks pass.** Verification includes symbolic compression identities, an independent finite-difference energy derivative (absolute discrepancy 1.94e-11), 5,000 positive zero-pressure mixtures, exact low-occupation Fock-space commutators (density-kernel discrepancy 3.17e-13), both local-parent low-momentum expansions, and the metric/canonical source distinction. These are mathematical and implementation checks, not empirical validation.

The supporting source excerpts are retained in source_excerpts.json; they are partial reads, not complete source documents. No frozen calibration or existing report was changed.

- [IHD Rev9.1 theoretical derivation addendum](https://chatgpt.com/library?file_id=libfile_74bb7f46b7788191abdad40a84532b9d&account_id=personal), inspected pp. 4–9: accessibility spectrum, conditional Hessian interpretation, information-energy transport.
- [IHD Rev15.4](https://chatgpt.com/library?file_id=libfile_5989e8cde1d88191969e85c635a61cf5&account_id=personal), inspected pp. 3–5: primitive trace and background normalization.
- [IHD Observable Registry, v11](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), inspected lines 595–756: memory, metric stress, stationary-floor failure, spatial completion status.
- [IHD-SPR-003](https://chatgpt.com/library?file_id=libfile_ba04f4fa3f288191ac6c6bcfe9b847df&account_id=personal), inspected lines 1–100: exact local-parent action and obstruction.
- [IHD-WEB-006](https://chatgpt.com/library?file_id=libfile_ec9559155a9c8191a4f70e8e6e9ceb73&account_id=personal): conditional occupation-fluid action, trace derivatives, and unresolved physical current.
- Ballesteros and Bellazzini, [Effective perfect fluids in cosmology](https://arxiv.org/abs/1210.1561), JCAP 04 (2013) 001: established fluid effective-action framework, not evidence for the IHD identification.
- Vorberger et al., [Green's Function Perspective on the Nonlinear Density Response of Quantum Many-Body Systems](https://pmc.ncbi.nlm.nih.gov/articles/PMC12103367/), J. Stat. Phys. 192, 75 (2025): established many-body density-response framework. The two-mode commutator here is independently derived and checked.
