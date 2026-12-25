# Information-Horizon Dynamics (IHD) — Revision 17.2

**Date:** 19 December 2026  
**Scope:** Kerr-Weyl curvature, complex Horizon-Spacetime Transform, matched curvature response, horizon-regular source dynamics, coefficient closure, closed IHD background information fraction, Information-Geometry Balance stability, and the baryon projection candidate.

## Revision 17.2 principal results

1. **Vacuum Kerr Weyl-root realization**
   - `n_H = a/r_+` in Kerr geometrized variables.
   - `Psi_2^H = -(M/r_+^3)(1 - i n_H cos(theta))^-3`.
   - The branch-continuous cube root satisfies `Im Z_W / Re Z_W = n_H cos(theta)`; at a pole it realizes the Horizon Unitary coefficient exactly.

2. **Complex Horizon-Spacetime Transform**
   - `C_H = Delta exp(i theta_H)`, `theta_H = arctan n_H`.
   - Bare Kerr lies on the **Kappa Transform Lock** `Delta = 1/sqrt(1+n_H^2)`.

3. **Matched Weyl ratio**
   - `R_W = (lambda_W^IHD/lambda_W^GR)^(1/3)`.
   - First order: `delta Delta = Re epsilon_W / 3`, `delta theta_H = Im epsilon_W / 3`.
   - The real matched Weyl response changes the Hamiltonian mode splitting; the imaginary part rotates the Horizon Unitary basis.

4. **Horizon source and numerical correction**
   - The first matched source is quadrupolar, `ell=2`, with spin-lowering factor `2 sqrt(6)`.
   - HOR-020 corrects the static Kinnersley horizon branch to `R_-2 ~ Delta_K^2` and supersedes HOR-019 as the physical horizon-amplitude calculation.

5. **Rotating response and causal memory**
   - The raw Kerr `m=±2` transfer is complex, but the common propagation phase cancels in a matched IHD/GR ratio.
   - The inherited retarded memory kernel is `B^R = D - sum c_j/[nu_j^2-(omega+i0)^2]`, with conserved feedback `B_eff^R = B^R/[1+B^R/(6M^2)]`.
   - The horizon overlap `alpha_2m^H` is a source functional, not a new constant.

6. **Horizon stress and radial Hamiltonian**
   - The retained local action produces finite stress profiles in an ingoing horizon frame.
   - The coupled radial Hamiltonian reproduces the old flat/WKB quartic dispersion exactly.
   - Local principal-gradient matrix: `diag(K_Q c_Q^2, T_0)`; metric-mediated mixing remains a nonlocal inverse-Laplacian operator.

7. **Coefficient closure**
   - `v_S`, `r_S`, `K_Q`, `c_Q^2`, `m_Q^2`, `epsilon_I`, `Q_H`, `A`, and `C` are recovered or defined from prior IHD structure.
   - Only `mu_0` and `delta M_YY,0^2` remain genuinely residual local coefficients.

8. **IHD Information-Fraction Closure**
   - `E^2 = alpha_I (1-Delta^2)/Delta^2`.
   - `Omega_I(Delta) = [Delta^2/(1-Delta^2)] F_I(Delta)`.
   - Exact complement: `1-Omega_I = Omega_m + Omega_r`.
   - Frozen branch: `w_I,0^eff ≈ -0.99783`; future fixed point `Omega_I -> 1`.

9. **Information-Geometry Balance (IGB)**
   - `A=C <=> Delta=1/sqrt(2) <=> kappa_I=1 <=> epsilon_I=Q_H`.
   - The finite-k ADM constraint sector stays regular there.
   - In the healthy canonical two-mode branch, `omega_+^2 omega_-^2` becomes negative generically, making IGB a physical perturbative branch boundary unless the gyroscopic residue cancels.

10. **Baryon Projection Candidate**
    - Candidate law: `Omega_b/Omega_m ?= 1/(2*pi)`.
    - Frozen IHD matter fraction gives `Omega_b^cand = 0.04894196844` and `omega_b^cand = 0.02248320268`.
    - Pressureless remainder: `Omega_R^cand = 0.2585694886`, with `Omega_R/Omega_b = 2*pi - 1`.
    - This is **not yet a theorem**. A physical matter-sector projector/symmetry measure yielding `1/(2*pi)` must be derived independently of the observed baryon fraction.

## Scientific-status guardrails

- Background agreement on the frozen branch is a structural closure, not automatically a blind prediction; the Rev. 15 de-ancestry rules remain binding.
- The `1/(2*pi)` already appearing in PSD integrals is a Fourier normalization and is not by itself the baryon projector.
- The pressureless remainder is not assigned dark-matter microphysics in Rev. 17.2.
- HOR-020, not HOR-019, is the physical static-horizon numerical reference.

## Open items after Rev. 17.2

- Derive/falsify the physical matter-sector `1/(2*pi)` projector.
- Close `mu_0` and `delta M_YY,0^2`.
- Compute the physical memory spectrum and `alpha_2,±2^H`.
- Test the exceptional IGB cancellation and higher-order interactions through the IGB surface.
- Re-run the background closure in a fully de-ancestried branch before calling the abundance results blind predictions.
- Continue Roman/Euclid growth, lensing, Weyl and image-level falsification tests.