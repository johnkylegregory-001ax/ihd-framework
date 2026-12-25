# IHD-WEB-021 — Restore expansion and decoherence before shear

11 December 2026 · Continuation of WEB-020 · Scalar extension paused

**Decision:** restore the established expansion-dependent IHD equations before extending the scalar or shear calculation. WEB-020 deliberately froze H, the mode spectrum and the normalization. Its susceptibility and late-time limits remain diagnostic results; they are not the current cosmological background. The earlier framework already contains H-dependent spectral inertia and a separate decoherence-fraction channel. This note reconnects those pieces without claiming a new physical closure.

## 1. Restore the existing Hubble function and its calibration labels

The current observable registry, section 4, records the bridge-normalized background:

\[
\mathcal E^2=M+R+\alpha_I F_I(\Delta),\quad
M=\Omega_{m0}e^{-3N},\quad R=\Omega_{r0}e^{-4N},\quad
N=\ln a,\quad \mathcal E=H/H_0,
\]
\[
F_I(\Delta)=1-\frac{\operatorname{artanh}\Delta+\Delta}{L_{\log}},\qquad
\Delta^2=\frac{\alpha_I}{\alpha_I+\mathcal E^2}.
\]

Present-day normalization is imposed once:

\[
\alpha_I F_I\!\left(\sqrt{\frac{\alpha_I}{1+\alpha_I}}\right)
=1-\Omega_{m0}-\Omega_{r0}.
\]

The following are distinct calibration records, not alternative measurements generated in this study:

| Record | H0 [km s−1 Mpc−1] | Ωm0 | Treatment here |
|---|---:|---:|---|
| Frozen Redshift SOP | 67.777941 | 0.307511457 | Preserved; not recalibrated |
| Active theory branch carried through the inspected revisions | 67.8134755 | 0.307546469 | Used to reproduce the registered background |
| WEB-020 H=1 | Diagnostic units | Not a fitted cosmology | Not substituted for either record |

For the active branch Ωr0=0.00009 and Llog=73.9474. Solving the normalization gives αI=0.7057919950887683, reproducing the recorded value. This is normalization within the existing branch, not a new fit.

Differentiating the implicit background yields

\[
\boxed{\epsilon_H\equiv-\frac{H'}H
=\frac{3M+4R}{2\mathcal E^2-\alpha_I\Delta(2-\Delta^2)/L_{\log}}.}
\]

The numerical checks reproduce:

| z | H(z) [km s−1 Mpc−1] | εH | Δ |
|---:|---:|---:|---:|
| 0 | 67.8134755 | 0.463757885 | 0.643243384 |
| 0.5 | 89.2808716 | 0.901045507 | 0.537923267 |
| 1 | 120.5319767 | 1.170490847 | 0.427332508 |
| 2 | 203.5717950 | 1.384172158 | 0.269502563 |

Revision 15.5 also restores the rate-ratio interpretation r=Hε/H0, with Hε=√(8πGεI/3c²) and αI=r² on the stated ζI=1 branch. Hε is a floor-energy scale expressed as a rate; H(z) is the evolving expansion rate. The historical H0-valued closure was explicitly marked calibration-dependent/circular in that revision, so this recovery does not constitute independent resolution of the observational Hubble tension.

## 2. Restore the expansion-dependent inertia before introducing new damping

Revision 10.1 gives, for stationary floor εI,

\[
Z_\Phi(N)=\frac{\epsilon_I\hbar M_Z(N)}{2H(N)E_*(N)},\qquad
\chi_M=(\ln M_Z)',\quad \chi_*=(\ln E_*)'.
\]

Consequently

\[
(\ln Z_\Phi)'=\epsilon_H-\chi_*+\chi_M.
\]

The inherited mismatch equation is

\[
\ddot\Phi+\left(3H+\frac{\dot Z_\Phi}{Z_\Phi}\right)\dot\Phi
+\frac{\epsilon_I}{Z_\Phi}\sinh\Phi=0.
\]

Since d/dt=H d/dN and ddot Φ=H²(Φ″−εH Φ′), it becomes

\[
\boxed{\Phi''+(3-\chi_*+\chi_M)\Phi'
+\frac{2E_*}{\hbar H M_Z}\sinh\Phi=0.}
\]

The explicit εH terms cancel in the first-derivative coefficient. **This does not eliminate expansion:** H remains in the frequency coefficient, clock conversion, spectral evolution and, potentially, E*. The cancellation follows from the particular ZΦ∝MZ/(HE*) law. For a nonstationary εI, an additional (ln εI)′ enters the first-derivative coefficient.

In proper time, the full mismatch friction coefficient is ΓΦ/H=3+εH−χ*+χM. The old 3H/2 amplitude half-rate is only a constant-inertia local diagnostic. It must not be installed as the full global damping law.

Keep the bare/dressed energy prescription explicit. If the selected E* is constant bare E*0, χ*=0. If it is the dressed E*eff=√(E*0²+4ℏ²H²), then χ*=−εH(1−Δ²) on the homogeneous branch. This note does not silently exchange these prescriptions.

Here Φ is the internal mismatch coordinate of Revision 10.1, not automatically a Newtonian metric potential or the covariance variable of WEB-020. Restoring this known equation does not identify those variables with each other.

## 3. Restore the decoherence-fraction channel on the same clock

The saved Rev. 7 and IHD-DEC-002 definitions are

\[
D_\gamma(N,N_i)=\int_{N_i}^N\gamma_I(\widetilde N)d\widetilde N,\qquad
C_\gamma=e^{-D_\gamma},\qquad
F_C=fC_\gamma,\quad f_1=f(1-C_\gamma),\quad g=1-f.
\]

Thus FC+f1+g=1. The dimensionless γI is a logarithmic coherence-loss rate per e-fold. Its proper-time counterpart is Γdec=HγI, with units s−1 when H is in s−1. The fraction lost from the accessible sector over an interval is 1−Cγ; the fraction of the full partition is f1. Neither is numerically identical to γI.

For constant bare E*0 and constant Llog, exact homogeneous FLRW gives

\[
\Delta'=\Delta(1-\Delta^2)\epsilon_H,\qquad
f=\frac{\operatorname{artanh}\Delta}{L_{\log}},\qquad
f'=\frac{\Delta\epsilon_H}{L_{\log}}.
\]

The product rule then supplies the restored evolution law:

\[
\boxed{f_1'=\underbrace{f\gamma_I C_\gamma}_{\text{intrinsic coherence transfer}}
+\underbrace{\frac{\Delta\epsilon_H}{L_{\log}}(1-C_\gamma)}_{\text{evolving accessibility}}.}
\]

This is the direct connection between expansion and the decoherence fraction. At z=0 on the reproduced active branch, f′=0.00403407275 per e-fold. No γI is needed to compute that background accessibility derivative.

For later coarse-grained geometry, the archived formula is SL=Hbar_L² BL and

\[
f_1'=f\gamma_I C_\gamma+
\frac{\Delta}{2L_{\log}}(1-C_\gamma)
\left[2\epsilon_L-(\ln B_L)'\right].
\]

In exact homogeneous FLRW, BL=1. Shear/variance contributions may be restored only when that sector is actually calculated; BL is not an adjustable background multiplier. In particular, ⟨H²⟩=⟨H⟩²+Var(H), so averaged expansion and RMS expansion must not be interchanged.

### What the archived value near 0.18 means

The saved macro notebook reproduces γI=29/[50 ln(24)]=0.1825016286575924 for the archived late-time benchmark. For one e-fold with this constant coefficient, Cγ=0.833183287 and 1−Cγ=0.166816713. The number 24 is the M2 Fourier-band ratio; it is not exp(Llog), and the spectral width 0.03 in WEB-020 is neither of these quantities nor the spacetime-transform Δ.

The current macro notebook explicitly marks the universal microscopic identification as unestablished. Its later work derives environment-overlap and exclusion-flux laws conditionally, without deriving a numerical IHD rate. Accordingly, the archived coefficient is retained with its provenance and is not fitted to the new covariance or promoted to a constant for all cosmic epochs. A naive continuation of (1−εH)/ln(24) would become negative in decelerating eras; such a continuation is not an irreversible-decoherence law established by this work.

The archived phenomenological M2 equation is M2″+2γI M2′+Ω2²M2=0. Its exact proper-time rewriting is

\[
\ddot M_2+H(2\gamma_I+\epsilon_H)\dot M_2+H^2\Omega_2^2M_2=0.
\]

That clock-conversion term must not be confused with Γdec=HγI. Nor is the M2 mode automatically the internal Φ coordinate. Adding 2γI to the Φ or tensor-covariance equation requires a demonstrated independent dissipative channel; an amplitude convention alone does not provide one. Likewise f1 is bookkeeping for coherence/accessibility, not by itself an extra gravitational energy density.

## 4. What replaces the frozen propagation phases when shear returns

For a mode labelled by conserved comoving momentum q on a homogeneous background, p(N)=q/a(N). A physical frequency ωq then accumulates phase

\[
2Et/\hbar\ \longrightarrow\ 2\int_{N'}^N\frac{\omega_q(\widetilde N)}{H(\widetilde N)}d\widetilde N.
\]

For comoving perturbation wavenumber k and physical group speed vq, the streaming phase is

\[
kvt\ \longrightarrow\ k\int_{N'}^N\frac{v_q(\widetilde N)}{a(\widetilde N)H(\widetilde N)}d\widetilde N.
\]

The conformal-time structure agrees with standard FLRW free-streaming propagation (Weinberg, equations 13–14). These expressions specify the phase clocks; they do not license replacing only the cosine in a stationary response. A full nonstationary kernel also evolves the covariance, vertices, physical-volume measure and contact terms. The oscillator phase expression is its adiabatic form; outside that regime the time-dependent covariance propagator is required. A factor Cγ may multiply a particular coherence component only after its dynamical action on that component has been established.

## Outcome and next finite task

The old expansion machinery is recovered, its two calibration records remain separate, and the accessibility/decoherence product rule is restored. Ten numerical checks and two symbolic identities pass; five-point differentiation of independently solved H(N) agrees with the implicit εH formula to better than 5×10−13 at the four sampled redshifts. These verify the implementation, not observational precision.

The next finite task is a homogeneous expanding-background covariance evolution with a declared E* prescription and matched initial state, checked against the restored H(N), ZΦ and decoherence bookkeeping. It must establish which covariance component the decoherence channel acts on before shear is added. The spatial causal-action issue remains a separate unresolved requirement. No new scalar clustering claim or shear forecast is made in this note.

## Read sources

- [Current IHD observable registry](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), section 4: registered background and calibration separation; inspected current v1.11.
- [Revision 10.1](https://chatgpt.com/library?file_id=libfile_14cf64814bac819190c8fab1ae0dbe52&account_id=personal), equations 103–120: inertia, spectral drift and global propagation; PDF pages 17–19, printed pages 13–15.
- [Revision 15.5](https://chatgpt.com/library?file_id=libfile_cb362697dc808191ba088a3a14596f3f&account_id=personal), sections 1–2 and 5: rate-ratio interpretation and H0 provenance; full document inspected.
- [IHD/Jewel Revision 7](https://chatgpt.com/library?file_id=libfile_8cc0076083ac8191832820eb8d78e09c&account_id=personal), sections 5–9: dressed background, coarse graining and decoherence-fraction channel; PDF pages 6–8 inspected.
- [IHD-DEC-002 macro notebook](https://chatgpt.com/library?file_id=libfile_65bdd0a6052c8191a6d208bba5f964c1&account_id=personal), current saved version 3: benchmark convention and later conditional environmental-overlap derivations; full text inspected.
- [WEB-020](https://chatgpt.com/library?file_id=libfile_2a3155ad9a448191b027933ec1c5e1e7&account_id=personal), frozen diagnostic and scalar extension now paused.
- S. Weinberg, [Damping of Tensor Modes in Cosmology](https://arxiv.org/abs/astro-ph/0306304), equations 13–14: comoving free-streaming phase and conformal time. Used for the propagation clock, not an IHD result.

No current Revision 16.3 file was recovered in the targeted searches. This note records the inspected sources and does not claim to supersede an unseen revision.
