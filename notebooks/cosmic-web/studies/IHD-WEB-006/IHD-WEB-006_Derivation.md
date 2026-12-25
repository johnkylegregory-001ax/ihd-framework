# IHD-WEB-006 — Covariant clustered response and spectral compressibility

John Kyle Gregory / Krazetinks · 10 December 2026

**Result:** we construct a conditional covariant long-wavelength occupation-fluid completion of the WEB-005 target. Its current is identically conserved, its stress tensor follows by metric variation, and its longitudinal sound speed is determined by the first and second density derivatives of the information-energy trace. This closes the mathematics of this explicitly assumed effective completion. It does not establish that the physical IHD spectrum has the assumed transport symmetry, nor determine its amplitude or its initial correlations. The construction is a standard fluid effective-theory method applied as a candidate completion of the existing IHD source, not a claim to have invented fluid dynamics.

## 1. Units and the two alpha parameters

The symbols must be distinguished:

| Symbol | Definition | Units |
|---|---|---|
| $\alpha_I$ | $H_\epsilon^2/H_0^2=8\pi G_{\rm lab}\epsilon_I/(3c^2H_0^2)$ in the reviewed background convention | Dimensionless |
| $\alpha_{\rm conf}$ | The former local $\alpha=0.2$ in $\widetilde g_{\mu\nu}=\exp(2\alpha_{\rm conf}Q/M_{\rm Pl})g^E_{\mu\nu}$ | Dimensionless |
| $\alpha_{\rm conf}/M_{\rm Pl}$ | Coefficient multiplying a canonically normalized scalar in the matter coupling | Inverse energy in $c=\hbar=1$ units |
| $\epsilon_I$, $\mathcal E_C$ | Information-source energy density | $\mathrm{J\,m^{-3}}$ |
| $n$ | Physical occupation density, with a fixed normalization of one occupation | $\mathrm{m^{-3}}$ |
| $\mathcal E_C'(n)$ | Energy per incremental occupation | $\mathrm J$ |
| $\mathcal E_C''(n)$ | Density derivative of that energy | $\mathrm{J\,m^3}$ |
| $q_s=c_s^2/c^2$ | Dimensionless squared propagation speed | Dimensionless |

The cosmological factor enters $E_I^2=\Omega_m a^{-3}+\Omega_r a^{-4}+\alpha_I F_I$. Thus $\Omega_I(a)=\alpha_I F_I/E_I^2$; even today $\Omega_{I0}=\alpha_I F_I(\Delta_0)$, not generally $\alpha_I$ alone. If a source density is instead quoted as a mass density $\rho_I=\epsilon_I/c^2$, the same alpha is $8\pi G\rho_I/(3H_0^2)$.

The conformal scalar and reduced Planck mass have the same dimensions in their natural-unit convention, so their ratio and the exponent are dimensionless. The illustrative local coupling 0.2 is not the information-energy fraction. We use the explicit suffixes here to avoid that collision. Neither alpha is being retuned to close the deficit.

## 2. A covariant conserved-current construction

Use signature $(-,+,+,+)$ and $c=1$ through the action derivation. Introduce three material labels $\varphi^I$ for a proposed transported occupation sector. The labels are scalars under spacetime coordinate changes. Define

$$B^{IJ}=g^{\mu\nu}\partial_\mu\varphi^I\partial_\nu\varphi^J,\qquad
n=n_*\sqrt{\det B},$$

on the branch where the three gradients span a spacelike subspace. $n_*$ fixes the physical occupation-density normalization for the chosen labels; it is not determined by a relabeling convention alone.

The oriented current is

$$J^\mu=\frac{n_*}{3!\sqrt{-g}}\,arepsilon^{\mu\nu\rho\sigma}
\varepsilon_{IJK}\partial_\nu\varphi^I\partial_\rho\varphi^J\partial_\sigma\varphi^K.$$

The four-index epsilon here is the alternating symbol, not an additional tensor carrying a second factor of $\sqrt{-g}$. Antisymmetry cancels every second derivative in $\partial_\mu(\sqrt{-g}J^\mu)$, giving

$$\boxed{\nabla_\mu J^\mu=0},\qquad J^\mu\partial_\mu\varphi^I=0.$$

Also $-J^\mu J_\mu=n^2$; choose orientation so $u^\mu=J^\mu/n$ is future directed. Current conservation holds off shell. It does not require the material equations of motion.

This is a **proposed physical description of a sector**, not a proof that arbitrary Shannon information is conserved. Interpreting this transported current as the IHD occupation channel must be justified from its state/symmetry/transport structure. Standard fluid EFT commonly interprets the analogous current as entropy transport in a nondissipative medium [1]. We do not transfer that interpretation automatically to information charge.

## 3. Metric response follows from an action

For a nondissipative isotropic channel with internal volume-preserving relabeling symmetry, choose the leading derivative-order action

$$S_C=-\int d^4x\sqrt{-g}\,\mathcal E_C(n).$$

This is a barotropic constitutive ansatz at fixed entropy per transported occupation. The other retained IHD/background sector remains separate. No new density is added on top of the WEB-005 bookkeeping.

At fixed labels,

$$\delta n=\frac n2(g_{\mu\nu}+u_\mu u_\nu)\delta g^{\mu\nu}.$$

Using $T_{\mu\nu}=-2\delta S_C/(\sqrt{-g}\delta g^{\mu\nu})$ gives

$$\boxed{T_{\mu\nu}=n\mathcal E_C' u_\mu u_\nu+
(n\mathcal E_C'-\mathcal E_C)g_{\mu\nu}.}$$

Therefore

$$p_C=n\mathcal E_C'-\mathcal E_C,\qquad
\mathcal E_C+p_C=n\mathcal E_C'.$$

The material-label equations imply $\nabla_\mu T^{\mu\nu}=0$. Stress conservation is on shell, unlike the current identity. Density, momentum and pressure now come from one action, so one cannot independently choose a density amplification while discarding its momentum response.

At this derivative order the stress is that of a perfect fluid and has no intrinsic anisotropic stress. A response requiring viscosity, shear elasticity, nonlocal memory or an extra state variable needs additional terms/degrees of freedom. This action is a conditional local long-wavelength limit, not the full nonequilibrium causal influence functional developed elsewhere in IHD.

## 4. The slow clustering mode and its stability conditions

For a density perturbation in the local rest frame,

$$\delta\mathcal E_C=\mathcal E_C'\delta n,\qquad
\delta p_C=n\mathcal E_C''\delta n.$$

Restoring units in the speed,

$$\boxed{q_s\equiv\frac{c_s^2}{c^2}=\frac{n\mathcal E_C''}{\mathcal E_C'}.}$$

For a locally uniform rest state, the quadratic displacement action has the familiar leading form

$$S_C^{(2)}=\frac12\int d^4x\,(\mathcal E_C+p_C)
\left[\dot{\boldsymbol\pi}^{\,2}-q_s(\nabla\!\cdot\boldsymbol\pi)^2\right],$$

in $c=1$ units. The longitudinal dispersion is $\omega^2=q_s k^2$ before gravitational feedback. It is a gapless collective mode of the assumed transported medium, not an individual massive oscillator from the earlier local two-field diagnostic.

On this branch, positive kinetic weight and nonnegative leading gradient energy require

$$\mathcal E_C'>0,\qquad\mathcal E_C''\ge0,$$

and subluminal leading propagation requires $n\mathcal E_C''/\mathcal E_C'\le1$. These are leading effective-theory conditions, not a proof of a UV completion. The exact dust limit has zero leading pressure-restoring term; its nonlinear evolution and higher derivatives need separate treatment.

The needed low-pressure regime is stronger than positive source energy:

$$\boxed{0\le n\mathcal E_C''\ll\mathcal E_C'.}$$

The linear choice $\mathcal E_C=e_Cn$ gives $p_C=q_s=0$ and recovers WEB-005's dust-like target. A constant added to this energy function changes the homogeneous pressure, so it must be assigned to the existing mean budget rather than silently counted twice.

## 5. Second variation of the information-energy trace

Now connect this constitutive condition to IHD. For a candidate clustered channel set

$$\mathcal E_C(n)=E_*\operatorname{Tr}[X(n)\widehat N_C(n)],\qquad
X=\widehat A^{1/2}.$$

Here $\widehat N_C$ includes the physical-volume normalization. The energy scale $E_*$ and spectral support/measure are held fixed in the formulas below. Derivatives are along the specified constitutive path, not arbitrary partial variations of a detector PSD. A physical decomposition into this channel and the other information-sector contribution remains to be established.

Writing primes for density derivatives,

$$\mathcal E_C'=E_*\operatorname{Tr}[X'\widehat N_C+X\widehat N_C'],$$
$$\boxed{\mathcal E_C''=E_*\operatorname{Tr}[X''\widehat N_C
+2X'\widehat N_C'+X\widehat N_C''].}$$

For positive-definite $A$, the derivatives of its square root obey

$$XX'+X'X=A',$$
$$\boxed{XX''+X''X=A''-2(X')^2.}$$

The same Sylvester inverse solves each equation. In an eigenbasis of $A$, divide the transformed right-hand side by $\sqrt{\lambda_i}+\sqrt{\lambda_j}$. This retains noncommuting state/accessibility terms. Near zero eigenvalues the derivative may be singular and requires separate analysis.

Combining the results gives a spectral expression for the response speed:

$$\boxed{
q_s=n\frac{\operatorname{Tr}[X''N_C+2X'N_C'+XN_C'']}
{\operatorname{Tr}[X'N_C+XN_C']}.
}$$

The required clustering mode therefore constrains the **curvature of the information-energy trace along compression**. Positivity of $A$ and $N_C$ alone does not fix this curvature or prove stability. For fixed energy weights and $N_C=nN_0$, the curvature vanishes exactly and the mean energy is linear in occupation density. This is a verified mathematical limit, not identification of the physical channel.

If $E_*$ varies with density, write $\mathcal E_C=E_*T$: the first derivative gains $E_*'T$ and the second gains $2E_*'T'+E_*''T$. Varying integration limits, measures or normalizations likewise contributes. Such terms cannot be discarded to manufacture a small sound speed.

## 6. Why a present-day pressure test is insufficient

Take the illustrative constitutive law

$$\mathcal E_C=e_C n\left(1+\eta\frac n{n_0}\right),\qquad\eta\ge0.$$

With $x=n/n_0$, this gives

$$w_C=\frac{\eta x}{1+\eta x},\qquad
q_s=\frac{2\eta x}{1+2\eta x}.$$

Current conservation supplies $x=a^{-3}$. The correction therefore grows toward earlier, denser epochs even though $\eta$ is constant. Unlike WEB-005's phenomenological $w=0$, independently prescribed rest-frame sound speed, this barotropic action links background pressure and perturbation pressure. The background and coupled perturbations must be recomputed before claiming an equivalent lensing threshold.

As a **pointwise design illustration only**, use WEB-005's conditional $k=0.1\,\mathrm{Mpc}^{-1}$ scale $q_*=4.82865\times10^{-7}$. Setting $q_s(1)=q_*$ gives

$$\eta=2.41433\times10^{-7}.$$

But at $z=9$, $x=1000$, and the same coefficient yields

$$q_s(z=9)=4.82632\times10^{-4}.$$

If instead we require $q_s\le q_*$ throughout $0.1\le a\le1$, this particular quadratic law requires

$$\boxed{\eta\le\frac{q_*}{2(1000)(1-q_*)}
=2.41433\times10^{-10}.}$$

This is not an observational bound and does not demonstrate a five-percent lensing result for the new action. It is the exact pointwise curvature restriction for the illustrative law. It shows why the full density history must be considered before selecting a constitutive coefficient.

## 7. Verification and remaining physical closure

**19 checks pass.** They include source hashes; an exact symbolic off-shell current-divergence identity for time-dependent material labels; flow orthogonality; five independent finite metric variations of a moving-fluid action; noncommuting first/second trace derivatives; the two Sylvester equations; the pressure/sound-speed relation; the linear trace limit; and the illustrative density-history limits. The noncommuting toy spectrum has $q_s=0.0268450$ and therefore is not presented as a suitable cosmic clustering channel. It is a derivative-validation input.

The new result is a conditional current/action/stress completion and a calculable spectral-compressibility criterion. The physical work still required is to identify the transported spectral subspace and justify its effective symmetry; evaluate its energy and curvature without using the desired mass fraction as an input; and derive its correlated initial state or earlier causal preparation. The mean source must also reproduce the required budget or predict a different tested expansion history.

The inferred amplitude $\Omega_C=0.259229507336$ from WEB-004/005 remains a target. The action does not determine $e_Cn_0$ merely by allowing a conserved current. No new empirical success, fitted matter fraction, current detector, or unique-IHD observable is claimed.

## 8. Sources and execution

[1] G. Ballesteros and B. Bellazzini, *Effective perfect fluids in cosmology*, JCAP 04 (2013) 001, [arXiv:1210.1561](https://arxiv.org/abs/1210.1561). The material-label fluid action, symmetry assumptions and perturbation framework are established antecedents. Their application here as a candidate completion and the matching to the IHD trace are conditional.

[2] [IHD Observable Registry v1.11](https://chatgpt.com/library?file_id=libfile_4200467453ac81919410be6c46352c01&account_id=personal), background/source normalization, P-B1 and spatial-response status; [information-energy trace audit](https://chatgpt.com/library?file_id=libfile_b1c98c1e37088191870b7f57840428d7&account_id=personal), energy-floor section. These govern the source meaning, not a generic fluid citation.

[3] IHD-MAP-002 matter-coupling definition, inspected in the retained WEB-004 source snapshot; [IHD-WEB-005](https://chatgpt.com/library?file_id=libfile_a72f93ef4b0c81919824994b53f6cb16&account_id=personal), source/pressure target and initial-state sensitivity. The WEB-005 derivation and numerical summary are copied and hashed under inputs/.

Run `python run_analysis.py` to reproduce the checks and the standalone constitutive-history plot, or `python build_notebook.py` to regenerate the executed notebook. The operator examples use normalized demonstration units. No new cosmological growth/lensing integration or observational likelihood is performed in this finite step.
