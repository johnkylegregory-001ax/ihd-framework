# P-B1: a conserved closure and what it predicts

Working note, 2026-10-10. It addresses the block named in Rev 14 §6: the conserved δT_I^μν of the information sector (gate G3), and with it gates G1, G4, G5, G6, G6b and G7.

Sources: Rev 7.1 §3, §14, §18–§19, Rev 13.1 §4–§8 and appendix A, Rev 14 §2–§4, Rev 14.1, Rev 15 §5. Code: `cosmology/pb1_closure.py`, `cosmology/g_variation.py`. Units 8πG/3 = H₀ = c = 1 where convenient.

The note does not derive the response from Ŝ_R and |L⟩. It finds the conserved completion that the background itself fixes once one assumption is made, and it bounds what any completion of the same class can give. Statements marked **proposal** need the author's decision.

## 1. Results

1. **One assumption closes the sector.** Rev 14 (R1) shows that the response variable is u = x₀E², the squared expansion rate. *Proposal:* read E as the local expansion rate of the slicing that defines the coarse-graining. Then the action is fixed by the background, with no free function.
2. **The closure is conserved by construction** (G3), has no new propagating mode (G5), no anisotropic stress (G4), and produces its own sound speed (G7).
3. **Prediction: μ = Σ = γ_slip = 1 exactly**, at every scale, when the Poisson equation is written against the comoving matter contrast. The only change is in the growth equation, by the factor 1 + g(k, a) with

       g = ε_I / (1 + κ²),    ε_I = (ρ_I + p_I)/ρ_m,    κ² = 2k² / (9 Ω_m a²H²).

4. **Size.** ε_I is 0.0049 today and 0.0012 at z = 1. Growth changes by 0.09% at the Hubble scale and by 3×10⁻⁶ at k = 0.01 h/Mpc.
5. **The analytic target of Rev 14 has a closed form.** The scale-dependent response is B_I(k) = B_I / (1 + κ²), so the (k/ℋ)² coefficient is B_I⁽²⁾ = −2B_I/(9Ω_m) = −0.00508 today.
6. **A bound for the whole class.** Any conserved completion without anisotropic stress and with non-negative sound speed gives |μ − 1| ≤ 1.3×10⁻³ today. That is about a tenth of next-generation survey precision and of the values withdrawn in Rev 13.1.
7. **Consequence.** A measurable P-B1 signal cannot come from the density response of the sector. It would need the curvature and shear terms that Rev 7.1 eq. 13 adds to the scalar.
8. **Those terms are in trouble with data** (section 6). Evaluated locally they reproduce the corpus's own magnified term, τ = 194 at 0.1 h/Mpc, exactly, and that is excluded by galaxy clustering. Coarse-grained, they make Newton's constant drift by +2.6×10⁻¹³ per year. That is 2.4σ above the lunar laser ranging measurement and 6.4 times the limit from ranging to Mercury.
9. **Status.** Retired by the author (2026-10-10). No averaging length, and neither term alone, escapes the data (section 6). The analysis is kept as a tested prediction.

## 2. The assumption

The master background (Rev 13.1 §3) is

    E² = M + R + α_I F_I(Δ),    Δ = (1 + x₀E²)^(−1/2),

so the sector's energy density is a function of the expansion rate alone, ρ_I = ρ_I(H). Rev 14 gate G6b asks in which gauge δ ln u = 2 δH/H holds. That question has a covariant answer only once "H" is the expansion of a definite family of observers or slices.

*Proposal.* The coarse-graining is defined on a family of spatial slices, and u is built from their local expansion θ (which is 3H on the background):

    u(x) = x₀ θ(x)² / (9H₀²),        so χ = d ln u / d ln S_L = 1 (gate G6) and δ ln u = 2 δθ/θ (gate G6b).

The alternatives are listed in section 6.

## 3. Derivation

**Action (G1).** A sector whose Lagrangian depends on the slicing only through θ, L_I = −U(θ), has energy density ρ = U − θU′ on the background. Requiring ρ = ρ_I(θ) gives

    U(θ) = −θ ∫ ρ_I(θ)/θ² dθ,

unique up to a term linear in θ, which is a total derivative. The background equation and the perturbations then come from the same functional.

**Equivalent form.** Introducing a field φ that labels the slices, this is a cuscuton: L = μ²√X − V(φ), with V the Legendre transform of U (Afshordi, Chung, Doran and Geshnizjani, Phys. Rev. D 75, 123509). Its field equation is exact and nonlinear:

    θ = −V′(φ)/μ².

The slices are surfaces of uniform expansion. The sector's density is constant on them.

**Linear order, Newtonian gauge.** Write χ for the time displacement of the slices and v_m for the matter velocity potential (u_i = ∂_i v). Then

    δρ_I = ρ̇_I χ,    momentum density = −(ρ_I + p_I) ∂_i χ,    no anisotropic stress, so Φ = Ψ.

Perturbing the field equation, and using the momentum constraint and Ḣ = −4πG(ρ_m + ρ_I + p_I):

    (k²/a² + 12πG ρ_m) χ = −12πG ρ_m v_m.

The slices follow the matter on scales beyond the Hubble radius and do not respond on small scales. This equation has no time derivative: the response is a constraint, not a propagating mode.

**Poisson equation.** The sector's contribution to the comoving density is δρ_I + 3H(ρ_I + p_I)χ, which vanishes identically because ρ̇_I = −3H(ρ_I + p_I). Hence

    −k²Φ/a² = 4πG ρ_m Δ_m     exactly.

**Growth.** With N = ln a and ε_H = −d ln H/dN,

    Δ_m″ + (2 − ε_H − g′/(1 + g)) Δ_m′ = (3/2) Ω_m (1 + g) Δ_m.

**Amplitude.** ε_I = G′/(1 − G′), where G′ = dρ_I/dρ_total = α_I Δ(2 − Δ²)/(2 L_log E²) is the quantity already in the denominator of ε_H in Rev 13.1 §3. It also equals (2/3)ε_H B_I·ρ_I/ρ_m, consistent with the identity of Rev 14 §2.

## 4. Gates under this closure

| Gate | Requirement (Rev 13.1 §4.1, Rev 14 §4) | Status here |
|---|---|---|
| G1 | δ of the generator from the functional that fixes the background | Met: U(θ) is determined by ρ_I(H) |
| G2 | Retarded kernel with fixed initial data | Met only in a weak sense. Nothing responds before the perturbation, but the response is instantaneous on the slices, not delayed. See decision 2. |
| G3 | Conserved δT_I^μν including state variation | Met: the action is covariant. Checked numerically (below). |
| G3a | Positivity of the kernel | Not needed: the constraint operator k²/a² + 12πGρ_m is positive |
| G4 | 00, 0i, trace and slip projections rederived | Done in section 3; slip vanishes |
| G5 | Hessian, kinetic and gradient coefficients | No new degree of freedom, so no ghost or gradient condition arises |
| G6 | χ = d ln u/d ln S_L | 1, by the assumption |
| G6b | Gauge in which δ ln u = 2δH/H | It is the scalar statement δ ln u = 2δθ/θ: zero on the slices themselves, 2Ḣχ/H in Newtonian gauge |
| G7 | Sound speed produced, not assumed | Produced: infinite, in the sense that the mode is a constraint |

## 5. Numbers and checks

![P-B1 closures](cosmology/figures/pb1_closures.png)

| Check | Result |
|---|---|
| Background against Rev 13.1 | w_I(0) = −0.99782563, ε_H(0) = 0.46375788, B_I(0) = 0.0070328809 (Rev 13.1: 0.0070328816) |
| 00 Einstein equation, never imposed after the initial time | Residual 2–4×10⁻¹⁰ throughout |
| Reduced growth equation against the full system | Agree to 10⁻¹⁰ or better |
| Source-off limit | g → 0 as ε_I → 0, giving general relativity on the master background |

| k (h/Mpc) | Growth change today, constraint closure | at z = 1 | Fluid with sound speed 1, today | Fluid with sound speed 0, today |
|---|---|---|---|---|
| 0.00033 (Hubble scale) | 9.2×10⁻⁴ | 2.0×10⁻⁴ | 4.0×10⁻⁴ | 1.0×10⁻⁴ |
| 0.001 | 2.6×10⁻⁴ | 7.2×10⁻⁵ | 2.3×10⁻⁴ | 9.7×10⁻⁵ |
| 0.01 | 3.3×10⁻⁶ | 1.0×10⁻⁶ | 3.7×10⁻⁶ | 9.6×10⁻⁵ |
| 0.1 | 3.3×10⁻⁸ | 1.0×10⁻⁸ | 3.7×10⁻⁸ | 9.6×10⁻⁵ |

| k (h/Mpc) | μ − 1 today: constraint closure | sound speed 1 | sound speed 0 |
|---|---|---|---|
| 0.00033 | 0 | 8.1×10⁻⁴ | 1.28×10⁻³ |
| 0.01 | 0 | 2.5×10⁻⁶ | 1.29×10⁻³ |
| 0.1 | 0 | 2.5×10⁻⁸ | 1.29×10⁻³ |

For scale: the smooth branch P-B0 already differs from ΛCDM by 0.08% in growth. The closure's correction is of that size only at the Hubble scale.

## 6. The scalar of Rev 7.1, and why its curvature term cannot be kept

The first version of this note said the background does not fix how the sector depends on curvature and shear. That is true, but the corpus had already made a choice, which I had missed. Rev 7.1 eq. 13, retained from Rev 6, defines the "shear-completed" scalar

    Ξ_R = Θ²/9 + ³R/6 + σ_μν σ^μν/6,

which equals H² on the homogeneous background. Section 3 keeps only the first term. This section works out what the other two do. Code: `cosmology/g_variation.py`.

**The action in closed form.** With either scalar, the Legendre relation ρ_I = U − 2ΞU′ has the solution

    U(Ξ) = ε_I [1 − artanh(Δ)/L_log],      2ΞU′ = ε_I Δ/L_log = ε_I C_eff.

So the dressed background ρ_I = ε_I(1 − f̄ − C_eff) of Rev 13.1 §5 is the Lagrangian 1 − f̄ plus its metric response C_eff. Checked against direct quadrature to 10⁻¹⁷.

**The tensor mass follows.** The combination ³R + σ² − (2/3)Θ² is the Einstein–Hilbert Lagrangian in 3+1 form, so a function of Ξ_R shifts its coefficient by U′:

    M_T²/M² = 1 − U′ = 1 − κ_I C_eff/2,      κ_I = Δ²/(1 − Δ²).

This is Rev 7.1 eq. 179 with the dressed susceptibility, obtained here from the dressed background alone. The two agree to all digits computed (1 − M_T²/M² = 0.003070 today). The tensor speed stays at 1.

**The curvature term makes the coupling follow the local density.** By the Hamiltonian constraint, Ξ_R = (8πG/3)ρ_local + σ²/3. The effective Planck mass then varies from place to place with the density, and the traceless Einstein equation gives a slip proportional to the density contrast, which is k² times the potential:

    Ψ/Φ − 1 = [(ρ_I′ + U′)/3] (k/aH)²,      ρ_I′ + U′ = κ_I A_eff/2.

This is the magnified term τ_K of Rev 7.1 §19, derived independently:

| | This note | Rev 13.1 appendix A |
|---|---|---|
| \|Ψ/Φ − 1\| at K = 0.1 h/Mpc, z_A | 194.2834 | τ = 194.2833831 |
| at K = 0.2 h/Mpc, z_A | 777.1335 | τ = 777.1335323 |
| today, k = 0.01 and 0.1 h/Mpc | 2.4 and 238 | |

Rev 13.1 treated τ ≫ 1 as the quasi-static reduction leaving its domain of validity. The derivation here shows it is the physical prediction of a locally evaluated curvature coupling, in the same way as for Palatini f(R) gravity. The potential that moves matter would differ from the lensing potential by a factor of order 200 on the scales where galaxy clustering is measured. That is excluded. (Rev 7.1 prints the term with the opposite sign to mine; I have not reconciled the conventions. Either sign is excluded.)

**If the curvature term is coarse-grained instead.** Suppose the scalar is averaged over a Hubble-scale region, so that it cannot follow local density. The k² term disappears, and so does any screening: the tensor mass is then the same everywhere, including the Solar System.

| Quantity | Value | Test |
|---|---|---|
| Rate of change of the effective Planck mass today, α_M | −0.0037 | |
| Variation of Newton's constant, Ġ/G | +2.6×10⁻¹³ per year | Lunar laser ranging: (0.71 ± 0.76)×10⁻¹³ per year, 2.4σ below the prediction. Ranging to Mercury (MESSENGER; Genova et al. 2018): below 0.4×10⁻¹³ per year, so the prediction is 6.4 times the limit. Planetary ephemerides (Pitjeva and Pitjev): between −0.42 and +0.75×10⁻¹³ per year. |
| Gravitational-wave against electromagnetic distance at z = 1 | −0.12% | Below the reach of standard sirens |
| μ − 1 on sub-horizon scales | at most 0.3% | Below survey reach |

With the sharp susceptibility of Rev 7.1 (the printed 0.9941) the same calculation gives Ġ/G = +3.4×10⁻¹³ per year, 3.5σ from the measurement.

| Reading of the scalar | Galaxy clustering | Variation of G | Verdict |
|---|---|---|---|
| Expansion only, Θ²/9 (sections 3 to 5) | No measurable change | None | Viable; no distinctive signal |
| Ξ_R evaluated locally (Rev 7.1 eq. 13 as written) | Ψ/Φ off by a factor of order 200 at 0.1 h/Mpc | Screened in dense regions | Excluded |
| Ξ_R coarse-grained over a Hubble-scale region | At most 0.3% | +2.6×10⁻¹³ per year | Excluded at face value by ranging to Mercury (6.4 times the limit); 2.4σ from lunar ranging |

**Can the two terms be rescued?** Three routes, each checked (`cosmology/g_variation.py`):

| Route | What happens | Outcome |
|---|---|---|
| Average over an intermediate length L instead of the Hubble scale | Slip below 1% needs L above about 1300 Mpc/h. A constant G in the Solar System needs L below the size of our collapsed surroundings, about 1 Mpc. At L = 10 Mpc/h the slip is still 175. | No length does both |
| Keep only the curvature term, or only the shear term | The speed of gravitational waves changes by 0.15% | Excluded: GW170817 limits the change to about 10⁻¹⁵ |
| Let local G differ from the tensor mass | The same coefficient multiplies the Newtonian term and the wave term | Not available in this construction |

There is one reason to keep the analysis on record, though not as a live prediction. It is a parameter-free prediction of the corpus that was tested and failed, and it explains why the tables of Rev 6 and Rev 7.1 broke down: the magnified term was the physics of the coupling, not an artefact.

**Why the expansion-only effect is small.** The sector's perturbations are driven through its inertia, ρ_I + p_I, and 1 + w_I is 0.002 to 0.004 on the active background. Rev 14 (R4) reached the same estimate for the term P-B0 neglects. A fluid with zero sound speed clusters as much as a conserved, slip-free sector can, and it gives μ − 1 = 1.3×10⁻³.

**Other readings of the expansion rate.**

| Reading | Consequence |
|---|---|
| Expansion of the matter flow | The sector exchanges momentum with matter; a different theory. Not worked out here. |
| A global horizon quantity with no local meaning | No local response: P-B1 is P-B0 on all sub-horizon scales |
| A local quantity with a relaxation time | A fluid-like closure with finite sound speed; inside the bound of section 1 |

## 7. Decisions

| # | Decision | Status |
|---|---|---|
| 1 | Is u built from the local expansion of the coarse-graining slices? | **Yes** (author, 2026-10-10) |
| 2 | Is an instantaneous response on the slices acceptable for gate G2? | Open. Either answer is inside the bound, so it does not change what surveys can test. |
| 3 | Is there a non-minimal coupling, that is, are the curvature and shear terms of Rev 7.1 eq. 13 kept? | **No. Retired** (author, 2026-10-10), after the rescue routes of section 6 were considered. First kept as a conditional branch in coarse-grained form; the Mercury ranging limit then excluded it. The analysis stays on record as a tested prediction. |

Three corpus items are retired with it: the running tensor mass (Rev 7.1 eq. 179), the tensor friction term of the Cosmic Background Oscillation Equation (eq. 181), and the gravitational-wave friction item. The tensor speed is 1, there is no friction term, and P-B1 is the null result of sections 3 to 5.

**What the retired branch predicted, by redshift** (no free parameter):

| z | 1 − M_T²/M² | Gravitational-wave distance / electromagnetic distance − 1 | μ − 1, against today's local G |
|---|---|---|---|
| 0 | 0.00307 | 0 | 0 |
| 0.5 | 0.00148 | −0.08% | −0.16% |
| 1 | 0.00065 | −0.12% | −0.24% |
| 2 | 0.00014 | −0.15% | −0.29% |
| 3 | 0.00004 | −0.15% | −0.30% |

## 8. Limits of this note

- Linear, late-time treatment. Radiation is left out of the perturbation runs; neutrinos are not included.
- The completion is a classical effective action. The corpus requires the in-in effective action (Rev 14 R3); this note shows what that action must reduce to if decision 1 is accepted, and does not construct it.
- The superhorizon test of Rev 13.1 §10.1 (conserved curvature perturbation) is expected to hold because all components share one time displacement as k → 0. It was not run.
- No second gauge was implemented. The conservation check is the 00 equation.
- The bound in section 1 assumes no anisotropic stress and non-negative sound speed. It is a statement about this class, not about every conceivable response.
- Section 6 uses the quasi-static, sub-horizon limit for the slip. The identification with the corpus's τ is exact, but a full time-dependent treatment of the locally evaluated coupling was not done.
- The variation of G assumes the local gravitational constant follows 1/M_T² to leading order.
