# The normalisation of the energy floor

Working note, 2026-10-11. The author asked for the normalisation of the microscopic spectrum. This note gives what can be derived, the one form an H₀-free value can take, a candidate for the coefficient, and why the candidate is not yet a derivation.

Code: `cosmology/normalisation.py`; output `cosmology/normalisation.json`. It uses the author's decision of the same day: the top of the band is the Planck energy built with ħ, so L = ln(T_P/T_γ) = 73.028468 (105.358 bits). The corpus's earlier value with √(2π) is 73.947406.

Statements are marked **derived**, **observation** (a number with no derivation behind it) or **proposal**.

## 1. Summary

1. **The microscopic normalisation is exact once one rate is given.** The floor is one quantum of energy E\*₀ = 4π·kT_ε for every 4π nats of its own horizon: n_I = (3/4π)·(H_ε/c)·ρ_I^H. *Derived.*
2. **An H₀-free value can only have the form ε_I = C·L²·(kT_γ)⁴/(ħc)³** with C of order one. In rates: H_ε = (1.568 to 1.569)·L·H_γ. *Derived, given the corpus's inputs.*
3. **The coefficient is not derived.** π/2 fits the registry to 0.13% to 0.18%, and √6 for the squared form fits as well from the other side. Independent data allow 2.40 to 2.51 for the squared coefficient. *Observation.*
4. **The candidate ε_I = (πL/2)²·u_γ meets the gate's numerical requirement (0.084% against 0.33%) and fails its provenance requirement.** It was found after seeing the target, and it holds at the present epoch only.

## 2. What is exact

*Derived.* Rev 15.3: E\*₀ = 2ħH_ε with H_ε = √(8πGε_I/3c²), the expansion rate the floor alone would give.

1. That horizon's temperature is kT_ε = ħH_ε/2π, so E\*₀ = 4π·kT_ε.
2. For the floor's own Hubble sphere, ε_I·V = kT_ε·S (`MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §2.3). Dividing by E\*₀:

       quanta in the sphere = S_ε/4π,        n_I = ε_I/E\*₀ = (3/4π)·(H_ε/c)·ρ_I^H,   ρ_I^H = 1/(4ℓ_P²).

| Check (active registry: H₀ = 67.8134755, α_I = 0.70579199495) | Result |
|---|---|
| H_ε | 1.846307×10⁻¹⁸ s⁻¹ = 56.97 km/s/Mpc |
| E\*₀ = 2ħH_ε | 2.430522×10⁻³³ eV, the registry's value |
| E\*₀/(kT_ε) | 12.566371 = 4π |
| Quanta in the sphere ÷ (S_ε/4π) | 1.000000000 |
| ε_I/E\*₀ against (3/4π)(H_ε/c)/(4ℓ_P²) | 1.407067×10⁴² per m³ both ways |

This is the corpus's N̂_I with its normalisation written out. It rests on ζ_I = 1, which Rev 14 lists as assumed and Rev 15.3 as a consequence of the bridge. Nothing is free except H_ε.

## 3. The only H₀-free form

*Derived.* The corpus's inputs that do not involve H₀ are T_γ and T_P (through L). An energy density built from them is

    ε_I = F·(kT_γ)⁴/(ħc)³,   F a function of T_γ/T_P = e^(−73.03) only.

The data give F = 8627 (Rev 9 value of ε_I) to 8636 (active registry) = e^9.06. No power of e^(−73) can give that, so F is a power of L:

| p in F = C·Lᵖ | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| C | 118 | 1.62 | 0.022 | 0.0003 |

Only p = 2 has C of order one. (With C = 1 exactly, p = 2.112.)

In rates. The rate today's photons alone would give is exact: ħH_γ = √(8π³/45)·(kT_γ)²/E_P = 2.347813·(kT_γ)²/E_P, checked to seven digits. Then ε_I = c·L²·u_γ is H_ε = √c·L·H_γ:

| | H_ε/(L·H_γ), ħ | The same, h | ε_I/(L²·u_γ), ħ |
|---|---|---|---|
| Rev 9 frozen ε_I | 1.56799 | 1.54850 | 2.45858 |
| Active registry | 1.56877 | 1.54927 | 2.46103 |
| π/2 and π²/4 | 1.57080 | | 2.46740 |

## 4. The coefficient

*Observation.*

| c in ε_I = c·L²·u_γ | ε_I, J/m³ | Against the registry | H₀ it implies for the registry's α_I |
|---|---|---|---|
| 12/5 | 5.3434×10⁻¹⁰ | −2.5% | 66.97 |
| √6 = 2.4495 | 5.4536×10⁻¹⁰ | −0.5% | 67.65 |
| π²/4 = 2.4674 | 5.4935×10⁻¹⁰ | +0.3% | 67.90 |
| 5/2 | 5.5661×10⁻¹⁰ | +1.6% | 68.35 |

What independent data allow, reading flat-ΛCDM results as the floor's projected density:

| Data | c |
|---|---|
| Planck 2018 alone (Ω_m = 0.3153 ± 0.0073, H₀ = 67.36 ± 0.54) | 2.40 ± 0.05 |
| DESI DR2 + CMB (Ω_m = 0.3027 ± 0.0036, H₀ = 68.17 ± 0.28) | 2.51 ± 0.02 |

The two data sets differ from each other by about 2σ, which is their known disagreement. Every candidate in the table lies within the range they span. The data do not choose among them, and the registry is not an independent measurement at the 0.2% level.

Equivalent forms of the π²/4 candidate:

    ε_I = (πL/2)²·u_γ,     H_ε = (π/2)·L·H_γ,     E\*₀ = π·L·ħH_γ,     kT_ε = (L/4)·ħH_γ.

I looked for a mechanism giving L² times the bath's density (a coherent sum over the band's e-folds, pair counting between levels, a two-leg log lattice, the thermal layer at the cosmological horizon) and found none that produces the form without being built to. The candidate is a number, not a result.

## 5. The candidate through the blind equation

*Derived, given the candidate.* Rev 15.2's order: ε_I first, then α_I(H₀) = 8πGε_I/(3H₀²c²), then Ω_m.

| Quantity | Value |
|---|---|
| ε_I | 5.4935×10⁻¹⁰ J/m³ |
| Uncertainty | 0.084% from T_γ (2.72548 ± 0.00057 K); 0.00003% from T_P. The gate asks for 0.33%. |
| E\*₀ = π·L·ħH_γ | 2.4337×10⁻³³ eV (registry 2.4305×10⁻³³) |
| Ω_m at H₀ = 67.36 / 67.81 / 68.17 / 68.51 / 73.04 | 0.2966 / 0.3059 / 0.3131 / 0.3199 / 0.4011 |
| dΩ_m/d ln H₀ | 1.378 |
| With the CMB's Ω_m·h² = 0.1430 | H₀ = 67.98, Ω_m = 0.3094 |
| With DESI DR2 BAO alone on the IHD background (Ω_m = 0.2971; error ± 0.0086 taken from the flat-ΛCDM fit) | H₀ = 67.38 ± 0.42 |
| With low-z BAO + Lyα full shape (Rev 15.4: Ω_m = 0.30138) | H₀ = 67.59 ± 0.38; sound horizon 149.6 Mpc (Planck: 147.09 ± 0.26) |

With the candidate, the shape of the BAO data and two temperatures give H₀ with no sound horizon and no CMB anisotropy. The values agree with Planck's H₀ and sit 1.5σ to 2σ below what the same BAO data give with the CMB's sound horizon, which is the same Planck–DESI pull seen from another side.

## 6. Why it is not the normalisation yet

- **Provenance.** I found the coefficient by looking at the registry, after trying several forms. Rev 14.9's rule (PSD-7) makes a spectrum authored after a data set post hoc for that data set. It can be tested only on data still to come.
- **The epoch.** ε_I is constant and L²·u_γ falls as the fourth power of the scale factor. The relation can hold at one epoch. With the active registry it is exact at a = 1.00065, 9.4 million years from now, and the right-hand side falls by 1% every 36 million years. At z = 0.2219818 it is 2.2 times ε_I and at z = 1 it is 15.7 times. The corpus's L_log has the same feature, being fixed at today's T_γ; the candidate inherits it and nothing explains it.
- **No mechanism.** Section 4.

**What would make it a derivation:** a reason for one factor of π/2 per e-fold of the band between the bath's rate and the floor's, and a reason the bath's present temperature is the one that enters.

**What can be done with it now** (*proposal*): register it as a candidate closure with its frozen number, ε_I = 5.4935×10⁻¹⁰ J/m³, and its rivals (√6, 12/5, 5/2). They differ by 0.5% to 2.5% in ε_I, 0.25% to 1.3% in H₀ at fixed Ω_m. A future determination of H₀ to 0.3 km/s/Mpc together with Ω_m to 0.002 would separate π²/4 from 5/2 and 12/5, and begin to separate it from √6.

## 7. Effect of ħ at the top of the band

*Derived.* The author's choice changes the corpus's L_log, fixed by decision D14.4-1 as ln(√(2π)T_P/T_γ).

| | L | f = artanh Δ₀/L | F_I | Ω_m (registry α_I) |
|---|---|---|---|---|
| h (corpus) | 73.94741 | 0.0103274 | 0.9809739 | 0.307546 |
| ħ (author, 2026-10-11) | 73.02847 | 0.0104574 | 0.9807345 | 0.307715 |

The matter fraction moves by +0.00017, a fortieth of the corpus's tolerance C_Ω = 0.0068. The background fits are unaffected at their precision. If the choice is meant for the whole corpus it supersedes the formula of D14.4-1 and should be recorded as such in the next revision.

## 8. Limits of this note

- Section 2 rests on ζ_I = 1.
- Section 3 assumes the microscopic theory uses no scale beyond T_γ, T_P and the constants. A theory with another scale would escape it.
- The data comparison in section 4 reads flat-ΛCDM results as IHD's; the two backgrounds differ by under 0.1% in H(z), which is far below the errors quoted.
- No likelihood was run with ε_I fixed. The H₀ values of section 5 come from the fitted Ω_m and its error.

## 9. Pursuing the candidate (author, 2026-10-11)

The author chose to pursue ε_I = (πL/2)²·u_γ, noting that π²/4 has a known convergent series; confirmed ħ at the top of the band for the whole corpus; and agreed to register the candidate with its rivals. Code: `cosmology/candidate_tests.py`; output `cosmology/candidate_tests.json`.

### 9.1 Where π²/4 arises

*Derived; each checked to ten digits.*

| Representation | In the corpus or model |
|---|---|
| Σ over all odd integers of 1/n² = 2 + 2/9 + 2/25 + … | The poles of sech 2u sit on the odd ladder u = iπ(2n+1)/4. The thermal ladder (n+½)κ is the same one; its lowest rung, κ/2, is the film stack's memory rate. The first pair of terms carries 81%. |
| [∫ sech 2u du]² | sech 2u = 2r/A(u) is the corpus's weight, the one that defines M_Z. |
| Mean of (2u)² under sech 2u | 2u = ln(E_u/E_g), the log-ratio of the corpus's two energy legs. Its variance under the corpus's weight is exactly π²/4. |
| ζ(2) + η(2) = ∫x·[1/(eˣ−1) + 1/(eˣ+1)]dx | One Bose and one Fermi family: the two ends of the Jewel occupation law. |
| (2π)²·(1/24 + 1/48) | The open-channel rate of `EVAPORATION_LOG_SPACE.md` §3, Bose plus Fermi. |

A form with no π: ε_I = (L/2)²·∫x³dx/(eˣ−1)·(kT_γ)⁴/(ħc)³ (8658.300 both ways). The photon gas's phase-space factor 1/π² is replaced by (L/2)², which is ∫|u|du over the support.

These are identities. They do not derive the equation. They turn it into distinct microscopic statements that differ once the band is finite: a sum over a ladder cut at L rungs gives π²/4 − 1/L = 2.454, and the kernel summed over a finite support gives (πL/2 − G)²/L² = 2.428 with G Catalan's constant. The data can separate these (next table).

### 9.2 Against data, with H₀ the only free number

Likelihoods: the 13 DESI DR2 distances on the IHD background, with the sound horizon from standard early-universe physics (Aubourg et al. 2015) and the nucleosynthesis baryon density 0.02218 ± 0.00055; and Planck 2018's Ω_m·h³ = 0.09633 ± 0.00030 and Ω_m·h² = 0.1430 ± 0.0011, with the IHD distance to last scattering mapped to the ΛCDM model of equal distance.

Pipeline check: with Ω_m also free, DESI + BBN gives H₀ = 68.48 ± 0.60 (DESI's own: 68.51 ± 0.58), and DESI + Planck gives Ω_m = 0.3018, H₀ = 68.35 (DESI's own with the full CMB: 0.3027, 68.17).

| c in ε_I = c·L²·u_γ | DESI + BBN: H₀, Δχ² | Planck: χ² | DESI + Planck: H₀, Ω_m, Δχ² |
|---|---|---|---|
| 12/5 | 67.12, +8.9 | 0.0 | 67.34, 0.3152, +14.5 |
| Kernel over a finite support, 2.428 | 67.37, +5.8 | 0.3 | 67.57, 0.3120, +8.5 |
| √6 | 67.56, +4.0 | 0.7 | 67.75, 0.3097, +5.1 |
| π²/4 − 1/L | 67.60, +3.6 | 0.8 | 67.79, 0.3092, +4.5 |
| **π²/4** | **67.73 ± 0.39, +2.6** | **1.3** | **67.90, 0.3077, +2.8** |
| 5/2 | 68.03, +0.9 | 2.6 | 68.17, 0.3041, +0.5 |

- The candidate survives: Δχ² of 2.6 to 2.8 for one parameter fewer, about 1.7σ.
- 12/5 is excluded at 3.8σ and the finite-support reading at 2.9σ.
- The data's own preference is c = 2.52 ± 0.03. So 5/2 fits better than π²/4 by about 1.5σ, which does not decide between them.
- The Planck part is two numbers, not the full likelihood.

### 9.3 Read the other way

The equation gives the temperature of the background from the dark-energy density: 2.7072 K with Planck's ε_I, 2.7358 K with that of DESI and the CMB, 2.7237 K with the registry's. Measured: 2.72548 ± 0.00057 K.

### 9.4 ħ for the whole corpus

The DESI fits of Rev 15.4, redone with L = 73.028468: Ω_m 0.29707007 → 0.29706913 (all BAO) and 0.30138452 → 0.30138483 (low-z BAO + Lyα); χ² changes by 0.001. Nothing moves at the precision of any quoted result. The formula of D14.4-1 is amended; its provenance rule stands.

### 9.5 Status

Registered as candidate closure CL-ε in Revision 16.1 (D16.1-10), with √6 and 5/2 as named rivals. It is not a derivation: no mechanism, and it holds at the present epoch only (section 6). What it needs next is a reason for one factor of π/2 per e-fold of the band and a reason for the epoch, or data that separate π²/4 from 5/2.

### 9.6 The coefficient needs a proof (author, 2026-10-11)

The author's remark: √6 also works, the other values are good approximations, and a proof is needed to choose. That is the state of things.

- The registry's two values (2.4586 and 2.4610) lie between √6 = 2.4495 and π²/4 = 2.4674: 0.4% above one and 0.3% below the other. The registry cannot choose.
- The data cannot choose either: Δχ² is +5.1 for √6 and +2.8 for π²/4 against DESI and Planck, a difference of 1.5σ, and 5/2 fits better than both.
- **A match of this kind is what chance gives** (`cosmology/constant_count.py`). In a fixed family of 1399 simple expressions (small fractions times 1, π, π², 1/π, √π, e, ln 2, ζ(3), the golden ratio, Catalan's constant; and square, cube and fourth roots of integers up to 40), 5 land within 0.5% of the registry where 4.7 are expected at random, among them √6 and π²/4. Twelve land within 1σ of the data's own preferred value where 11.5 are expected.

So agreement with a simple constant is not evidence for it. Only a derivation can select one.

**What a proof has to supply.**

1. A physical link between the floor and the photon bath. The corpus has none beyond the band's width; this is the missing postulate.
2. Why two powers of L.
3. The constant, as a definite sum or integral.
4. Why the bath's present temperature is the one that enters.

**What each constant would need.**

| Constant | Structure that would give it |
|---|---|
| π²/4 | A sum over the odd ladder with weights 1/n², or the variance of ln(E_u/E_g) under the corpus's weight sech 2u (section 9.1). These exist in the corpus's mathematics; the link to ε_I does not. |
| √6 | None found in the corpus for this quantity. A 6 appears in Horizon Rev1's diffusion relation D_I = r_H²/6t_R, which is three-dimensional diffusion. If the author has a reason for √6 it should be stated so it can be tested. |

**Separating them by data** needs H₀ to about 0.1 km/s/Mpc at fixed Ω_m: the two differ by 0.73% in ε_I, which is 0.25 km/s/Mpc in H₀ (67.75 against 67.90 with DESI and Planck). That is beyond the next data releases, so the proof is the shorter road.

**Registered form:** ε_I = c·L²·u_γ with c not determined; π²/4 and √6 are the two named candidates and 5/2 the data's nearest simple value.

## 10. The four things a proof must supply (author's request, 2026-10-11)

Code: `cosmology/closure_proof.py`; output `cosmology/closure_proof.json`.

### 10.1 The link between the floor and the bath

*Derived: the form of the link is forced.* The corpus's handle is E\*₀ = 2ħH_ε = 2.43×10⁻³³ eV (Rev 15.3). The energies T_γ and T_P can make are (kT_γ)^(1+n)/E_Pⁿ:

| Energy | Value | E\*₀ ÷ that |
|---|---|---|
| kT_γ | 2.349×10⁻⁴ eV | 1.0×10⁻²⁹ |
| (kT_γ)²/E_P | 4.518×10⁻³⁶ eV | 538 |
| (kT_γ)³/E_P² | 8.69×10⁻⁶⁸ eV | 2.8×10³⁴ |

- Only n = 1 works, and (kT_γ)²/E_P = ħH_γ/√(8π³/45) exactly (ratio 2.347813), where H_γ is the expansion rate the bath's own gravity would give. The link can only be gravitational.
- 2ħH_γ is already a corpus object: the dressed scale √(E\*₀² + 4ħ²H²) of Rev 9.2 when photons alone drive H. The closure says the bare scale is a multiple of the bath-dressed one.
- Equivalent event: the closure is (1 + z_b)² = √c·L, with z_b = 9.70 the redshift at which the bath's density equalled the floor's.

### 10.2 The two powers of L

*Derived.* ε_I = 3c²E\*₀²/(32πGħ²) exactly (5.479295478×10⁻¹⁰ J/m³ both ways). The floor is quadratic in its own quantum, so L² in ε_I is one power of L in E\*₀.

| How E\*₀ adds over the e-folds of the band | E\*₀ ÷ (Lᵖ·ħH_γ) |
|---|---|
| Not at all, p = 0 | 229 |
| In quadrature, p = ½ | 26.8 |
| Directly, p = 1 | 3.138 |
| p = 2 | 0.043 |

Only direct addition leaves a number of order one: E\*₀ = L × (about 3.14·ħH_γ). What remains to be shown is that the quantum is additive over the band.

### 10.3 The constant

*Reduced to one statement; not proven.* Three equivalent forms, ħ convention:

| | H_ε/(L·H_γ) | E\*₀/(L·ħH_γ) | kT_ε/(L·ħH_γ) |
|---|---|---|---|
| Rev 9 frozen | 1.56799 | 3.13597 | 0.24955 |
| Active registry | 1.56877 | 3.13754 | 0.24968 |
| c = π²/4 | 1.57080 | 3.14159 | **0.25000** |
| c = √6 | 1.56508 | 3.13017 | 0.24909 |
| c = 5/2 | 1.58114 | 3.16228 | 0.25165 |
| DESI + Planck, c = 2.52 ± 0.03 | 1.5875 | 3.1749 | 0.2527 ± 0.0015 |

- **π²/4 is exactly kT_ε = ¼·L·ħH_γ**, with kT_ε = ħH_ε/2π the floor's own horizon temperature. Each e-fold of the band adds a quarter of the bath's rate quantum to it. The ¼ is the horizon sector's (`MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §3), and with ħ at the top of the band no factor of 2π is left over.
- √6 corresponds to 0.2491 and has no such form. This is a structural reason to prefer π²/4. It is not a proof.
- The statement to prove is the additivity of §10.2 with ¼ as the weight. The data sit 1.8σ above ¼.

**A mechanism tried, and why it fails.** Let the floor's energy move across the band by diffusion in u (the corpus's J_E of PSD-5, with the Fokker–Planck form of the QM notebook), fed at the bath end and absorbed at the floor end, as D16-6 says the floor absorbs everything.

- The stationary profile is linear in u and its total is J·L²/2D: two powers of L.
- The modes of a band closed at one end and absorbing at the other are cos((2n+1)πu/2L), and the sum of their relaxation times is (4L²/π²D)·Σ1/(2n+1)²: the author's series, with the first mode carrying 8/π² = 81%.
- It would also fix the shape: M_Z = π/2L = 0.0215, a stiff map mode.
- It fails on time. Crossing the band by diffusion takes of order L²/2D e-folds of expansion, about 10⁴ for any D that gives the right coefficient, and the universe has had 73 since the Planck temperature. The stationary state is never reached.

So the series has a natural home in the corpus's transport sector, and that home cannot be the dynamics as it stands.

### 10.4 The epoch

*Derived.* For constant ε_I the closure holds at one moment. Count e-folds of expansion from photon–floor equality:

| | z_b | L_b | N since equality | N the closure requires (π²/4) |
|---|---|---|---|---|
| Rev 9 frozen | 9.7008 | 70.6581 | 2.3703 | 2.3712 |
| Active registry | 9.7035 | 70.6579 | 2.3706 | 2.3712 |

- The closure reads e^(2N) = (π/2)(L_b + N), with L_b = ¼·ln(π²ρ_Planck/15ε_I) fixed by ε_I alone; ρ_Planck/ε_I = 10^122.93.
- **As written, the closure does not fix ε_I. It fixes the epoch of observation**, to 0.07% to 0.09% in scale factor. Its coefficient is 1.62, 2.37, 2.46, 2.56, 3.59 at a = 0.9, 0.99, 1, 1.01, 1.1.
- In that form it cannot be a law. It is the coincidence of the present epoch, stated to three digits.

**Stated at an epoch the corpus defines.** The one-bit crossing, E\*₀ = (3/2)ħH with Δ = 3/5 (Rev 10.1 eq. 47; z_× = 0.2218 with ħ), is defined without reference to now. There the same form is H_× = K·L_×·H_γ,×. Because the matter density decides when the crossing happens, this constrains ε_I, Ω_m and T_γ together, which a law should.

| K | H₀, Ω_m (DESI + Planck, H₀ the only free number) | χ² above the free fit |
|---|---|---|
| 4π/9 = 1.3963 | 68.35, 0.3018 | 0.00 |
| 7/5 | 68.22, 0.3038 | +0.32 |
| Registry's value, 1.4050 | 68.03, 0.3064 | +1.75 |
| √2 | 67.70, 0.3111 | +7.27 |

- The data give K = 1.396 ± 0.007. In temperature form that is kT_ε = (0.1667 ± 0.0008)·L_×·ħH_γ,×: a sixth per e-fold at the crossing, against a quarter today.
- 4π/9 and the sixth sit on the best fit to five digits. By §9.6 that carries no weight: the best fit itself is uncertain by 0.5%, and a simple number can always be found.
- The two formulations cannot both be exact. If there is a law, it is the one at the crossing, and the quarter today is then its approximate shadow.

### 10.5 Where the proof stands

| Item | Status |
|---|---|
| 1. Link | Form forced: gravitational, through the bath's rate H_γ. Mechanism not found. |
| 2. Two powers of L | Derived from ε_I ∝ E\*₀²; reduces to additivity of E\*₀ over the band, which is not shown. |
| 3. Constant | π²/4 ⟺ a quarter per e-fold; √6 has no counterpart. Not proven. |
| 4. Epoch | Proven that today's form fixes the epoch and not ε_I. Reformulated at the crossing, where the constant is 1.396 ± 0.007 and unexplained. |

What a proof now needs is one statement: why the floor's horizon temperature gains a fixed fraction of ħH_γ for each e-fold of the band, evaluated at the crossing.

## 11. The dynamics: a quantum effect (author, 2026-10-11)

The author's decisions: register the closure at the one-bit crossing; adopt direct addition of the quantum over the band as a postulate; drop √6; and look for the dynamics as a quantum mechanical effect. Code: `cosmology/floor_dynamics.py`.

**Registered form (CL-ε).** At the crossing E\*₀ = (3/2)ħH_×, the floor obeys H_× = K·L_×·H_γ,×, equivalently E\*₀ = (3K/2)·L_×·ħH_γ,×. From DESI and Planck K = 1.396 ± 0.007. K is not derived.

### 11.1 What kind of effect it has to be

*Derived from the form of the closure.*

1. **A shift, not a fluctuation.** Energy shifts from independent virtual modes add directly. Fluctuation amplitudes add in quadrature. The closure needs direct addition (coefficient 3.14 per e-fold today, against 26.8 for quadrature, §10.2). So the floor's quantum is a level shift.
2. **A scale-free coupling.** A shift Σ|V_k|²/E_k is equal for every e-fold of k only when the coupling has no scale of its own. That is an Ohmic bath. The corpus's coarse-graining weight |L(q)|² ∝ 1/q is that measure (Jewel Rev 7.1 L377), and the horizon channel's films are Ohmic baths (`MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §2.2).
3. **It does not dilute.** A ground-state shift is not an excitation. It cannot be radiated away or redshifted, which is what the corpus asks of the floor: stationary, with constant density.

### 11.2 The known effect of this kind

*Standard (Ford, Lewis and O'Connell 1988; Weiss, Quantum Dissipative Systems); verified here.* A mode of frequency Ω with friction γ supplied by a bath of bandwidth ω_D has ground-state energy

    E₀ = (ħ/2π)·∫₀^∞ dν ln[1 + (Ω² + ν·γω_D/(ν + ω_D))/ν²] = (ħ/2π)·Σ_i λ_i·ln(ω_D/λ_i),

with −λ_i the three roots of ν³ + ω_Dν² + (Ω² + γω_D)ν + Ω²ω_D. For a wide bath it rises by **ħγ/2π for each e-fold of bandwidth**: a rate quantum per e-fold, added directly.

| Check | Result |
|---|---|
| Integral against closed form, γ/Ω = 0.1, 1, √3, 3 and ω_D/Ω = 10², 10⁴ | Agree to 10⁻⁴ or better |
| No friction | 0.500000·ħΩ, the zero-point energy |
| Rise per e-fold of ω_D at ω_D/Ω = 10⁸ | 0.015916, 0.159155, 0.275664, 0.477465, against γ/2π = 0.015915, 0.159155, 0.275664, 0.477465 |

### 11.3 The corpus already has the ingredients

*Derived.* The collective map mode obeys Φ̈ + 3HΦ̇ + ω_map²Φ = 0 (Rev 10.1). Hubble friction is Ohmic, with γ = 3H. At the one-bit crossing its decay rates are H(3/2 ∓ i√3/2) and

    E₀ = (ħH/2π)·[3·ln(ω_D/√3H) + 3 + √3π/6]:   0.4775·ħH per e-fold of bandwidth.

The constant, (3 + √3π/6)/2π = 0.6218, is confirmed numerically; the 3 comes from the root at the bath's cutoff.

One exact reading of the chosen epoch follows: the crossing condition E\*₀ = (3/2)ħH is **E\*₀ = ½ħγ**, with γ = 3H the friction on the map mode. The one-bit crossing is where the floor's quantum equals the zero-point energy of the friction rate.

### 11.4 Does it give the constant?

*No, not in either simple reading.*

| Reading | E\*₀ per e-fold of the band, in units of ħH_γ,× | Against the 2.094 ± 0.011 the closure needs |
|---|---|---|
| Friction from the bath's own rate, γ = 3H_γ,× | 0.4775 | Short by 4.39 ± 0.02 |
| Full Hubble friction 3H_×, whole band as bandwidth | 49.4 | Too large by 23.6 (about L_×/π) |
| Full Hubble friction, bandwidth of π e-folds | 2.094 | Equal by construction (it is E\*₀ = ½ħγ) |

- The effect has the right form, the right sign and the right order, and it is exact quantum mechanics. It does not by itself produce K.
- The first reading would need a friction of 13.2·H_γ,× (4π²/3 if K is 4π/9). The second would need the map mode's bath to be π e-folds wide, 4.5 bits, where the band is 105.
- So what remains to be found is which friction and which bandwidth belong to the floor's quantum.

### 11.5 Where this leaves the proof

| Part | Status |
|---|---|
| Kind of effect | Identified: a level shift from a scale-free (Ohmic) bath; three signatures match |
| Why per e-fold, why added directly, why it does not dilute | Explained by that effect |
| The epoch | The crossing is E\*₀ = ½ħγ exactly |
| The constant K | Not derived; the two simple readings miss by 4.4 below and 24 above |

## 12. Fixing the bandwidth, and what K then is (author's request, 2026-10-11)

Code: `cosmology/floor_bandwidth.py`.

### 12.1 The bandwidth

*Derived and verified.* Let the friction γ be supplied by bath oscillators between ω₁ and ω₂. Then

    E₀ = (ħ/2π)·∫₀^∞ dν ln[1 + Ω²/ν² + g(ν)/ν],   g(ν) = (2γ/π)·[arctan(ω₂/ν) − arctan(ω₁/ν)].

- For ν between ω₁ and ω₂, g → γ and the integrand is γ/ν: each e-fold of the bath contributes ħγ/2π.
- Below ω₁ the bath only changes the mode's inertia, and above ω₂ it contributes nothing that grows.

So **a bath lying wholly above the mode contributes (ħγ/2π) times its own log-width, whatever the mode's frequency.**

| γ/Ω | ω₁/Ω | L = ln(ω₂/ω₁) | E₀ | E₀ − γL/2π |
|---|---|---|---|---|
| 0.3 | 10⁴ | 5, 20, 72.83 | 0.738727, 1.454924, 3.977282 | 0.499995 each |
| 3 | 10⁴ | 5, 20, 72.83 | 2.887217, 10.049186, 35.272764 | 0.499893, 0.499889, 0.499889 |
| 3 | 10² | 5, 20, 72.83 | 2.876724, 10.038340, 35.261919 | 0.489400, 0.489044, 0.489044 |

The remainder is the mode's own zero-point energy and does not depend on L. For a bath that reaches down through the mode, the logarithm is instead cut at the mode's own rates (rise 0.477381 per e-fold against 3/2π = 0.477465).

**Consequence.** The band runs from the sky's quantum kT_γ to the Planck energy, and both lie far above the floor's rates (10⁻⁴ eV against 10⁻³³ eV). So the logarithm that enters is the band's own width, L_× = 72.83 at the crossing. It is not the whole cosmological well (140 e-folds), which would need the bath to reach down to the mode, and it is not π. The bandwidth is fixed.

### 12.2 K is then a ratio of frictions

*Derived.* If the floor's quantum is that shift, E\*₀ = (ħγ/2π)·L_×. With the registered closure E\*₀ = (3K/2)·L_×·ħH_γ,×:

    K = γ / (3π·H_γ,×).

L_× cancels. K is the friction on the floor's mode in units of the bath's rate, over 3π.

| Friction γ | K | Against 1.396 ± 0.007 |
|---|---|---|
| 3H_γ,×: Hubble friction if the bath alone drove the expansion | 1/π = 0.318 | Excluded |
| 4H_γ,×: the rate at which the bath's energy density falls | 0.424 | Excluded |
| 4π·H_γ,×, which is H_ε = L_×·H_γ,× exactly | 4/3 = 1.333 | 9σ low |
| 3H_×: the full Hubble friction at the crossing | Would need L_× = π | Inconsistent |
| What the data require | 1.396 ± 0.007 | γ = (13.16 ± 0.07)·H_γ,× = (4.39 ± 0.02) × 3H_γ,× |

**K is not derived.** The bandwidth is no longer the unknown. The unknown is one number: why the friction on the floor's mode is 4.39 times the Hubble friction the bath alone would give.

### 12.3 The other reading, closed

*Derived.* With the full Hubble friction, γ = 3H and Ω = √3H, the map mode's ground-state energy equals E\*₀ = 1.5·ħH only for a narrow bath: up to 6.30·H from zero, or 2.01 e-folds wide starting at the mode, or 3.01 e-folds centred on it. The band is 72.8 e-folds wide. So the floor's quantum is not the map mode's whole ground-state energy with the band as its bath.

### 12.4 Where the proof stands

| Part | Status |
|---|---|
| Link | Forced: the bath's own rate |
| Two powers of L | Derived, given direct addition (D16.1-9) |
| Kind of effect | Ground-state shift from a scale-free bath (D16.1-11) |
| Bandwidth | Fixed: the band's own log-width |
| Epoch | The one-bit crossing (D16.1-10) |
| K | Equals γ/(3π·H_γ,×); the friction γ is not derived |
