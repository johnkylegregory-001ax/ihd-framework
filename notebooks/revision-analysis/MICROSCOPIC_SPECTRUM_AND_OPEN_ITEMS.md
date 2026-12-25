# The microscopic spectrum, and open items N3, N6, N1, N8, N2, N12, N4

Working note, 2026-10-11. It takes the items the author asked for, in the order asked: the microscopic spectrum first, then seven of the open items listed in Revision 16 (`corpus/cosmology/rev16/`). Each section gives the derivation step by step, then the numerical check, then what is and is not settled.

Code: `ringdown/microscopic_spectrum.py`, `ringdown/open_items.py`, `ringdown/make_open_items_figure.py`. Output: `ringdown/microscopic_spectrum.json`, `ringdown/open_items.json`.

Statements are marked **derived** (from the model or the corpus's own formulas, checked numerically), **standard** (established physics, arranged for this model), **proposal** (mine, for the author to decide) or **observation** (a number noted, with no derivation behind it).

![Critical frequency, two strength laws, shape moment](ringdown/figures/open_items.png)

## 1. Summary

| Item | Outcome | Status |
|---|---|---|
| Spectrum, horizon channel | A ladder of Ohmic baths, one per bit of depth, each with the same local noise. One number, y₀, is missing. | Derived |
| Spectrum, cosmological channel | The shape is constrained: the occupied spectrum must be under about 2 bits wide. The normalisation ε_I is not fixed by anything found here. | Derived; normalisation open |
| N3, the ¼ | It equals 2π/8π: the 2π of the local temperature over the 8π of Einstein's equations. Not an independent input once the films are at the local temperature and gravity outside is general relativity. | Closed as an input; a count of states is still open |
| N6, the coincidence | Dismissed. It holds to 0.19%, only for the frequency at infinity; in the films' frame the same mode sits at 0.61, not 2.51. | Closed |
| N1, the strength y₀ | Cannot be derived from the model as adopted. Every order-one normalisation is excluded or disfavoured by the searches. A law anchored at the floor has no free number and is testable. | Open; one proposal |
| N8, spreading | The films are frozen across the sphere and the outside is not. Position survives with weight (lapse at source / lapse at viewer)². Rev2's missing threshold 1/I_H follows. | Derived |
| N2, the wave entering the horizon | The echo's energy is a fixed fraction of the energy of the up-going signal, whatever its shape. What remains is one function: the share of the merger signal that came up through the barrier. | Reduced, not closed |
| N12, parity and phase with spin | Modulus checked with spin two ways. Two candidate splits differ by 24° at spin 0.68. No candidate phase moves an echo by more than 3 ms. | Narrowed; cannot affect the searches |
| N4, the 3.98 | It is log₂ of ħω_c/kT_H with ω_c = √(2π)·κ, the same frequency as N6. The 2π is physical. The √(2π) is Planck's h in place of ħ at the top of the band. | Explained; the choice of h is the author's |

## 2. The microscopic spectrum

### 2.1 What the corpus holds

The corpus gives no form, normalisation or number for the spectrum in either channel.

- **Cosmological channel.** ε_I = Tr(Ê_A·N̂_I) with N̂_I the frequency integral of an unspecified spectral density (Rev 9.1 L253–257, L377–397). Rev 15.4 L564: PSD gate "OPEN". Rev 14.9 lists eight conditions an admitted spectrum must meet (PSD-1 to PSD-8) and forbids fabricating one. Rev 15.3 L99–107 asks for ε_I to 0.33%.
- **Horizon channel.** Horizon Rev3 L167–170 lists the encoder, the memory spectral density and the response entries as open.
- **Jewel statistics.** No document puts an occupation law into N̂_I. Later revisions call the statistical parameters unrelated to the cosmological ones (Rev 9.2 L828; Rev 14 L297–304).
- "Log-flat" in the corpus describes the weight w(q) behind the accessible fraction f = artanh Δ/L_log, never the occupation (Rev 9.1 L487; Jewel Rev 7.1 L283).

### 2.2 Horizon channel

**Derivation.** *Derived.* Start from the film rule of `LEAF_FILM_STACK.md` §2.2: between films ψ″ + k²ψ = 0; at film j, ψ is continuous and ψ′ jumps by −ik·y_j·ψ.

1. A jump in ψ′ is a delta function on the right-hand side:

       ψ″ + k²ψ = Π(k)·ψ,        Π(k; r*) = −ik · Σ_j y_j · δ(r* + d_j).

   This is the Schur form (L_GR − Π_G)G = 0 of Rev3 §12, so Π is the corpus's self-energy.
2. Rev3 (L677–687) defines the memory spectral density as J(ν) = −2·Im Σ(ν + i0). For film j:

       J_j(ν) = 2·y_j·ν.

   Each film is an Ohmic bath with no memory of its own. Passivity is y_j ≥ 0.
3. With y_j = y₀·2⁻ⁿ counted inward: J_total(ν) = 4·y₀·ν·(1 − 2⁻ᴺ).
4. Seen from outside, the memory is geometric: K(t) = y₀·Σ 2⁻ⁿ·δ(t − 2na), a = ln 2/κ. Its moments are M_n = y₀(2a)ⁿ·Σ nⁿ·2⁻ⁿ.
5. A film that dissipates must fluctuate. Every film is at T_H in terms of frequency at infinity, so the noise it feeds the wave is

       S_j(ν) = ħ·J_j(ν)·[n(ν) + ½],        n(ν) = 1/(e^(2πν/κ) − 1).

   For ν ≪ κ this is 2·y_j·kT_H, white Johnson noise. In local units it is 2·y_j·kT_j.

| Check | Result |
|---|---|
| Σ y_j / y₀ for 28 films | 1.999999993 = 2(1 − 2⁻²⁸) |
| Rev3's clock ratios M_(n+1)/((n+1)M_n), times κ | 1.386, 2.079, 2.002, 1.999, 2.000, …, tending to 2 (the memory time 2/κ) |
| Exact stack against −S/2, S = y₀/(1 − 2^(2ik/κ − 1)) | Differs by 1% at y₀ = 0.01, 9% at 0.1, 23% at 0.3: first order in y₀ |
| y·T on films at 2⁰, 2¹, 2¹³, 2²⁷ Planck lengths (GW250114 remnant) | 1.6800×10²³ K × y₀ on each |

**Result.** The horizon channel's spectrum is fixed up to one number:

- positions: one film per bit of depth, at heights 2ʲ Planck lengths;
- dissipation: Ohmic, strength y_j;
- noise: thermal at the local temperature, with y_j·T_j the same on every film;
- everything seen from outside (structure factor, poles, clocks, emission) follows from these.

The missing number is y₀ (section 5).

Rev3's characterisation theorem (§26) says the clock ratios are all equal only for an exponential kernel. The stack's ratios are not all equal (1.39, 2.08, then 2.00): its kernel is a discrete comb, exponential only on average. That is a small, checkable difference from the single-pole kernel of Rev 14.7.

### 2.3 Cosmological channel

**Derivation.** *Derived from the corpus's formulas.* Rev 9.1: A(u) = 2r·cosh 2u with r = ħH/E\*; dε_I = E\*·√A·dn_I; dn_I = n_I(u)·du/L_log. Rev 10.1: M_Z = 2r·I₋/I₊, I± = ∫A^(±½)·n_I du.

1. Since 2r/A = sech 2u,

       M_Z = ∫ sech(2u)·√A·n_I du / ∫ √A·n_I du.

   It is the energy-weighted mean of sech 2u. It depends on the shape of n_I only.
2. Number-flat over the whole support (n_I constant, |u| ≤ L/2): I₊ → 2√r·e^(L/2), I₋ → B(¼,½)/(2√(2r)), so M_Z → 1.85·e^(−L/2).
3. Energy-flat (n_I ∝ 1/√A): M_Z = (1/L)∫ sech 2u du = π/(2L).

| Shape of n_I(u) | M_Z | ω_map / H₀ |
|---|---|---|
| Number-flat, whole support | 1.6×10⁻¹⁶ | 1.4×10⁸ |
| Energy-flat, whole support | 0.0212 = π/2L | 12.6 |
| Number-flat, accessible band only | 0.912 | 1.92 |
| Balance mode only | 1 | 1.83 |

Closed forms against quadrature: I₋ = 2.403319 both ways; I₊ = 1.761250×10¹⁶ both ways. Inputs: active registry, H₀ = 67.8134755, α_I = 0.70579199495, so r = 0.595157 and Δ₀ = 0.6432434.

**Results.**

- **The occupied spectrum must be narrow.** The corpus's stress-test value M_Z = 0.8 (Rev 10.1 L1223) needs a number-flat half-width of 0.62 in u: under 2 bits in all, against a support of 106.7 bits. A spectrum that fills the support freezes the response sector (right panel of the figure). PSD-4 asks only for 0 < M_Z ≤ 1, which every shape passes, so this is a stronger statement than the gate.
- **The log-flat weight cannot be the occupation.** If n_I were the weight w(q), M_Z would be 1.6×10⁻¹⁶. The corpus never equates them; this shows they cannot be equated.
- **Identity 1.** For the Hubble sphere, k·T·S/V = 7.763329×10⁻¹⁰ J/m³, which is ρ_c0 to seven digits (T = ħH/2πk, S = π(c/H)²/ℓ_P²). So ε_I = α_I × the horizon's heat per unit volume. *Standard.* It means fixing ε_I is fixing one number, the depth of the cosmological well: 202.64 bits for the floor alone, 202.39 with today's H₀.
- **Identity 2.** artanh(3/5) = ln 2 exactly, and Δ = 3/5 is E\*₀ = (3/2)ħH. That is the corpus's own crossing at z = 0.2219818 (Rev 10.1 eq. 47). **At that epoch the accessible band is exactly one bit wide.** Today it is 1.10 bits. *Derived; exact.*

**The normalisation is not fixed.** Nothing found here gives ε_I without H₀. That is the problem of predicting the dark-energy density, and the corpus's own rule (Rev 15.4 L474) is that the spectrum must be specified first and compared afterwards.

**An observation, not a result.** ε_I/(L_log²·u_γ) = 2.398 with the Rev 9 value of ε_I and 2.400 with the active registry, where u_γ = 4.1747×10⁻¹⁴ J/m³ is the energy density of the cosmic background. Nearby: 12/5 and 2ζ(3) = 2.404.

- It moves to 2.37 at H₀ = 67.4 and 2.78 at H₀ = 73.0, so it restates H₀ ≈ 67.8.
- It can hold at one epoch only: ε_I is constant and u_γ falls as the fourth power of the scale factor.
- I found it after seeing the target, among several forms tried. By the corpus's provenance rule (PSD-7) it could not count as a prediction even if adopted.

**If the cosmological horizon carried a film stack** (*proposal, not adopted*): 96 films, between the floor at 202.4 bits and the end of the band at 106.7.

## 3. N3: the ¼

**Derivation.** *Standard, arranged for the films.* Take any sheet at proper height h above the horizon, lapse α = κh.

1. Its temperature (author's decision 4, seen locally): T = ħκ/(2πk·α). This carries the 2π.
2. Einstein's equations at a sheet give the stretched horizon a surface pressure p = κ/(8πG·α) and no surface energy density when the horizon is stationary (the membrane of Thorne, Price and Macdonald; the same junction condition that gives the film rule). This carries the 8π. It is available because the author fixed gravity outside as general relativity (decision 9).
3. A sheet in equilibrium obeys the Euler relation, energy density + p = T·s. So

       s/k = p/(kT) = [κ/(8πGα)]·[2πα/(ħκ)] = 1/(4Għ) = 1/(4ℓ_P²).

The height cancels. Every film and the floor give the same value, and ¼ = 2π/8π.

| Check | Result |
|---|---|
| p/T at α = 10⁻³, 10⁻²⁰, 2⁻¹³⁴·³¹, for spins 0, 0.68, 0.95 | 0.250000000000 in every case |
| T·S against p·A = κA/8π, spins 0, 0.3, 0.68, 0.95 | Equal to nine digits; Smarr's sum 2TS + 2ΩJ = 1.000000000 |
| Floor viscosity over entropy, (1/16π)/(¼) | 0.079577472 = 1/4π |

**What it settles.**

- Given decisions 4 and 9, decision 3 follows. N3 is not a separate input.
- Three of the author's decisions are one package: the floor absorbs everything (viscosity 1/16πG), it holds ¼ nat per cell, and their ratio is ħ/4πk.
- This is Bekenstein and Hawking's logic in local form; Jacobson (1995) ran it the other way to obtain Einstein's equations. It is not a new derivation of the area law.

**What stays open.** A count of states: why a floor cell has e^(1/4) of them. The corpus says the same about G (Rev 10.1 L1766): the identity G = c³/(4ħρ_I^H) rewrites ℓ_P and does not derive it.

## 4. N6: the coincidence ω₂₂₀/κ ≈ √(2π)

**Derivation.** *Derived.*

1. A wave of horizon-frame frequency k has local frequency k/α at height h, so its local wavelength is λ = 2πα/k = (2πκ/k)·h. The ratio λ/h is the same at every height.
2. The corpus's top energy √(2π)·kT_P equals √(hc⁵/G), the Planck energy built with h instead of ħ (4.903170×10⁹ J against 4.903169×10⁹). Its wavelength is √(hG/c³) = √(2π)·ℓ_P.
3. So a wave reaches the top of the band exactly at the floor, h = ℓ_P, when 2πκ/k = √(2π):

       k = ω_c ≡ √(2π)·κ,        ħω_c = (2π)^(3/2)·kT_H = 15.75·kT_H.

Below ω_c a wave stays inside the band all the way to the floor. Above it, the wave leaves the band above the floor.

**The numbers.**

| Mode | ω/κ, spin 0 | ω/κ, spin 0.6864 (frequency at infinity) | k/κ, spin 0.6864 (films' frame) | Largest k/κ at any spin |
|---|---|---|---|---|
| 220 | 1.495 | 2.5019 | 0.614 | 1.495 |
| 221 | 1.387 | 2.446 | 0.558 | 1.387 |
| 330 | 2.398 | 3.966 | 1.134 | 2.398 |
| 440 | 3.237 | 5.372 | 1.596 | 3.237 |

- With the frequency at infinity, the 220 mode crosses √(2π) = 2.5066 at spin 0.68763. The remnant of an equal-mass, non-spinning merger has spin 0.68642. It is short by 0.189% in frequency, 0.0012 in spin. Both inputs are known to five digits, so this is not an identity.
- The films sit in the frame turning with the horizon (`LEAF_FILM_STACK.md` §2.2), where the frequency is k = ω − mΩ_H. There the 220 mode has k/κ = 0.614 at this spin and never exceeds 1.495. In the frame the model uses, there is no coincidence.
- Over this project a few dozen ratios have been compared with simple constants. One within 0.2% is expected.

**Verdict.** Dismiss it. Keep ω_c as a defined scale: in the films' frame the 220, 221 and 330 modes stay inside the band down to the floor at every spin, and 440 leaves it above the floor only for spins below 0.28 (left panel of the figure).

## 5. N1: the strength y₀

### 5.1 It cannot be derived from the model as adopted

*Derived.* Under the halving rule y_j = y₀·2⁻ⁿ:

| Result of the model | Dependence on y₀ |
|---|---|
| Film positions, delay, pulse spacing, comb teeth | None |
| Poles of S(k), memory time 2/κ, clock ratios | None: S is y₀ times a fixed function |
| Thermal balance (Kirchhoff), heat ledger, first law | Hold for every y₀ ≥ 0 |
| Passivity | y₀ ≥ 0 |
| Echo size, returned light, comb contrast | Grow with y₀ |

Every structural statement is either independent of y₀ or true for all of it. A derivation needs one more input.

### 5.2 What the model's ingredients do bound

*Derived, given one assumption.* The floor has viscosity η_H and entropy ¼ per cell, ratio ħ/4πk (section 3). If no film does better than the floor, η_j/s_j ≥ ħ/4πk, then s_j ≤ y_j/(4ℓ_P²), and summing the halving series:

    entropy held in the films ≤ 2·y₀·I_H.

In the corpus's notation (Rev 13.2 L165: S_H = (k/ℓ_P²)∫[¼ + δΣ_A]dA) that is δΣ_A ≤ y₀/2. It ties the one open horizon term the corpus names to y₀.

### 5.3 Natural normalisations, against the searches

| Normalisation of the adopted law | y₀ | Light returned | Against the data |
|---|---|---|---|
| The films' total strength equals the floor's, Σy = 1 | 0.50 | 4.6% | Above the seven-merger limits (0.09 to 0.29) and both light limits (0.16, 0.42); at the edge of the cautious 0.54 |
| Unit strength where the sky's quantum tops the band | 0.59 | 6.0% | Above all of them |
| The films absorb half of what passes (one bit of two) | 0.41 | 3.4% | Above the seven-merger limits; just under the light limit for a spread source |
| One film at its largest possible absorption | 2.0 | 26% | Excluded by all |
| The stack scrambles exactly at the bound (`LEAF_FILM_STACK.md` §14) | → 0 | → 0 | Allowed, and unobservable |

Every order-one normalisation is excluded or disfavoured. If the halving rule stands, y₀ is small and remains a free number, and by the corpus's ladder the echo stays a candidate signature (H2).

### 5.4 A law with no free number

*Proposal. It replaces the author's halving rule and is the author's to accept or reject.*

The floor has y = 1 (it absorbs everything) and, per unit area, 4ʲ times the cells of the film at height 2ʲ Planck lengths (`ENCODER_SCRAMBLING.md` §3). If each cell on any film dissipates as much as one floor cell:

    y_j = 4⁻ʲ   for j ≥ 1,        Σ y_j = 1/3.

The strength is anchored at the floor, where it is known, instead of at the top, where it is not. The stack is then strongest at the bottom.

| For the GW250114 remnant | Cells law | Adopted stack |
|---|---|---|
| Free parameters | None | y₀ |
| Reflectivity | 0.08 to 0.14; 0.122 at the 220 mode | Set by y₀ |
| Echo delay | 869.3 GM/c³ = 292.6 ms | 698.9 GM/c³ = 235.3 ms |
| Echo peak over signal peak, source from the strain peak | 0.076, at 294 ms | The same energy at y₀ = 0.19 |
| Light returned, broadband | 1.14% | Set by y₀ |
| Outermost film | y = 5.6×10⁻¹⁷ | y₀ |

- **Gravitational waves: not yet tested.** Its echo falls at 292.6 ms, outside the window the seven-merger search scanned (236 ± 9.4 ms; middle panel of the figure). Its size lies between that search's limits for the "peak" source (0.13) and the "late" source (0.29). A third search would be informative, and would be decisive only once N2 is settled.
- **Light: tested, with the outcome hanging on the source's geometry.** The Cyg X-1 scan covered delays of 0.11 to 2.6 s; the cells law's delay there is 0.16 to 0.72 s. The limit is 0.72%. The law is excluded if the X-ray source is compact and inside the capture cone (1.14% expected) and allowed if it is spread at 5 GM/c² (0.23% expected). So N11 decides it. *(Corrected 2026-10-12: a compact source at 5 GM/c² gives 0.37%, under the limit, so light does not exclude the law; see `RETURNED_LIGHT_CYGX1.md`.)*
- **Cost.** If every film cell also held ¼ nat the total would be 4/3 of the area law. In this law the films dissipate and do not store; the floor keeps all the information.
- **The encoder.** The returned train grows fourfold from pulse to pulse and ends at the floor's round trip, the reverse of the halving train. A reflector about a Planck length above the horizon is the setting of the echo searches of Abedi, Dykaar and Afshordi (2017); the delay here is of the same kind, and here the size would be fixed.

## 6. N8: spreading across the horizon

**Derivation.** *Standard physics; the reading with a floor is derived.*

1. *A source falling past a film.* Near the horizon, static observers are accelerated observers in flat space and a freely falling charge is a charge at rest. On the film at height h, at the film's time t after the charge passes, the normal field is Coulomb's law at X = h·cosh κt:

       σ(ρ, t) ∝ X/(X² + ρ²)^(3/2).

   The image is a patch of half-width 0.766·h·cosh κt whose peak falls as 1/cosh²κt. In terms of the depth z the charge has reached: radius about h²/z, contrast about (z/h)².
2. *A source at rest below.* For static multipoles on a non-spinning hole, (r²R′)′ = ℓ(ℓ+1)·R/(1 − 2M/r). At the horizon the exponents are 0 and 1; the regular solution is g_ℓ = (r − 2M)·P_ℓ′(r/M − 1). A charge at r₀ shows the outside a multipole ∝ g_ℓ(r₀) ∝ r₀ − 2M ∝ α₀². For ℓ = 1 it is exact: the dipole seen outside is q·(r₀ − 2M).

Both give one law: **the part of the image that still says where the source is has weight (lapse at the source / lapse at the viewer)².**

With the floor, the fall stops at one Planck length:

| Seen from | Patch radius of one floor deposit | Contrast |
|---|---|---|
| Film at 2¹ ℓ_P | 1 of its own cells | ¼ |
| Film at 2¹³ ℓ_P | 4100 cells | 1.5×10⁻⁸ |
| Outermost film, 2²⁷ ℓ_P | 6.7×10⁷ cells; 1.5×10⁻¹⁹ m | 5.6×10⁻¹⁷ |
| Any height above √(ℓ_P·r_H) = 1.6×10⁻¹⁵ m (2⁶⁶·⁴ ℓ_P) | The whole sphere | |
| Outside | The whole sphere | (κℓ_P)² = 1.36×10⁻⁸¹ |

| Check | Result |
|---|---|
| g_ℓ/(r − 2M) near the horizon, ℓ = 1 to 4 | Tends to 1; equals (r − 2M)·P_ℓ′ to 10⁻⁶ out to r = 12M |
| Patch peak against 1/cosh²κt; half-width against 0.766·h·cosh κt | Agree to three digits at κt = 0, 1, 3, 6 |
| (κℓ_P)²·I_H | 0.4872 = 2πr₊κ² at spin 0.68; π/4 without spin |
| Fall to the floor, n_floor·ln 2/κ | 440.1 GM/c³; ln(I_H)/2κ = 438.4 |

**Results.**

- **Each film loses two bits of position per step.** The contrast falls by ¼ per film, the same 4ʲ as the tree of cells.
- **The films are frozen and the outside is not.** On every film of the stack a deposit stays within a patch far smaller than the horizon. Above about a femtometre it covers the sphere. This corrects `ENCODER_SCRAMBLING.md` §3, which was right about transport inside a film and silent on the field outside.
- **Rev2's threshold is derived.** Rev2 eq. 123 needed an independent reason for the resolution ε ∼ 1/I_H before the scrambling time could be written t_R·ln I_H. The position of one floor cell shows outside with weight (κℓ_P)² = (π/4)/I_H without spin and 0.487/I_H for the remnant. The time to reach it is the fall to the floor, half the scrambling time; the return is the other half.

The gravitational case follows the same exponent argument. Only the electric case was checked numerically.

## 7. N2: the wave entering the horizon after a merger

**What is exact.** *Derived.* The wave that comes up through the barrier and is seen far away as Z(ω) sends R_bh/T × Z back down to the horizon (Ma et al. 2022). A stack of reflectivity ρ returns it and the barrier passes T of that:

    first echo = ρ(k)·R_bh(ω)·Z(ω).

The barrier's transmission cancels. At a mode's own complex frequency R_bh/T is the mode's horizon-to-infinity ratio, so for the settled ringdown the relation is exact.

**What I tried to prove, and could not.** R_bh has a pole at the mode frequency and so does a mode's own spectrum. A double pole gives an echo of the form (B + c·t)·e^(−iω_Q t), with c fixed by the measured mode and B by the unknown early history. If that were the whole echo, part of it would be guaranteed whatever happened at merger, and the same mode switched on at 0, 10 and 20 would obey e₀ = 2e₁₀ − e₂₀.

| Experiment | Result |
|---|---|
| \|e₀ − (2e₁₀ − e₂₀)\| / \|e₀\|, from 60 to 280 after the echo begins | 1.27; the argument predicts 0 |
| The same settled mode reached by rises of 6, 12, 24, 48: echo energy over source energy | 1.00, 1.05, 1.06, 0.99 |
| Simulated waveform started at formation, at the peak, 10 later: echo amplitude | 1.31, 1.00, 0.52 |

**Why it failed.** The argument needs every other time scale to be shorter than the mode's. The stack's memory decays at κ/2 = 0.106 and the mode at 0.082. Each of the 28 films returns a prompt copy of whatever arrived, and those copies fade about as slowly as the mode. The response to how the wave turned on never dies away under the mode.

**What is true instead.** *Derived from the experiment.* The echo's energy is a fixed fraction of the energy of the up-going signal, to 6%, whatever its shape. The echo is an image of the whole up-going signal, and the loudest part of that is the merger.

**What remains.** One function: the share w(t) of the signal seen at infinity that came up through the barrier, as the merger proceeds. The three starts used in the searches are three guesses at it, spanning 0.52 to 1.31 in amplitude. The simulation's horizon favours the larger end: at formation it takes up 8.7 times what the dominant mode alone gives (`ECHO_SEARCH_V2.md` §3). Closing it needs the shear on the simulated horizon, which the public catalogue does not carry.

## 8. N12: the parity factor and the common phase, with spin

**Derivation.** *Standard; the open point is stated.* Without spin the two parities' reflectivities differ by −(24 − 12iω)/(24 + 12iω). With spin, Chandrasekhar's Starobinsky constant is 𝒞 = Γ₁ + iΓ₂, and the two polarisation states of one perturbation are the two signs of Γ₁. Their ratio is −(Γ₁ − i|Γ₂|)/(Γ₁ + i|Γ₂|), a pure phase when Γ₁ is real. Two pairs (Γ₁, Γ₂) square-sum to |𝒞|² and both reduce to (24, 12ω) without spin:

- the split by polarisation of the metric, used in `LEAF_FILM_STACK.md` §11: (𝒟, 12ω), with 𝒟² = |𝒞|² − 144ω²;
- the split from Chandrasekhar's transformation of the radial equation: (K, 2ωκ₂), with K = λ(λ+2) − 12α²ω² and α² = a² − am/ω.

| Spin | \|𝒞\|² | K² + 4ω²κ₂² | Phase, first split | Phase, second split |
|---|---|---|---|---|
| 0 | 596.1068 | 596.1068 | 158.83° | 158.83° |
| 0.3 | 435.7551 | 435.7551 | 152.09° | 133.48° |
| 0.68 | 256.4911 | 256.4911 | 133.77° | 109.52° |
| 0.9 | 171.6526 | 171.6526 | 104.08° | 102.74° |

**Checks with spin.**

- The two formulas for |𝒞|² come from different sources and agree to seven digits at every spin.
- Energy conservation, g·|R_bh|² = 1 − greybody, holds to 1.5×10⁻⁴ (median) for spins 0.64 to 0.72, and to 1.5% everywhere more than 0.03 from the horizon's rotation frequency.
- **A weakness found.** At the one grid point nearest the rotation frequency the same check fails by 3% to 15%. The conversion is 0/0 there. It touches one frequency in the search template.
- The parity factor has unit modulus to 10⁻¹⁶ across the band at every cached spin.

**What is not settled.** The two splits are 24° apart at spin 0.68. Choosing between them needs the film condition written for the metric with spin, which I have not done.

**How far any of this can move an echo.** A phase φ(ω) on the first echo shifts it in time by dφ/dω and changes nothing else at first order.

| Phase | Slope at spin 0.68 | For GW250114 |
|---|---|---|
| First split | −2.07 GM/c³ | 0.70 ms |
| Second split | −1.35 | 0.45 ms |
| Sasaki–Nakamura horizon constants (the scale of the common phase) | −8.65 | 2.9 ms |

The searches scanned ±9.4 ms and ±12 ms and fitted a free complex factor. N12 cannot change either result. It matters only for the phase of one echo relative to the next.

## 9. N4: the offset 3.98 in the film count

*Derived; see section 4 for ω_c.* Films exist when the sky's quantum leaves the band above the floor, kT_sky > ħω_c, and

    films = ⌈log₂(kT_sky / ħω_c)⌉ = ⌈log₂(T_sky/T_H) − 3.977⌉,        3.977 = 2.651 + 1.326.

- **2.651 = log₂ 2π** is the temperature, T_H = ħκ/2πk. It is physical and tied to the ¼ by section 3.
- **1.326 = log₂ √(2π)** is the corpus's top energy, √(2π)·kT_P = √(hc⁵/G). The corpus states it and never derives it (Rev 9 L1950–1991; Rev 14.4 fixes its provenance, not its form).
- In wavelengths the band reads simply: L_log = ln(λ_thermal/√(hG/c³)), with λ_thermal = hc/kT_γ = 5.279 mm. That gives 73.947407 against the corpus's 73.947406. The band runs over every wavelength from the sky's thermal wavelength down to the Planck length, both written with h.
- The floor is at ℓ_P written with ħ. So the model mixes the two conventions: the shortest wavelength in the band is √(2π) = 2.507 floor heights.

| Top of the band | Films (GW250114 remnant) | Outermost film | Delay |
|---|---|---|---|
| √(hc⁵/G), as in the corpus | 28 | 107.31 bits | 698.86 GM/c³ = 235.3 ms |
| √(ħc⁵/G) | 30 | 105.31 bits | 685.75 GM/c³ = 230.8 ms |

The difference is 4.4 ms, two bits of depth. Both searches scanned wider than that, so their results hold for either choice.

## 10. Decisions for the author

| # | Question | My recommendation | Author, 2026-10-11 |
|---|---|---|---|
| 1 | Strength law: keep halving inward with y₀ free, or adopt the cells law y_j = 4⁻ʲ from the floor? | Carry both. Keep the adopted law as the registered model, and register the cells law as a second candidate with its own predeclared tests, since it has no free number. | **Carry both.** |
| 2 | If the cells law is carried: run a third echo search at its delay (292.6 ms for GW250114), with a contract frozen first? | Yes. The strain is already downloaded. Disclose that the first search's wide scan covered this delay for GW250114 with the old template. | **Go ahead.** Done: `ECHO_SEARCH_V3.md`. No echo; the cells law is excluded for three of the four sources. |
| 3 | The h or the ħ at the top of the band? | Keep the corpus's h and record it as a convention; the data cannot tell them apart yet. | **ħ.** The band is ln(T_P/T_γ) = 73.0285 wide; ω_c = κ; films = ⌈log₂(T_sky/T_H) − 2.65⌉; 30 for the GW250114 remnant, onset 4.4 ms earlier. See `NORMALISATION.md` §7 for the effect on the corpus's L_log. |
| 4 | Record ε_I ≈ (12/5)·L_log²·u_γ? | As an observation only. Do not use it as a closure. | **Yes, as an observation.** With ħ the number is 2.459 to 2.461; see `NORMALISATION.md`. |
| 5 | Does the cosmological horizon carry a film stack? | Leave open; nothing here needs it. | **Open.** |
| 6 | Accept the reading that the films dissipate and the floor stores (so δΣ_A ≤ y₀/2)? | Yes; it is what decisions 2 and 3 already imply. | **Yes.** |

## 11. Limits of this note

- Sections 3, 6 and the exact part of 7 are standard physics arranged for the film model. They close or reduce open items; they are not new physics.
- The cells law is one of several laws that could be anchored at the floor. It is the one that follows from the tree of cells.
- N8 was checked numerically for electric multipoles without spin only.
- N2 and N12 are not closed.
- The energy check of section 8 shows the kernel is inaccurate at one frequency. The searches' templates were built with it; the effect on the limits was not computed and should be small, since it is one grid point in 131.
- These results are recorded in Revision 16.1 (`corpus/cosmology/rev16/`), which gives the status of items N1 to N12.
