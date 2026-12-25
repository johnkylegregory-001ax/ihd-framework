# Horizon response: where it acts, and how it maps to a spinning hole

Working note, 2026-10-10. It addresses two open items: whether the reflecting layer implies echoes, and how the horizon response is defined on a Kerr black hole (gate K-HR of Rev 14.8).

Sources: Rev 14.7, Rev 14.8, horizon sector Rev2 and Rev3. Code: `ringdown/layer.py`, `ringdown/wall_evolution.py`, `ringdown/layer_bound.py`. Units G = c = M = 1 unless stated; time dependence e^(−iωt); r* is the tortoise coordinate of Rev 14.7, r* = r + 2 ln(r/2 − 1).

Statements marked **derived** follow from the corpus's equations plus standard general relativity and are checked numerically here. Statements marked **proposal** are mine and need the author's decision.

## 1. Results

1. **The reflectivity of Rev 14.7 is not an invariant.** It is tied to the origin of r*. A layer at depth d (at r* = −d) with local reflectivity r acts as R = r·e^(2iωd). At the ringdown frequency this multiplies the magnitude by e^(2|Im ω|d) and turns the phase by 2·Re(ω)·d. *Derived.*
2. **A response confined to the horizon leaf has no effect outside.** The pole-shift formula of Rev3 §20 has no limit as the support approaches the leaf. The corpus must give the response a support outside the horizon. *Derived.*
3. **A layer close to the horizon produces echoes, not a shifted ringdown.** The signal is exactly the black-hole signal until light has travelled to the layer and back, a delay 2d. *Derived, shown in the time domain.*
4. **Outside, a memory time and a depth profile are the same thing.** The single-pole kernel R₀/(1 − iωτ) is reproduced exactly by a memoryless response spread over depth with weight e^(−2d/τ). *Derived.*
5. **The slow "kernel mode" is not excited at an observable level.** No e^(−t/τ) term appears in the evolved waveform. *Shown numerically for the Schwarzschild prototype.*
6. **The two parity sectors do not shift together.** Any parity-blind horizon response moves the even and odd modes by amounts whose ratio is ±(24 − 12iω)/(24 + 12iω) = ±0.918∠−21.2° for ℓ = 2. *Derived.*
7. **The observed 220 mode is even parity** for mergers without precession. Rev 14.7 and this repository computed the odd-parity coefficient.
8. **A Kerr channel map is proposed** in section 7. Channels, frequency argument and depth factor are fixed; one spin-dependent phase is still open.

The author has since chosen a thin layer with membrane coupling and a memory time in units of GM/c³ (section 9), so the prediction is echoes.

## 2. What the reflectivity of Rev 14.7 refers to

Rev 14.7 imposes ψ → e^(−iωr*) + R·e^(+iωr*) at the horizon. Shifting the origin of r* by c changes R to R·e^(−2iωc), so R has meaning only together with a reference point.

The numbers of Rev 14.7 correspond to the reference point r* = 0, which is r = 2.557. That is inside the potential barrier (the potential there is 0.122, against a maximum of 0.151 at r = 3.28), not near the horizon.

Read as a condition at the horizon, the same boundary condition is acausal: the reflected wave at r* = −d would leave 2d before the incident wave arrives. The causality check K1 of Rev 14.7 tests that the kernel vanishes for t < 0. It does not test this.

A physical layer at r* = −d, where the potential is negligible, has

    R(ω) = r(ω) · e^(2iωd),          δω = D · r(ω₀) · e^(2iω₀d)   to first order.

| Depth d | \|R/r\| at the 220 frequency | Layer against the formula above | First-order map against the exact root, at \|R\| = 0.01 |
|---|---|---|---|
| 10 | 5.9 | differs (potential not yet negligible) | 2.5% |
| 20 | 35 | 7% | 4.3% |
| 30 | 208 | 0.3% | 6.2% |
| 40 | 1233 | 0.01% | 8.3% |
| 50 | 7304 | 0.0005% | 9.9% |

Two consequences:

- **Direction.** The phase turns by 0.75 radians per unit depth (0.26 at spin 0.68). Whether a positive reflectivity raises the frequency or lengthens the ringing depends on depth. The statements "a reflective horizon rings longer" (Rev 14.7, V5) and "with spin near 0.7 it shortens the ringing" (`README.md` §5.1) hold at the reference depth only.
- **Linearity.** The first-order map fails when 2d·|δω| approaches 1, which happens sooner the deeper the layer.

## 3. A response on the leaf itself cannot be seen

Horizon sector Rev2 §2.2 places the response on "a quasi-local marginal horizon leaf". For a stationary hole that leaf is the horizon, at d → ∞.

- In the time domain, nothing reflected there returns in finite time. During the ringdown the marginal surface lies on or inside the event horizon, so the same holds.
- In the frequency domain, the numerator of the Rev3 §20 formula, δω = ⟨ψ_L|Π|ψ_R⟩ / ⟨ψ_L|∂_ω L|ψ_R⟩, grows as e^(2|Im ω|d) and has no limit. The pole positions become infinitely sensitive while the waveform at any finite time does not change.

So the programme of Rev3 ("a derived nonzero Π would move real gravitational QNM poles") needs one more ingredient: the radial support of the response. In the corpus's terms this is the support projector Π_H, which Rev3 lists as open.

| Option | Support | What is observed | Data that test it |
|---|---|---|---|
| A | Smooth profile reaching the barrier region (scale of order M) | Shifted ringdown. The Rev 14.7 analysis survives, with the profile supplying the "memory". | Ringdown spectroscopy (limits in section 8) |
| B | Thin layer a microscopic distance outside the leaf | Unchanged prompt ringdown, then echoes after 2d | Echo searches |
| C | Strictly on the leaf | Nothing | None |

For option B at one Planck length, d ≈ κ⁻¹·ln(M/ℓ_P), with κ the surface gravity. For the GW250114 remnant (about 63 solar masses, spin 0.68, κ⁻¹ = 4.73) the delay 2d is about 870 GM/c³, or 0.27 seconds. *Proposal, not in the corpus:* this delay equals κ⁻¹·ln I_H to within a few GM/c³, where I_H is the horizon information of Rev2. The logarithmic law that Rev3 retired as a scrambling time would return as an echo delay, with the surface-gravity clock (4 GM/c³ without spin) in place of the ringdown clock (11.24).

## 4. Memory time and depth profile

For a weak self-energy δV(r*) in the wave equation, first-order perturbation theory gives

    δω = ∫ δV · ψ_in · ψ_up dr* / (2iω · P′)  =  D · R_eff,
    R_eff = (1/2iω) ∫ δV(r*) e^(−2iωr*) dr*      where the potential is negligible.

R_eff is the Fourier–Laplace transform of the depth profile. An exponential profile, δV ∝ e^(2r*/τ), gives exactly the factor 1/(1 − iωτ). Solving the perturbed mode equation directly reproduces this to 0.06% for τ from 3 to 10.

Hence the response seen from outside factorises:

    R_eff(ω) = coupling(ω) × intrinsic memory(ω) × support form factor(2ω).

The single-pole kernel of Rev 14.7 cannot tell the last two apart. Near the horizon e^(2r*/τ) is a power of the lapse α: weight ∝ α^p with p = 2/(κτ). A memory time τ = 1/κ corresponds to weight α², and τ = 2/κ to weight α.

*Proposal:* if accessibility is weighted by a fixed power of the redshift, the memory time is not an independent clock. It is τ = 2/(pκ), and the convergence condition τ < 11.24 of Rev 14.7 becomes p > 0.71.

## 5. Time-domain check

`wall_evolution.py` evolves the ℓ = 2 Regge–Wheeler equation from an ingoing pulse, with the layer as a boundary. The boundary scheme reproduces exact flat-space reflection with a memory kernel to 0.3%.

![Layer evolution](ringdown/figures/layer_evolution.png)

| Test | Result |
|---|---|
| Layer at depth 10, 20, 40, 80, reflectivity 0.05 | First echo begins 16.9, 36.9, 76.8, 156.8 after the direct signal (2d less the pulse rise time) |
| Signal before light can return | Identical to the same boundary made absorbing, to 10⁻¹² |
| Echo size | 0.118 of the primary peak for this pulse (depends on the source) |
| Memory kernel, τ = 20 and 40, R₀ = 0.1, depth 10 | Late difference from the black hole decays with e-folding time 12.6, not τ |
| Slow e^(−t/τ) term | Below 2×10⁻⁶ of the peak for τ = 20, below 2×10⁻¹⁰ for τ = 40 |
| Smooth bump near the barrier (option A), amplitude 0.002 | Shift fitted to the waveform 0.00078 + 0.00081i; mode equation gives 0.00081 + 0.00081i |

On the kernel mode (Rev 14.7 §5, Rev 14.8 C-36): the root near ω = −i/τ lies on the negative imaginary axis, which is the branch cut of the Schwarzschild response. A slowly varying field of rate 1/τ must cross the barrier twice, and the barrier passes low frequencies as (M/τ)^(ℓ+1) each way. An amplitude of order R₀·(M/τ)⁶ is consistent with the bounds above; this estimate is a heuristic. For the prototype there is no window in which the slow exponential leads.

## 6. Parity

The membrane boundary conditions of Maggio, Buoninfante, Mazumdar and Pani (arXiv:2006.14628), in the limit where the membrane approaches the horizon, are

    odd  (Regge–Wheeler):  ψ′ = −iω ψ · (η_H/η)
    even (Zerilli):        ψ′ = −iω ψ · (η/η_H)

with η the shear viscosity and η_H = 1/16π its black-hole value. The bulk viscosity drops out in this limit. With η = η_H(1 + y), the local reflectivities are r_odd = +y/(2 + y) and r_even = −y/(2 + y).

The two master functions are related at the horizon by Chandrasekhar's transformation, which gives D_even = D_odd·(24 − 12iω)/(24 + 12iω). Computed independently: D_odd = 0.092851 + 0.003453i, D_even = 0.080576 − 0.027863i, and the ratio matches the formula to 8 digits.

| Coupling | Even shift / odd shift | Check |
|---|---|---|
| Membrane: the response acts as extra shear viscosity | −(24 − 12iω)/(24 + 12iω) = −0.8555 + 0.3319i | Exact layer roots give −0.8557 + 0.3335i |
| Sheet: the self-energy of Rev3 §12 applied to both master functions with the same sign | +(24 − 12iω)/(24 + 12iω) = 0.918∠−21.2° | Ratio of the coefficients, 8 digits |

Consequences for the corpus:

- **Rev 14.7 §2.1 is right that a parity-blind response has equal multipliers, yet the spectra still split.** General relativity is isospectral only with a purely absorbing horizon. The split is fixed and free of parameters: it does not depend on R₀, τ or depth.
- **The E/B phase of item C-5′a is not a free convention** once the coupling is declared. The two rows above differ by a sign.
- **Rev2 eq. 64, σ = −iMωP·G, assumes a purely ingoing wave.** With a reflected wave present the shear involves ψ and ψ′, differently in the two sectors.
- **Which sector is observed.** A source symmetric under reflection through its orbital plane excites even parity for ℓ + m even. The 220, 330 and 440 modes of the Rev3 three-mode test are all even. The coefficient to use is D_even.

## 7. Proposed Kerr channel map (gate K-HR)

*Proposal.* Five declarations, each reducing to the corpus's Schwarzschild statement at zero spin.

| # | Declaration | Basis | Status |
|---|---|---|---|
| 1 | **Channels.** For each (ℓ, m, ω) the pair is the horizon amplitude of (ℓ, m, ω) and the complex conjugate of that of (ℓ, −m, −ω̄). Parity states are their sum and difference with the factor (−1)^ℓ. | The Teukolsky radial equation for (−m, −ω̄) is the complex conjugate of that for (m, ω). | Derived |
| 2 | **GR baseline.** Both members of the pair obey the same radial problem, so the two singular values are equal: ρ_P = 1 at every spin. | Same symmetry | Derived; closes the "not yet derived" row of Rev 14.8 §6 |
| 3 | **Shear map.** σ = −ψ₀/(κ + ik), with ψ₀ the tidal field on the horizon in the Hartle–Hawking frame and k = ω − mΩ_H. For a master amplitude normalised to energy flux, B_σ = −ik·n(a)·P. | Hawking–Hartle equation and the first law: dM/dv = (ω/k)(M r₊/2π)∫\|σ\|²dΩ | Structure derived; the real constant n(a) is a normalisation to declare (C-5′a) |
| 4 | **Frequency and depth.** Every horizon-side quantity is a function of k. A layer at depth d contributes e^(2ikd). A memory time is stated in units of 1/κ. | Near-horizon solutions are e^(±ikr*); generators are parametrised by Killing time | Derived, except the choice of 1/κ over GM/c³, which is a proposal |
| 5 | **Reflectivity.** Defined as an energy reflectivity in the horizon frame. The Sasaki–Nakamura amplitude ratio equals it only at zero spin. | Teukolsky energy fluxes (`ringdown/kerr_greybody.py`) | Corrected 2026-10-10: at spin 0.68 and the 220 frequency the energy reflectivity of a layer is 1.28 times its Sasaki–Nakamura ratio. The even-parity factor with spin is given in `LEAF_FILM_STACK.md` §11. |

The open piece is the spin-dependent generalisation of (24 − 12iω)/(24 + 12iω). It should be the corresponding ratio built from the Teukolsky–Starobinsky constant, but I have not derived it. Chen, Wang and Chen (arXiv:2012.10842) derive the Kerr boundary condition from the tidal response and find that reflection differs between parities and mixes ℓ.

## 8. Sign, passivity and limits

**Passivity (gate G3a).** In the membrane reading the response is a complex shear viscosity, and r_odd = y/(2 + y). Then Re y(k) ≥ 0 for real k is equivalent to Re r_odd(k) ≥ 0, and |r| ≤ 1 follows. The single-pole kernel with R₀ > 0 satisfies it. The counterexample cited in Rev 14 (R10) is the negative *bulk* viscosity of the membrane; gravitational waves near the horizon couple to the *shear* viscosity, which is positive. *My reading; the corpus should confirm it.*

**Limits (90%), first-order map, Sasaki–Nakamura convention.** `README.md` §5.1 quoted R₀ > 0 only.

| Kernel R₀/(1 − ikτ) at the reference depth | GW250114: R₀ > 0 | R₀ < 0 | GWTC-4.0 combined: R₀ > 0 | R₀ < 0 |
|---|---|---|---|---|
| τ = 0 | 0.21 | 0.10 | 0.12 | 0.58 |
| τ = 2 | 0.24 | 0.08 | 0.12 | 0.57 |
| τ = 4 | 0.30 | 0.07 | 0.18 | 0.66 |
| τ = 1/κ (4.73 and 4.80) | 0.32 | 0.07 | 0.24 | 0.71 |
| τ = 8 | 0.42 | 0.09 | 0.83 | 0.47 |

| Layer at depth d, any phase | d = 0 | 5 | 10 | 15 |
|---|---|---|---|---|
| GW250114, limit on \|r\| | 0.39 | 0.17 | 0.08 | 0.03 |
| GWTC-4.0 combined | 0.84 | 0.37 | 0.17 | 0.07 |

- The combined catalogue mildly prefers R₀ < 0 (best fit −0.27, Δχ² = 2.6 against zero), because its damping time sits high. GW250114 alone limits R₀ < 0 to 0.10 and mildly prefers R₀ > 0 (Δχ² up to 2.5). The two do not agree, and neither is significant.
- Until depth and the even-parity phase at spin are declared, the phase of the effective reflectivity is unknown. The limit that holds regardless is |R_eff| < 0.39 from GW250114 in the Sasaki–Nakamura convention, which is 0.50 as an energy reflectivity (the tables above are all in the Sasaki–Nakamura convention; multiply by 1.28).
- The depth table applies only while the first echo overlaps the analysed ringdown (d of about 10 or less). Deeper layers are a matter for echo searches. A model-agnostic search that includes GW250114 (Wu, Zhang, Huang and Ren, arXiv:2512.24730) reports no significant evidence for echoes; it quotes no reflectivity limit that I could use here.

## 9. Decisions

| # | Decision | Status |
|---|---|---|
| 1 | Support of the response | **Thin layer just outside the leaf** (option B). Author, 2026-10-10. |
| 2 | Coupling | **Membrane**: the response is a complex shear viscosity. Author, 2026-10-10. |
| 3 | Clock for the memory time | **GM/c³.** Author, 2026-10-10. |
| 4 | Normalisation n(a) of the shear map | Open; needed only once microscopic entries of R_H exist |
| 5 | Structure of the layer | **A stack of several films** (author, 2026-10-10). Defined in `LEAF_FILM_STACK.md`, which lists the inputs still needed: spacing rule, outermost depth, strength profile. |

### What these decisions imply

**The model.** A film at tortoise depth d reflects with

    r_odd(k) = +y(k)/(2 + y(k)),    r_even(k) = −y(k)/(2 + y(k)),    y(k) = y₀/(1 − ikτ_η),

where y is the excess shear viscosity in units of the black-hole value and τ_η = η·GM/c³ with η the same for every remnant. For small y₀ this is r₀/(1 − ikτ) with r₀ = ±y₀/2. Passivity is y₀ ≥ 0. Three numbers are free: d, y₀ and η.

**What is predicted.**

- The prompt ringdown is that of general relativity. For a film deeper than about 15 GM/c³ the ringdown limits of section 8 do not apply.
- Echoes follow after 2d, each smoothed by the memory over a time τ_η.
- Even-parity and odd-parity echoes have opposite sign. The observed 220, 330 and 440 modes are even.

**What is retired under this choice.** The three candidate signatures of Rev 14.7–14.8 (the pole shift CS-11, the memory index CS-11a and the kernel mode CS-11b) describe a shifted ringdown. They do not apply to a thin film. Echo delay, echo spectrum and echo polarity replace them. The three-mode relation of Rev3 §30–31 is a statement about pole shifts and goes with them.

**Where the surface gravity enters.** The surface gravity κ sets how fast signals near the horizon are redshifted for a distant observer: 1/κ is the time over which a signal from just outside the horizon fades by a factor e. Without spin 1/κ = 4 GM/c³; at spin 0.68 it is 4.73 GM/c³. A film at a fixed small proper distance ℓ from the leaf sits at depth d ≈ κ⁻¹·ln(L/ℓ) with L of order the horizon size, so the echo delay is about (2/κ)·ln(L/ℓ) whatever unit is used for the memory time. Decision 3 concerns only the memory time, and over the observed range of remnant spins the two units differ by 15% or less.

**The layer is a stack.** The single film above is the simplest case. `LEAF_FILM_STACK.md` defines the stack: films add in admittance (even parity) or impedance (odd parity), gaps turn the phase, and the stack is frequency-selective and acts as a memory. The echo delay is twice the depth of the outermost film; at one Planck length from the leaf that is about 870 GM/c³, or 0.27 s, for the GW250114 remnant.

## 10. Limits of this note

- Schwarzschild, ℓ = 2 for everything in sections 2 to 6. The Kerr statements in section 7 are structural, apart from the response coefficients already in `README.md` §5.1.
- The membrane boundary conditions are used in their near-horizon limit. At finite distance they carry further terms.
- The time-domain runs use one pulse shape. Echo sizes depend on the source; delays and the absence of a slow exponential do not.
- First-order perturbation theory underlies the limits in section 8.
