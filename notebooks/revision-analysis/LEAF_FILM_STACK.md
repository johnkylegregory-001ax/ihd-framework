# The leaf as a stack of films: interaction and echoes

Working note, 2026-10-10. It defines the model the author chose for the horizon response: a thin reflecting structure just outside the leaf, made of several films stacked in depth, each coupled as a membrane, with any memory time in units of GM/c³.

It builds on `HORIZON_DEFINITION.md`. Code: `ringdown/film_stack.py`, `ringdown/echo_transfer.py`, `ringdown/stack_selectivity.py`, `ringdown/film_depth.py`, `ringdown/kerr_greybody.py`, `ringdown/echo_amplitude.py`, `ringdown/kerr_transfer.py`, `ringdown/echo_template.py`, `ringdown/scrambling.py`, `ringdown/wall_evolution.py`. Units G = c = M = 1; depth d is measured in the tortoise coordinate, d = −r*; k is the frequency seen at the horizon (k = ω without spin, ω − mΩ_H with spin).

Statements marked **proposal** are mine and need the author's decision.

## 1. Summary

1. **One film** is a thin sheet with a complex shear viscosity y(k), in units of the black hole's own value. In the even-parity variable it adds to the admittance of whatever lies behind it; in the odd-parity variable it adds to the impedance.
2. **A stack** is a cascade: films add, gaps between them turn the phase. Behind the last film is the horizon, which absorbs everything.
3. **Any stack of passive films is passive**: it never reflects more than it receives.
4. **A stack is frequency-selective.** Films a distance a apart reflect together when k·a is a multiple of π and largely cancel in between. Different ringdown modes are echoed with different strengths.
5. **A stack is a memory.** Films whose strength fades with depth reproduce the single-pole memory kernel of Rev 14.7, plus a ladder of further poles set by the spacing. A separate memory time per film is then not needed.
6. **Echoes.** The first return comes after twice the depth of the outermost film. Each return is a train of pulses, one per film, 2a apart.
7. **The master-clock results of Rev3 carry over**, with the "history" read as the depth profile of the stack.
8. **The echo is the wave entering the horizon times a transfer function**, computed in section 5 and checked against direct evolution to 2%.
9. **Spin changes which modes come back.** The stack sees the frequency in the horizon's frame, which for the 220 mode drops from 0.37 to 0.13 at spin 0.68.
10. **The depth of the outermost film follows from the corpus's own band width** (section 8): 347 GM/c³ for the GW250114 remnant, an echo delay of 0.215 s with no free parameter.
11. **The barrier of a spinning remnant** passes the same fraction of a mode's amplitude as without spin, about 0.69 (section 9).
12. **The echo of the ringdown itself** peaks at 0.19 × |r| of the initial ringdown amplitude at spin 0.68 (section 10).
13. **A detector-frame template for GW250114** is built and scanned (section 12): onset at 234 ms; for y₀ = 0.1 the echo carries 2% to 5% of the 220 mode's signal-to-noise ratio.
14. **The stack is a binary encoder** (section 13, author's choice): one film per doubling of blueshift, each half as strong as the last, at whole bits. One number is left free, and the echo delay becomes the same for all sources out to redshift 0.6.
15. **Scrambling** (section 14): returning information falls by one bit per depth step, which gives the standard scrambling time ln(I_H)/κ, 0.27 s for the GW250114 remnant.

## 2. Definition

### 2.1 Geometry

Near the horizon the potential is negligible, and both master functions obey ψ″ + k²ψ = 0. Write

    ψ = A e^(−ikr*) + B e^(+ikr*),        ρ(r*) = (B/A) e^(2ikr*),

so ρ is the local reflection coefficient: the outgoing wave over the ingoing wave at that point. Films sit at depths d₁ < d₂ < … < d_N. Inside the last film ρ = 0.

### 2.2 One film

A film is a sheet at rest in the static frame (with spin: the frame rotating with the horizon). It resists shear with viscosity η_j, and

    y_j(k) = η_j(k)/η_H,        η_H = 1/16πG.

The junction conditions across it are

| Parity | Continuous | Jump | Rule |
|---|---|---|---|
| Even (Zerilli) | ψ | ψ′ jumps by −ik·y_j·ψ | Admittances add: Y → Y + y_j |
| Odd (Regge–Wheeler) | ψ′ | ψ jumps by −y_j·ψ′/(ik) | Impedances add: Z → Z + y_j |

with Y = (1 − ρ)/(1 + ρ) = 1/Z. The even-parity rule is the Israel junction condition for a viscous sheet: the jump in transverse extrinsic curvature equals 16πG·η times the shear. In the time domain it is a friction term at the film,

    ψ_tt − ψ_r*r* + Vψ + Σ_j δ(r* + d_j) · y_j ∗ ψ_t = 0.

One film in front of the horizon gives ρ = −y/(2 + y) (even) and +y/(2 + y) (odd). That is the membrane result of `HORIZON_DEFINITION.md` §6 for total viscosity 1 + y, so the film model and the membrane choice agree.

The odd-parity rule is fixed here by requiring that agreement. I have not derived it separately from the junction conditions for a sheet with vacuum on both sides.

### 2.3 The interaction in the corpus's terms

Rev3 §12 gives each response sector a self-energy Π = W†G_I W acting on the gravitational carrier. For a film this is a term localised at its depth, and comparing with the jump condition:

    y_j(k) = i·Π_j(k)/k.

Each film is one copy of the Rev3 block response. Films do not couple to each other directly, only through the wave travelling between them.

Passivity of a film is Re y_j(k) ≥ 0 for real k, which is Im Π_j ≤ 0 for k > 0, the sign Rev3 §13 assigns to a passive self-energy.

### 2.4 The stack

Work outward from the horizon:

    start:            ρ = 0
    at each film:     Y → Y + y_j   (even)      or      Z → Z + y_j   (odd)
    across each gap:  ρ → ρ · e^(2ik·gap)

The result, carried out to r* = 0, is the reflectivity R that enters the black hole's response.

For weak films the stack reduces to its **structure factor**:

    R ≈ ∓ ½ S(k) e^(2ikd₁),        S(k) = Σ_j y_j(k) e^(2ik(d_j − d₁)),

with the upper sign for even parity. S(k) is what a microscopic theory of the leaf has to supply. It replaces the single function R_H(ω) of Rev 14.7.

**Passivity of the stack.** |ρ| ≤ 1 is the same statement as Re Y ≥ 0. Adding a passive film keeps Re Y ≥ 0, and a gap only turns the phase of ρ. So a stack of passive films is passive. Checked on 200 random stacks of up to eight films with memory: the largest |ρ| found was 0.84.

## 3. Three standard stacks

| Stack | Reflectivity | Character |
|---|---|---|
| One film, strength y | ρ = ∓y/(2 + y), the same at every frequency | A plain mirror |
| N equal films, spacing a | At k·a = nπ: ρ = ∓Ny/(2 + Ny), as one film of strength Ny. Between these, of order y/2 or less. | A comb in frequency with teeth π/a apart, each about π/(Na) wide |
| Films fading with depth, y_j = y₀pʲ, spacing a | S(k) = y₀/(1 − p·e^(2ika)) | A memory kernel (below) |

**The fading stack is the memory kernel.** With p = e^(−2a/τ) and a → 0, S(k) → y₀(τ/2a)/(1 − ikτ), the single pole of Rev 14.7. At finite spacing it has a ladder of poles,

    k_n = nπ/a − i/τ,        τ = 2a / ln(1/p).

The n = 0 pole is the memory pole of Rev 14.7. The others are modes trapped between films. The closed form holds to 10⁻¹⁵ in the code; the continuum limit is approached to 3% at a = 0.05.

**Adopted** (author, 2026-10-10): since the stack already produces a memory, the films carry no separate memory time. The clock the author chose (GM/c³) measures the spacing a, and the memory time is derived: τ = 2a/ln(1/p).

**Master clocks.** In the weak-film limit the stack's response in time is a set of impulses, K(t) = Σ_j y_j δ(t − 2(d_j − d₁)). The moments of Rev3 §23 are M_n = Σ_j y_j [2(d_j − d₁)]ⁿ. The characterisation theorem of Rev3 §26 then reads: the moment ratios are all equal if and only if the film strength falls off exponentially with depth.

## 4. Echoes

`film_stack.py` evolves the ℓ = 2 Zerilli equation with films as friction terms. The film scheme was checked against the stack rule in flat space, for a three-film stack with memory, to 1% of the reflected peak.

![Film stack](ringdown/figures/film_stack.png)

Three illustration stacks, outermost film at depth 40:

| Stack | Total strength Σy | \|ρ\| at the 220, 330, 440 frequencies | First echo begins | Largest echo / primary peak |
|---|---|---|---|---|
| One film | 0.30 | 0.130, 0.130, 0.130 | 76.9 after the direct signal | 0.30 |
| Six equal films, spacing 8 | 0.30 | 0.113, 0.011, 0.104 | 76.9 | 0.057 |
| Eight films fading with depth (p = 0.7), spacing 4 | 0.38 | 0.034, 0.048, 0.149 | 76.9 | 0.15 |

- **Timing.** The first return is at 2d₁ = 80 less the rise time of the pulse. Before light can return, the signal equals the black-hole signal to 10⁻¹³.
- **Shape.** One film returns one pulse. Six films return six pulses 16 apart, which is why that echo lasts longer and peaks lower for the same total strength.
- **Selectivity.** The six-film stack reflects the 220 and 440 modes ten times more strongly than the 330 mode. Which modes echo is set by the spacing.
- **Echo sizes depend on the source.** They are quoted for one pulse shape. Delays, pulse spacing and selectivity do not depend on it.

## 5. The echo transfer function

Code: `ringdown/echo_transfer.py`. Let the black-hole solution send a wave Z_H(ω)·e^(−iωr*) into the horizon. A stack with reflectivity R (section 2.4) adds an outgoing wave

    echo(ω) = K(ω) · Z_H(ω),        K = R·T / (1 − R_bh·R),

where T is the barrier's transmission for a wave coming from inside and R_bh is what the barrier sends back down. Expanding the denominator gives the first echo, R·T, then the later ones.

![Echo transfer](ringdown/figures/echo_transfer.png)

| Check | Result |
|---|---|
| Barrier transmission against the greybody factors of Rev 14.7 §2.3 (Zerilli, ℓ = 2) | 0.468551 against 0.468594 at the 220 frequency; agreement to 10⁻⁴ at all three tabulated frequencies |
| Energy balance, \|T\|² + \|R_bh\|² = 1 | to 7×10⁻⁵ |
| Transfer function applied to the black-hole run, against the evolved stack run | 2% of the echo peak (right panel) |

At its own frequency each mode sees nearly the same barrier:

| Mode | \|T\| | \|R_bh\| |
|---|---|---|
| 220 | 0.685 | 0.729 |
| 330 | 0.694 | 0.720 |
| 440 | 0.697 | 0.717 |

So the first echo of a mode is about 0.69 × |R| of the wave that mode sent into the horizon, and the stack decides which modes come back. Below a frequency of about 0.3 the barrier passes almost nothing, which removes the low end of every echo.

**First-echo strength |R·T| at each mode's frequency**, fading stack (y₀ = 0.12, ratio 0.7, eight films), no spin:

| Spacing a | 220 | 330 | 440 |
|---|---|---|---|
| 2 | 0.033 | 0.025 | 0.024 |
| 4 | 0.024 | 0.033 | 0.104 |
| 8 | 0.093 | 0.024 | 0.087 |
| 12 | 0.025 | 0.031 | 0.067 |
| 16 | 0.062 | 0.091 | 0.053 |

## 6. With spin

- Replace ω by k = ω − mΩ_H in every film and gap, and measure depth in the Kerr tortoise coordinate.
- Films are at rest in the frame rotating with the horizon.
- |R| does not depend on the parity convention, so which modes the stack reflects is already determined (`ringdown/stack_selectivity.py`). The barrier's energy transmission with spin is in section 9 and the parity factor in section 11.
- A reflecting structure around a spinning hole can be unstable for modes with k and ω of opposite sign. For weak films in front of an absorbing horizon, |R| is far below 1 and the amplification available for ℓ = m = 2 is under 1%, so I expect no instability. I have not computed it.

Spin lowers the frequency the stack sees. For a remnant of spin 0.68:

| Mode | Frequency ω | Horizon-frame k | Spacing that reflects it most, π/k |
|---|---|---|---|
| 220 | 0.524 | 0.132 | 23.9 |
| 330 | 0.831 | 0.242 | 13.0 |
| 440 | 1.125 | 0.341 | 9.2 |

Reflectivity |R| of the same fading stack at spin 0.68:

| Spacing a | 220 | 330 | 440 |
|---|---|---|---|
| 2 | 0.102 | 0.067 | 0.053 |
| 4 | 0.065 | 0.043 | 0.037 |
| 8 | 0.040 | 0.036 | 0.072 |
| 12 | 0.033 | 0.111 | 0.044 |
| 24 | 0.158 | 0.068 | 0.036 |

Without spin the 220 mode is reflected most by films about 8 apart; at spin 0.68 it takes films about 24 apart. A measured echo spectrum would therefore fix the spacing once the spin is known.

## 7. A search template

In the frequency domain the signal is

    h(ω) = h_GR(ω) + K(ω) · Z_H(ω),

with K from section 5 and the stack from section 2.4.

| Feature | Set by | For the GW250114 remnant (63 solar masses, GM/c³ = 0.309 ms) |
|---|---|---|
| Delay of the first echo | 2d₁, with d₁ from section 8 | 0.215 s in the source frame, times 1 + z when observed |
| Spacing of pulses inside each echo | 2a | 2.5 ms for a = 4; 4.9 ms for a = 8; 14.8 ms for a = 24 |
| Comb in frequency | Teeth 1/(2a) apart in the horizon frame, shifted by mΩ_H when observed | 405 Hz for a = 4; 202 Hz for a = 8; 67 Hz for a = 24 |
| Low-frequency cut | The barrier | Fixed by mass and spin |
| Decay of pulse heights inside an echo | The fading ratio p | |
| Overall size | y₀ and the wave entering the horizon | Needs numerical relativity |

Free parameters: a, p, y₀ (d₁ is fixed in section 8). The number of films matters only until the fading has made the deepest ones negligible.

## 8. Depth of the outermost film

Code: `ringdown/film_depth.py`. Worked out at the author's request and **confirmed by the author, 2026-10-10**. The corpus itself does not apply its band to horizons; this section does.

**The rule.** Rev 9.1 fixes the logarithmic width of the accessibility band from two energies, the thermal energy of the cosmic background, kT_γ, and √(2π)·kT_P at the Planck end:

    L_log = ln(√(2π) T_P / T_γ) = 73.94740646,

and requires only that physical and internal spectra be log-isometric. Near a horizon, the energy of an infalling quantum measured by an observer at rest grows as 1/α, with α the lapse, and ln(1/α) = κd + constant. Depth in units of 1/κ is therefore a logarithmic energy coordinate. The band is used up, its lowest energy blueshifted to its highest, where

    α = e^(−L_log),        d₁ = (L_log + c)/κ,

with c a number of order one fixed by the tortoise convention (−0.50 without spin; −0.47 at spin 0.68).

| | No spin | Spin 0.68 |
|---|---|---|
| Depth d₁, in GM/c³ | 293.8 | 347.4 |
| Echo delay 2d₁, in GM/c³ | 587.6 | 694.7 |
| Delay for 62.7 solar masses, source frame | 0.181 s | 0.215 s |
| Height of the film above the horizon | 2.8×10⁻²⁷ m | 3.4×10⁻²⁷ m, or 2×10⁸ Planck lengths |

- **The delay is proportional to the mass** at fixed spin. A film at a fixed Planck-scale distance would instead give a delay growing as M·ln M.
- **It has no free parameter.** Observed delays are longer by 1 + z.
- **It is insensitive to the details.** Pole to equator changes d₁ by 0.3; a source at redshift 0.1 by 0.5; dropping the √(2π) by 4.3. All are about 1% or less of the delay.

**The alternative.** Taking the horizon's own temperature as the bottom of the band gives 95.9 e-folds, d₁ = 450.9 and a delay of 0.279 s. It puts the film at 0.064 Planck lengths above the horizon, for any mass. A film below the Planck length is a reason to prefer the rule above. The two delays differ by 30%, so an observed echo would tell them apart.

## 9. The barrier of a spinning remnant

Code: `ringdown/kerr_greybody.py`. The escaping energy fraction is computed from the Teukolsky energy fluxes for ℓ = m = 2.

![Spinning barrier and first echo](ringdown/figures/kerr_echo.png)

| Check | Result |
|---|---|
| Zero spin against Rev 14.7 §2.3 | 0.46859007 against 0.46859405 at the 220 frequency; 0.00086762 against 0.00086757 at 0.20 |
| Superradiance at spin 0.68 | The escaping fraction is negative below ω = mΩ_H = 0.3923 (−0.0018 at 0.332) and positive above (+0.0003 at 0.394). This tests the flux formula with spin. |

| At the 220 frequency | No spin | Spin 0.68 |
|---|---|---|
| Escaping energy fraction | 0.469 | 0.475 |
| Amplitude factor | 0.685 | 0.689 |
| Inner reflectivity of the barrier | 0.729 | 0.724 |

The mode sits at the top of its own barrier whatever the spin, so the barrier passes about 0.69 of the amplitude in both cases. Spin acts through the stack, which sees k = ω − mΩ_H.

**First echo for the GW250114 remnant**, illustrative strengths (y₀ = 0.12, ratio 0.7), outermost film at 347:

| Spacing a | \|R\| at the 220 mode | First-echo amplitude factor |
|---|---|---|
| 8 | 0.042 | 0.027 |
| 24 | 0.152 | 0.101 |

Later echoes change these by at most 11%.

**A correction.** With spin, the Sasaki–Nakamura amplitudes used in `README.md` §5.1 are not normalised to energy. At the 220 frequency and spin 0.68, a film's energy reflectivity is 1.28 times its Sasaki–Nakamura ratio. I had taken the two to be equal from the literature. The limits quoted there in that convention, such as 0.39 for any phase, are 0.50 in terms of energy reflectivity.

## 10. Size of the echo

Code: `ringdown/echo_amplitude.py`. Take the ringdown mode itself as the wave entering the horizon. The reflected wave then drives the barrier at its own resonant frequency, and a resonantly driven response grows linearly before it decays:

    first echo(t) = −i·D·r·(t − t_e) × [the ringdown as it was 2d₁ earlier],

with D the response coefficient of the mode and r the stack's reflectivity at the mode's horizon-frame frequency.

| Check | Result |
|---|---|
| A decaying sinusoid at the mode frequency sent out through the inner boundary of the Zerilli problem | The fitted linear-growth coefficient matches the prediction to 1% |

| Per unit reflectivity \|r\| | No spin | Spin 0.68 |
|---|---|---|
| Peak of the first echo / initial ringdown amplitude | 0.35 | 0.19 |
| Signal-to-noise ratio of the first echo / that of the mode | 0.68 | 0.37 |

- The echo peaks one damping time after it begins: about 11 GM/c³ without spin, 12 at spin 0.68.
- For illustration: if the 220 ringdown has a signal-to-noise ratio of 40, a reflectivity of 0.15 gives an echo at about 2, and reaching 5 needs a reflectivity of about 0.34.
- This is a stand-in. The wave that actually enters the horizon during the merger is not the ringdown alone and may be larger. Where the ringdown is taken to start changes the numbers by a factor of order 0.75.
- The spin-0.68 value converts the Sasaki–Nakamura coefficient with the factor of section 9, taken at the real part of the mode frequency.

## 11. Even against odd parity with spin

Without spin the two parities' effective reflectivities differ by the factor −(24 − 12iω)/(24 + 12iω) (`HORIZON_DEFINITION.md` §6). The number 24 is the real part of the Teukolsky–Starobinsky constant at zero spin. With spin the same structure gives

    −(𝒟 − 12iω)/(𝒟 + 12iω),        𝒟² = |C|² − 144ω².

| | 𝒟 | Factor at the real mode frequency | Factor at the complex mode frequency |
|---|---|---|---|
| No spin | 24 | pure phase, 158.8° | modulus 0.918, phase 158.8° |
| Spin 0.68 | 14.73 | pure phase, 133.8° | modulus 0.844, phase 134.1° |

- **For echoes the factor is a pure phase.** It does not change how much comes back, only the relative phase of even and odd echo trains.
- The form follows from how the Teukolsky–Starobinsky relations treat the two parities, and it reproduces the zero-spin result exactly. I have not checked it numerically at nonzero spin, and a further spin-dependent phase common to both parities is not derived.

## 12. Template for GW250114

Code: `ringdown/kerr_transfer.py`, `ringdown/echo_template.py`. Template file: `ringdown/templates/gw250114_echo_templates.csv` (time in seconds after the ringdown begins; the ringdown; echoes for three stacks at y₀ = 0.1, in units of the ringdown's initial amplitude).

**Remnant in the detector frame.** Mass 62.7 solar masses at redshift 0.09, spin 0.68: GM/c³ = 0.337 ms; the 220 mode is at 247.7 Hz with a damping time of 4.13 ms.

**Transfer function.** For each frequency, echoes = T × ringdown, with

    T = ρ·F / (1 − R_bh·ρ),

F the first-echo factor of the barrier, R_bh its inner reflection, and ρ the stack's reflectivity at k = ω − mΩ_H converted from energy to the convention of F. All of F, R_bh and the conversion are computed for ℓ = m = 2 at spin 0.68 on real frequencies from 0.20 to 1.50.

| Check | Result |
|---|---|
| Zero spin: complex amplitude reaching infinity against the Regge–Wheeler transmission | Ratio 0.99999 + 0.00000i at four frequencies |
| Spin 0.68: response coefficient rebuilt from the same pieces | 0.026026 − 0.047019i, identical to `kerr_response.py` |
| Energy conversion, from energy conservation, against the direct value | Agree to 4 digits from 0.42 to 1.50 |
| Band cut at 1.3 instead of 1.5 | Signal-to-noise fraction 0.0241 against 0.0242 |
| Signal ahead of the predicted onset | 2.9% of the echo peak earlier than 3.4 ms before it; 0.8% earlier than 10 ms |

Per unit energy reflectivity, the first-echo factor is 0.03 at ω = 0.42, 0.37 at the mode frequency, 0.65 at 0.60 and about 1 above 1.0. The mode sends about as much wave amplitude into the horizon as it sends out.

![Echo template](ringdown/figures/echo_template.png)

**Timing.** The first echo begins 234 ms after the ringdown begins. Mass, spin and redshift uncertainties move this by about 3%, or 8 ms. The stand-in fixes the onset only to within about 3 ms.

**Size.** For y₀ = 0.1 the echo peaks at 1.1% of the ringdown's initial amplitude, 2 to 4 ms after onset.

**Scan.** Echo signal-to-noise ratio as a fraction of the 220 mode's, for y₀ = 0.1 and noise flat across the band:

| Spacing a (GM/c³) | Gap between pulses | p = 0.3 | 0.5 | 0.7 | 0.85 | 0.95 |
|---|---|---|---|---|---|---|
| 2 | 1.3 ms | 0.026 | 0.028 | 0.030 | 0.030 | 0.030 |
| 4 | 2.7 ms | 0.022 | 0.022 | 0.022 | 0.022 | 0.025 |
| 8 | 5.4 ms | 0.022 | 0.022 | 0.024 | 0.029 | 0.036 |
| 16 | 10.8 ms | 0.025 | 0.028 | 0.033 | 0.041 | 0.054 |
| 24 | 16.2 ms | 0.024 | 0.026 | 0.031 | 0.038 | 0.050 |
| 32 | 21.5 ms | 0.024 | 0.026 | 0.031 | 0.038 | 0.049 |

- The fraction lies between 0.02 and 0.05 over the whole scan. Spacing and fading ratio change the shape of the echo much more than its detectability.
- To reach one eighth of the mode's signal-to-noise ratio (5 if the mode has 40), the outermost film needs y₀ between 0.41 and 0.78, that is, a viscosity 40% to 80% above the black hole's own (right panel).
- Later echoes add nothing visible at this level, and the undetermined common phase of section 11 does not change the result.

**The binary stack.** The author has since fixed the spacing and the fading ratio; see section 13.

**What limits it.**

- The source is a stand-in. Copying the ringdown into the horizon at the level of curvature instead of wave amplitude doubles the fraction (0.050 against 0.024 for a = 8, p = 0.7). The true wave entering the horizon comes from the merger and needs numerical relativity.
- Only the ℓ = m = 2 mode is included.
- Detector noise is taken as flat across the band.
- The ringdown signal-to-noise ratio of 40 is an illustration, not a measured value.

## 13. The binary encoder

Code: `ringdown/film_depth.py`, `ringdown/echo_template.py`. The author's choices (2026-10-10): the film spacing is a binary encoder, the strengths are binary too, and the films sit at whole bits.

**Definition.**

    film n sits where the blueshift is 2ⁿ:      α_n = 2⁻ⁿ,     n = n₁, n₁ + 1, …
    strength:                                   y_n = y₀ · 2^−(n − n₁)
    outermost film:                             n₁ = first whole bit at or beyond the end of the band

- One film is one bit of depth: the step is a = ln 2/κ.
- Halving per film is the same as a strength proportional to the redshift factor α at the film.
- The band of section 8 is L_log/ln 2 = 106.68 bits wide, so n₁ = 107.
- The memory time is 2/κ, and the structure factor depends on k/κ only: S = y₀ / (1 − 2^(2ik/κ − 1)). Its poles are at k = (nπ/ln 2 − i/2)·κ.
- One number is left free: y₀.

**The floor (author, 2026-10-10).** The well ends exactly one Planck length above the horizon. Counting the films up from that floor, at heights 2ʲ Planck lengths, puts the remnant's floor at 134.31 bits and gives 28 films, the outermost at 107.31 bits: depth 349.43, delay 698.86 GM/c³. The author confirmed this placement (2026-10-10). The table below shows the earlier rule (whole bits counted from infinity), now superseded; it differs by 2.06 GM/c³ in delay, 0.7 ms for GW250114. Details are in `EVAPORATION_LOG_SPACE.md` §2.

It connects to two things in the corpus: the horizon encoder V of Rev3, listed there as underived, and the bit as the unit of information (Rev 9.2 §5, I = M ln 2).

**Whole bits and the echo delay.** With the grid of bits fixed, the cosmic background temperature only decides which bit is outermost.

| Source redshift | Band width (bits) | Outermost film | Depth at spin 0.68 | Delay, GM/c³ |
|---|---|---|---|---|
| 0 to 0.606 | 106.68 down to 106.00 | bit 107 | 348.40 | 696.80 |
| 0.606 to 2.212 | 106.00 down to 105.00 | bit 106 | 345.12 | 690.24 |
| 2.212 to 5.424 | 105.00 down to 104.00 | bit 105 | 341.84 | 683.69 |

In units of the remnant's own GM/c³ the delay is the same for every source out to redshift 0.6 and then drops by one step. Without whole bits it would drift continuously with redshift.

**For GW250114** (detector frame):

| Quantity | Value |
|---|---|
| Onset of the first echo | 235.3 ms after the ringdown begins with films counted up from the floor; 234.6 ms with whole bits counted from infinity; 233.6 ms at the band's end |
| Gap between pulses inside an echo | 2.21 ms |
| Memory time 2/κ | 3.18 ms |
| Comb teeth | 453 Hz apart in the horizon frame; the first that escapes the barrier is at 639 Hz |

| y₀ | Reflectivity of the outermost film | Echo peak / initial ringdown amplitude | Signal-to-noise fraction |
|---|---|---|---|
| 0.05 | 0.024 | 0.006 | 0.012 |
| 0.1 | 0.048 | 0.012 | 0.023 |
| 0.2 | 0.091 | 0.022 | 0.044 |
| 0.5 | 0.200 | 0.049 | 0.096 |
| 1.0 | 0.333 | 0.081 | 0.161 |
| 2.0 | 0.500 | 0.122 | 0.244 |

An echo at one eighth of the mode's signal-to-noise ratio needs y₀ = 0.70. The table is the same for either placement of the films. The template is the last column of `ringdown/templates/gw250114_echo_templates.csv`, computed with the films counted up from the floor.

## 14. Scrambling: a first look

Code: `ringdown/scrambling.py`.

**What the stack does to a signal.** In the weak-film limit a signal that falls in comes back as pulses at delays 2ja with amplitudes ∝ 2⁻ʲ. Horizon sector Rev2 (postulate 4) takes information to be quadratic in the carrier, so the returning information falls as 4⁻ʲ, which is one bit per depth step:

    I(t) ∝ 2^(−t/a) = e^(−κt).

**The corpus's law, with its clock supplied.** Rev2 eq. 122 defines the scrambling time as the time for the contrast to fall to a resolution ε, t_scr = t_R·ln(δI(0)/ε). Here t_R = 1/κ, and with ε = 1/I_H:

    t_scr = a · log₂ I_H = ln(I_H)/κ.

- This is the standard fast-scrambling time, (1/2πT_H)·ln S.
- The decay rate κ = 2πT_H is the largest rate allowed by the bound on chaos of Maldacena, Shenker and Stanford.
- Rev3 §21 retired t_scr ∼ t_R·ln I_H as a universal law, to survive only "in a derived projected sector without the exterior continuum". The stack's own kernel is such a sector: it decays exactly exponentially. Seen from outside, the power-law tail of the black hole still wins at late times, so the law holds for the stack and not for the exterior signal.

| Check | Result |
|---|---|
| Ratio of successive pulse amplitudes, exact stack with all internal reflections | 0.496 to 0.500 for y₀ = 0.01; 0.46 to 0.50 for y₀ = 0.1 |
| Strong films | For y₀ = 1 the ratio starts at 0.27 and settles near 0.55, so "one bit per step" holds only for weak films |

**For the GW250114 remnant** (62.7 solar masses, spin 0.68):

| Quantity | Value |
|---|---|
| Horizon information I_H | 3.57×10⁸⁰ nats; log₂ I_H = 267.6 |
| One depth step | 1.01 ms (source frame) |
| Scrambling time ln(I_H)/κ | 877 GM/c³: 0.271 s in the source frame, 0.295 s in the detector frame |
| Echo delay | 697 GM/c³, twice 107 depth steps; 0.795 of the scrambling time |
| Hawking temperature | 8.3×10⁻¹⁰ K |

**What this does and does not show.**

- The rate equals the chaos bound because of the two binary choices together. In general the rate is ln(1/p)/a, which equals κ exactly when the strength is proportional to α. It is a consequence of the choices, not an independent result.
- The resolution ε = 1/I_H is still the condition Rev2 attaches to eq. 123. The stack supplies the clock, not the threshold.
- The stack's memory time (9.46 GM/c³ at spin 0.68; 8 without spin) is shorter than the ringdown's damping time (12.27; 11.24). The tail of each echo is therefore set by the ringdown, and the scrambling rate does not show directly in the echo's envelope.
- This is linear reflection. How the content is encoded, how it could spread across the horizon, and what erasure costs are worked out in `ENCODER_SCRAMBLING.md`.

## 15. Inputs and decisions

| # | Input | Status |
|---|---|---|
| 1 | Spacing | **One bit per film, a = ln 2/κ** (author, 2026-10-10: "the film spacing is a binary encoder") |
| 2 | Depth of the outermost film | **First film past the end of the band** (sections 8 and 13; author, 2026-10-10). With the floor at exactly one Planck length (author, 2026-10-10) and films at heights 2ʲ Planck lengths: 107.31 bits for GW250114. The grid is counted from the floor (author, 2026-10-10). |
| 3 | Strength profile | **Halving per film** (author, 2026-10-10) |
| 4 | Memory per film | **None** (author, 2026-10-10). The memory time is derived: 2/κ. |
| 5 | Overall strength y₀ | Free. No echo in seven mergers (`ECHO_SEARCH_V2.md`): below 0.13 to 0.29 with a simulated source, depending on when it starts; below 0.54 with the single-mode stand-in (`ECHO_SEARCH_GW250114.md`). No returned light in Cyg X-1 (`RETURNED_LIGHT_CYGX1.md`). |
| 5a | Light | **The films act on light as on gravitational waves** (author, 2026-10-10); consequences in `LIGHT_AND_SOURCES.md`. Whether the strength is the same number is open. |
| 6 | The wave that enters the horizon after merger | Still the largest unknown. A public simulation's waveform and horizon were used (`ECHO_SEARCH_V2.md` §2–3): the horizon's late uptake is the dominant mode, its early uptake is nine times larger, and the size could not be fixed. Needs the horizon-going wave from inside a simulation. |

**Next computations.**

- Done: a search of the public GW250114 strain around 235 ms with the binary template (`ECHO_SEARCH_GW250114.md`). No echo; y₀ < 0.54.
- Content, spreading across the horizon and the cost of erasure are taken up in `ENCODER_SCRAMBLING.md`; the floor, evaporation and the derivation of the radiation in `EVAPORATION_LOG_SPACE.md`.
- A numerical check of the parity factor at nonzero spin, and the common spin-dependent phase.

## 16. Limits of this note

- Sections 2 to 5 are for a non-spinning hole, ℓ = 2. Sections 6 and 8 to 13 give the spinning problem for ℓ = m = 2.
- Films are placed where the potential is negligible (depth beyond about 15). A film closer in would also disturb the prompt ringdown.
- The junction conditions are those of a sheet at rest; a film free to move tangentially would respond differently in the odd sector.
- Sheets are infinitely thin. A finite thickness matters only for wavelengths comparable to it.
- The non-spinning barrier coefficients of section 5 are accurate to about 10⁻⁴; the spinning ones of sections 9 and 12 to about 10⁻⁵.
- The remnant mass, spin and redshift used for GW250114 are 62.7 solar masses, 0.68 and 0.09.
- Section 10 gives the resonant part of the echo only. Sections 12 and 13 include everything in the band and supersede it for sizes.
- The binary structure is an input chosen by the author. Nothing in this note derives it or tests it against data.
