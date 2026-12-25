# Evaporation and erasure in logarithmic variables

Working note, 2026-10-10. It follows `ENCODER_SCRAMBLING.md` and does the four things the author asked for: put the floor of the well at exactly one Planck length, look at evaporation and the erasure rate in logarithmic variables, go through absorption and emission carefully, and attempt the derivation of the radiation from the film model.

Code: `ringdown/film_depth.py`, `ringdown/hawking_emission.py`, `ringdown/log_space.py`, `ringdown/make_log_space_figure.py`. Numbers are for the GW250114 remnant (62.7 solar masses, spin 0.68, redshift 0.09) unless stated.

Words used here:

- **Depth step, or tick.** The time ln 2/κ, in which a falling signal's blueshift doubles. It is the film spacing and the encoder's clock.
- **Open channel.** One mode of one polarisation that the potential barrier lets through completely.
- **Nat.** The natural unit of information; one bit is ln 2 = 0.693 nats.

Statements are marked **derived** (from the model, checked numerically), **standard** (established physics quoted, not rederived), or **proposal** (mine, for the author to decide).

![The film stack in logarithmic variables](ringdown/figures/log_space.png)

## 1. Summary

1. **The floor makes every black hole the same at the bottom.** A film at height 2ʲ Planck lengths is at temperature T_P/(2π·2ʲ) on every hole. The Hawking temperature is the floor's temperature seen from the top of the well: T_H = (T_P/2π)·2^(−depth in bits). A hole is cold because its well is deep. *Derived from the author's floor and the standard temperature.*
2. **The number of films is the number of doublings between the hole's temperature and the sky's:** films = log₂(T_sky/T_H) − 3.98, rounded up. The remnant has 28. A hole less than 15.75 times colder than its surroundings has none. *Derived.*
3. **On its own clock a black hole erases at a constant rate.** Bits lost per tick is a pure number, the same from the start of evaporation to the end. An open channel gives exactly 1/24. With photons and gravitons a non-spinning hole loses one bit every 265 ticks. *Standard physics in new variables; checked against Page (1976, 1983) to four digits.*
4. **Evaporation takes the well apart one level at a time.** Each halving of the mass removes one level, erases three quarters of the remaining bits and divides the remaining lifetime by 8. *Derived.*
5. **A correction to the last note.** For a spinning hole only part of the radiated energy is heat. For this remnant it is 16%, so the erasure rate is 6.6 bits per second, not 41. *Derived.*
6. **Today the remnant is written to, not erased.** About 3×10¹⁸ channels are open to the cosmic background, and each absorbed photon adds 2.7 billion times the entropy it carried. *Standard.*
7. **Films radiate exactly what they absorb.** At y₀ = 0.7 the films are the source of 72% of the thermal radiation, the total changes by 2%, and the spectrum becomes a comb with the echo spacing. *Derived.*
8. **The derivation closes except for one number.** The film model gives a thermal spectrum, a temperature proportional to surface gravity, the rate per channel and the totals. It does not give the factor 2π in T_H = ħκ/2πk. That factor is the same input as "a quarter of a nat on each floor cell". *Section 6.*
9. **The far-future question of the last note is answered.** The last film leaves the band when the sky has cooled by 2²⁷·⁶, in about 335 billion years. The longest echo delay a hole can have is its scrambling time. *Derived.*

## 2. The floor of the well

**The author's choice (2026-10-10).** The well ends exactly one Planck length above the horizon. Nothing sits lower.

**What is built on it.** *Confirmed by the author, 2026-10-10 (decision 1).* Films sit at heights that are whole powers of two in Planck lengths, counted up from the floor:

    h_j = 2ʲ ℓ_P,    j = 0 (the floor), 1, 2, …, up to the end of the band.

At height h the lapse is α = κh, so the floor is where the blueshift is 1/(κℓ_P).

| Quantity | Value |
|---|---|
| Depth of the floor, log₂(1/κℓ_P) | 134.31 bits |
| End of the band (L_log, source at redshift 0.09) | 106.56 bits |
| Films | 28, the outermost at 107.31 bits |
| Depth of the outermost film | 349.43 GM/c³; echo delay 698.86 |
| First echo for GW250114, detector frame | 235.3 ms after the ringdown begins (234.6 ms with films at whole bits counted from infinity) |
| Cells on the floor, A/ℓ_P² | 1.43×10⁸¹ = 4·I_H |
| Information per floor cell | ¼ nat, or 0.36 bit |

**The temperature ladder.** *Derived.* An observer held at height h above a horizon sees the temperature T_H/α = ħc/(2πk·h), whatever the hole (standard). So:

- The floor is at T_P/2π = 2.3×10³¹ K on every black hole.
- Each film is half as hot as the one below it. The remnant's outermost film is at 1.7×10²³ K.
- T_H = (T_P/2π)·2^(−134.31) = 8.33×10⁻¹⁰ K. Checked against ħκ/2πk to five digits.

All black holes share the same ladder from the floor up. They differ only in how many rungs there are.

**How many films.** *Derived.* The band ends where a quantum of the cosmic background has been blueshifted to the corpus's top energy, √(2π)·kT_P. The floor is where a quantum at the hole's own temperature reaches kT_P/2π. The stack lies between the two (left panel of the figure), so

    films = log₂(T_sky/T_H) − log₂((2π)^(3/2)) = log₂(T_sky/T_H) − 3.98,   rounded up.

| Hole (no spin, today) | Depth of the floor | Films |
|---|---|---|
| 10 solar masses | 131.4 bits | 25 |
| 62.7 solar masses | 134.1 bits | 28 |
| 10⁶ solar masses | 148.0 bits | 42 |
| 10⁹ solar masses | 158.0 bits | 52 |
| Below 3.6×10⁻⁷ solar masses (7×10²³ kg, about the mass of Mars) | under 106.7 bits | none |

- *Author, 2026-10-11: the top of the band is the Planck energy built with ħ. The count is then log₂(T_sky/T_H) − 2.65, rounded up, a hole has films while it is more than 2π times colder than its surroundings, and the remnant has 30. The numbers in this note were computed with the corpus's √(2π).*
- A hole has films only while it is more than (2π)^(3/2) = 15.75 times colder than its surroundings. The 15.75 is the product of two conventions: the √(2π) in the corpus's top energy and the 2π in the Hawking temperature.
- Heavier holes have more films, all added at the bottom. The outermost film stays within one bit of the band's end, so the echo delay in units of GM/c³ changes by at most 0.9% from one source to another. It follows a sawtooth that repeats each time the mass doubles.

**The tree again.** With the floor at one Planck length the film that has exactly I_H cells is the first film above the floor (cells 2 Planck lengths across; `ENCODER_SCRAMBLING.md` §3). The floor has four times as many cells, so each holds ¼ nat. This number comes back in section 6.

**Scrambling.** Down to the floor and back takes 875.8 GM/c³. The scrambling time ln(I_H)/κ is 876.9. They agree to a term of order 1/κ for any hole, because I_H is of order 1/(κℓ_P)². So the scrambling time is the round trip to the floor.

## 3. The horizon's clock

Measure time in ticks, η = κt/ln 2. *Standard physics, rewritten.* The entropy a hole loses per tick, in bits, is

    r = Σ over channels of ∫₀^∞ x·Γ(x) / (e^(2πx) − 1) dx,    x = ω/κ,

with Γ the fraction of the mode that crosses the barrier. Mass does not appear. Two consequences:

- **An open channel gives exactly 1/24.** ∫₀^∞ x/(e^(2πx) − 1) dx = 1/24 (computed: 0.0416666667). The radiation in that channel carries twice as much, 1/12 bit per tick.
- **The rate never changes.** As long as the same particles are emitted, the hole loses the same number of bits on every tick of its own clock, from a billion solar masses down to the end. In ordinary time the clock speeds up as the hole shrinks.

The 1/24 is the number that explains the "24" of `ENCODER_SCRAMBLING.md` §4. The encoder fades a signal at one bit per tick; an open channel carries heat away at 1/24 bit per tick. It is also a known number: the flux κ²/48π of a one-dimensional radiation field leaving a horizon (Christensen and Fulling 1977), the most a single channel can carry (Pendry 1983), and the reason Bekenstein and Mayo (2001) called black holes one-dimensional. In field-theory terms it is the energy flux that appears when the free-fall time at the horizon is replaced by its logarithm, which is the time at infinity. That change of variable is the "log space" of this note.

**The numbers, no spin** (`log_space.py`, a Regge–Wheeler solver for spin-1 and spin-2 waves):

| Field | Power, ħc⁶/G²M² | Page (1976) | Bits lost per tick | Radiation entropy per bit lost | Page (1983) |
|---|---|---|---|---|---|
| Gravitons, ℓ = 2 to 4 | 3.8367×10⁻⁶ | 3.84×10⁻⁶ | 3.86×10⁻⁴ | 1.3482 | 1.3481 |
| Photons, ℓ = 1 to 4 | 3.3639×10⁻⁵ | 3.37×10⁻⁵ | 3.38×10⁻³ | 1.5002 | 1.5003 |
| Together | 3.7476×10⁻⁵ | | 3.77×10⁻³ | 1.485 | |

- With photons and gravitons the hole loses **one bit every 265 ticks**, whatever its mass. That is 9% of what one open channel would carry: the barrier closes almost everything.
- The radiation carries 1.49 bits for each bit the horizon loses. Evaporation into empty space is therefore not reversible; it makes entropy. It also means the radiation has room for everything the hole held, with half as much again to spare, which is what Horizon sector Rev2 (postulate 5) needs.
- If the lightest neutrino has no mass it adds about 2.4 times the photon output (Page 1976, not recomputed here), and the rate would be about one bit every 83 ticks. The two heavier neutrinos are far too heavy to be emitted by a hole this cold.

## 4. Evaporation in levels

*Derived from section 3; no spin, photons and gravitons, nothing falling in.*

| Quantity | Value for 62.7 solar masses |
|---|---|
| Depth of the well | 134.07 bits |
| Entropy | 5.9×10⁸⁰ bits |
| Lifetime | 2.9×10⁷² years |
| Lifetime in ticks | 1.6×10⁸³, which is 265 × the entropy in bits |

- The lifetime in ticks is the entropy in bits divided by r. Nothing else enters.
- **Each halving of the mass** removes one level from the well (the floor's blueshift halves), erases three quarters of the remaining bits, quarters the number of floor cells and divides the remaining lifetime by 8.
- A hole that still has films while it shrinks (a light one today) loses them from the top, not the bottom: the floor stays at one Planck length and the end of the band moves down to meet it.
- The well has no depth left when κℓ_P = 1. For a non-spinning hole that is M = M_Planck/4, with a horizon area of π Planck areas and 1.1 bits of entropy. At that point the hole is as hot as its own floor. The model says nothing beyond it.

## 5. Absorption and emission

### 5.1 Heat and work in the radiation of a spinning hole

*Derived; corrects `ENCODER_SCRAMBLING.md` §5.* A quantum of energy ħω and angular momentum mħ changes the horizon entropy by −2πk/κ, with k = ω − mΩ_H. So of each quantum's energy only the fraction k/ω is heat. The rest is rotational work: it slows the hole and erases nothing. A quantum emitted below ω = mΩ_H has k < 0 and raises the horizon entropy.

| ℓ = m = 2 gravitons, spin 0.68 | Per tick | Per second |
|---|---|---|
| Energy, in units of kT_H·ln 2 | 0.0411 (1/24.3) | 40.6 |
| Heat: bits the horizon loses | 0.00667 (1/150) | 6.59 |
| Heat as a share of the energy | 16.2% | |
| Of which: quanta above mΩ_H remove | | 7.44 bits |
| Quanta below mΩ_H add | | 0.85 bits |

The last note divided the whole luminosity by kT_H·ln 2 and reported 41 bits per second. The correct erasure rate in this mode is **6.6 bits per second, one bit every 150 ticks**. The luminosity itself (3.2×10⁻³¹ W) stands.

### 5.2 The sky

*Standard.* The cosmic background at the source is at 2.97 K, 3.6×10⁹ times the hole's temperature, which is 31.73 doublings.

| Quantity | Value |
|---|---|
| Power absorbed from the background | 1.3×10⁷ W |
| Photons absorbed | 1.2×10²⁹ per second |
| Open channels at the sky's temperature | 3.1×10¹⁸ |
| Bits written per channel per tick, (1/24)(T_sky/T_H)² | 5.3×10¹⁷ |
| Bits written per tick, all channels | 1.6×10³⁶ = 2¹²⁰ |
| Bits erased per tick (section 5.1) | 2⁻⁷ |
| Entropy each photon carried | 3.6 nats |
| Entropy each photon adds to the horizon | 9.6×10⁹ nats |
| Gain, (3/4)·T_sky/T_H | 2.7×10⁹ = 2³¹·³ |

- The same 1/24 governs absorption: an open channel fed by a bath at T_sky writes (1/24)(T_sky/T_H)² bits per tick. The number of open channels also grows as (T_sky/T_H)². That is why absorbed and emitted power differ by about four times the 31.7 doublings.
- Absorption is the opposite of erasure. Each photon's 3.6 nats become 9.6 billion nats of horizon. The hole's capacity grows 2.7 billion times faster than information arrives. The second law is met with that much to spare.
- The number of films is, to within 3.6, the log₂ of this gain. A film is one doubling of the gap between what the sky delivers and what the horizon can hold.
- Only the cosmic background is counted. Starlight and gas add more absorption, not less.

### 5.3 What happens as the sky cools

*Derived; times assume the expansion continues as with a cosmological constant.*

| Event | Halvings of the sky's temperature from today | Time from now | State |
|---|---|---|---|
| Today | 0 | | 28 films; echo delay 698.9 GM/c³ |
| Each halving | 1 | | The outermost film leaves the band; the delay grows by 6.55 GM/c³ |
| The last film (the floor) leaves the band | 27.63 | About 335 billion years | The delay has reached 875.8, the scrambling time; after this, no echoes |
| Sky and hole equally hot | 31.61 | About 383 billion years | Net emission begins |
| Evaporation complete | | Of order 10⁷² years | |

- This closes the open point at the end of `ENCODER_SCRAMBLING.md` §5. The stack does not sink below the floor. It runs out of films.
- For about 50 billion years the hole has no films and is still colder than the sky. In that window it is an ordinary black hole that absorbs more than it emits.
- The mass absorbed from the background from now on is about 2×10⁷ kg. The hole does not grow.

### 5.4 Films radiate what they absorb

*Derived.* A film is a dissipative sheet. Any dissipative element at a temperature emits noise in proportion to what it absorbs (Kirchhoff; Nyquist; Callen and Welton).

**Check on the stack.** A noise source was placed on one film of the full 28-film stack and the wave it sends upward was computed. Its ratio to what the same film absorbs from a wave arriving from above is 1 to ten digits, for every film and frequency tried.

**The whole object.** If every film and the floor share one temperature as seen from infinity, the emission in each mode is the thermal factor times the total absorption,

    Γ_total = Γ·(1 − |ρ|²) / |1 − R_bh·ρ|²,

with ρ the stack's reflectivity and R_bh the barrier's reflection from inside. Averaged over the fine fringes this is Γ(1 − |ρ|²)/(1 − (1 − Γ)|ρ|²). Where the barrier is nearly closed the films drop out altogether: a cavity with a small opening is black whatever its walls are made of.

| y₀ | Power with films / bare hole | Share of the emission that starts in the films | Peak / trough of the comb at Mω = 0.38 |
|---|---|---|---|
| 0.1 | 0.9995 | 18% | 1.11 |
| 0.5 | 0.989 | 61% | 1.58 |
| 0.7 | 0.981 | 72% | 1.84 |
| 1.0 | 0.966 | 83% | 2.24 |
| 2.0 | 0.909 | 96% | 3.67 |

(No spin, ℓ = 2 gravitons, the remnant's mass. The fringe-averaged formula reproduces the first column to four digits.)

- **The total is protected.** Even strong films change the thermal output by a few percent. For the spinning remnant, ℓ = m = 2, fringe-averaged: energy 0.973 and heat 0.956 of the bare values at y₀ = 0.7.
- **The source moves.** At y₀ = 0.7 nearly three quarters of the radiation is thermal noise of the films. The last note said "about half"; the weighted figure is 72%.
- **The spectrum becomes a comb.** Lines are π/d₁ = 0.0107 apart in Mω, the inverse of the echo delay (right panel of the figure). It is the same structure as the echoes, seen in the hole's own radiation. It is far too faint to observe.
- **Stability.** The barrier's largest superradiant gain for this mode is 0.20% in energy. A stack that reflects less than 99.8% of the energy cannot make the hole unstable; the stacks in the table reflect at most 44%.

**Whose temperature do the films have?** *Proposal.* The films are bathed from above by the background, 3.6×10⁹ times hotter than the hole. With the heat transport of `ENCODER_SCRAMBLING.md` §3 (the author's choice, with the diffusivity taken there) heat crosses one film spacing in 2/κ and the whole stack in about 0.08 s, and each film's heat capacity is of the order of the horizon's. On those assumptions the films stay at the hole's temperature and pass absorbed heat down to the floor. If instead the films were thermally isolated they would settle near the sky's temperature and glow at it.

**One observation.** The halving rule for strengths means y_j × (temperature at film j) is the same on every film. In the low-frequency limit that is the strength of a film's thermal noise. The binary strengths are the choice for which every film is equally noisy in its own units.

## 6. The derivation attempt

**Target.** From the film model and the author's choices, obtain the law of the radiation: each mode emits quanta at the rate (1/2π)·Γ(ω)/(e^(2πk/κ) − 1) per unit frequency.

| Step | Statement | Status |
|---|---|---|
| 1 | Films and floor absorb. What they take from a signal becomes heat; the readable signal fades one bit per tick. | The model (`ENCODER_SCRAMBLING.md` §2) |
| 2 | Whatever absorbs must radiate, in proportion, with the thermal factor of its own temperature. Otherwise heat would flow between two bodies at the same temperature. | Standard; the proportionality is checked on the stack (section 5.4) |
| 3 | Heat can pass between films (the author's transport choice), so the stack reaches equilibrium. In a gravitational field that means temperature × lapse is the same everywhere (Tolman). Each film is twice as hot as the one above it. | Standard, given the choice |
| 4 | So the whole object radiates as one body at one temperature T_∞ seen from infinity: rate = Γ_total/(e^(ħk/kT_∞) − 1). The thermal form, the barrier factor and the use of the horizon-frame frequency k all follow. | Derived |
| 5 | With the floor at one Planck length, T_∞ = (temperature of the floor) × κℓ_P. T_∞ is proportional to the surface gravity, for every hole, with one universal constant. | Derived, given the floor |
| 6 | The constant: the floor is at T_P/2π. | **Not derived; taken as input** (author, 2026-10-10: ¼ nat per floor cell, from the Hawking entropy–area relation) |
| 7 | Given step 6: 1/24 bit per tick per open channel, the totals of sections 3 and 4, and a result within a few percent of the bare hole's (section 5.4). | Derived |

**The missing number.** The model gives T_∞ = ħκ/(b·k) with b a pure number, and needs b = 2π. Three statements supply it. They are equivalent, and none comes from the films:

- **A quarter of a nat on each floor cell.** With σ nats per floor cell the entropy is σA/ℓ_P², and the first law gives T = ħκ/(8πσk). Hawking's temperature needs σ = ¼ exactly. One bit per floor cell would give 0.36 T_H; one nat would give 0.25 T_H.
- **The temperature seen by an observer held at the floor** (the Unruh effect): kT = ħc/(2π·ℓ_P).
- **Hawking's calculation**, in which the 2π comes from the same logarithm as the 1/24 of section 3.

A fourth route is suggestive but is not a derivation. The encoder's rate is κ (`LEAF_FILM_STACK.md` §14). If the stack mixed as fast as any thermal system can (the bound of Maldacena, Shenker and Stanford), its temperature would be rate/2π = ħκ/2πk. The bound concerns a different quantity from the decay the encoder shows, so this stays an analogy.

**The author's decision (2026-10-10).** The ¼ is taken from the Hawking entropy–area relation. With that input and the first law the temperature is fixed, and the chain above is complete.

**Verdict.** The author's reasoning holds in a precise form: a black hole radiates because it absorbs, and anything that erases at a temperature must radiate. In the model, all of the radiation is thermal noise of the films and the floor. The spectrum's shape, its dependence on surface gravity, the rate per channel and the totals follow. The size of the temperature does not: one number is put in by hand, and it is the same number as the ¼ in the area law.

**What is and is not new.** Steps 1 to 4 are the membrane picture of Hawking radiation: thermal noise of a surface just outside the horizon (Thorne, Price and Macdonald 1986). A surface one Planck length out with the temperature T_P/2π is the stretched horizon of Susskind, Thorlacius and Uglum (1993). The author's floor is that surface. By 't Hooft's count (1985, quoted, not rederived), a field in equilibrium above a wall one Planck length up holds only about 0.35% of the hole's entropy, so with this floor nearly all the entropy sits on the floor itself. What is IHD's own is the binary ladder above the floor, the link between the number of films and the sky's temperature, the comb, and the echoes.

## 7. Decisions

| # | Question | Status |
|---|---|---|
| 1 | Where the film grid is anchored | **At the floor: heights 2ʲ Planck lengths** (author, 2026-10-10). First echo for GW250114 at 235.3 ms. The earlier rule, whole bits of blueshift counted from infinity, gave 234.6 ms and is superseded. |
| 2 | What the floor does to a wave | **It is the bottom of the well and absorbs everything** (author, 2026-10-10). That is what every calculation so far assumed below the stack, so nothing changes. |
| 3 | Information on a floor cell | **¼ nat, from the Hawking entropy–area relation** (author, 2026-10-10). It is an input, not a result of the film model. |
| 4 | Temperature of the films | **The hole's**, by heat conduction down the stack (author agrees, 2026-10-10; section 5.4). |
| 5 | Whether films act on light as they do on gravitational waves | **Yes** (author, 2026-10-10): this is where information begins to interact with the horizon. Worked out in `LIGHT_AND_SOURCES.md`; the returned fraction is 7.6% at y₀ = 0.7 (the estimate y₀²/3 holds only for weak films). |

## 8. Limits of this note

- The Hawking temperature is taken from standard physics throughout. Section 6 states exactly where.
- Sections 3 and 4 are for a non-spinning hole emitting photons and gravitons. The spin-down of a real remnant is not followed, so the lifetime is an order of magnitude.
- Section 5.1 is the ℓ = m = 2 graviton mode only. Other modes and photons add to both the energy and the heat.
- The comb of section 5.4 is computed without spin. With spin only the fringe-averaged result is given, and the formula used there has not been checked against a fringe-resolved calculation.
- The count of films uses the corpus's band as it stands. The 3.98 would change if the √(2π) in the band's top energy were dropped.
- Times in section 5.3 use a flat ΛCDM expansion (H₀ = 67.4, Ω_m = 0.315). The IHD background has matched it to 0.1% so far; its far future has not been worked out here.
- Nothing here is quantum beyond the thermal factor: no entanglement and no account of how the radiation carries the information out.
