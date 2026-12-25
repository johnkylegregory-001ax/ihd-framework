# Light on the films, two bits, and the films as a source

Working note, 2026-10-10. It records the author's answers to the five questions of `EVAPORATION_LOG_SPACE.md` §7 and works out what the last of them implies: what the films do to light, where two bits carried by a light wave end up, and in what sense the films are the source of the gravitational waves of a merger.

Code: `ringdown/light_and_sources.py`. Numbers are for the GW250114 remnant (62.7 solar masses, spin 0.68) unless stated.

Statements are marked **derived** (from the model, checked numerically), **standard** (established physics quoted, not rederived), or **proposal** (mine, for the author to decide).

## 1. The author's decisions (2026-10-10)

| # | Decision |
|---|---|
| 1 | Films sit at heights 2ʲ Planck lengths, counted up from the floor. |
| 2 | The floor is the bottom of the well. It absorbs everything. |
| 3 | Each floor cell holds ¼ nat, taken from the Hawking entropy–area relation. |
| 4 | The films are held at the hole's temperature. |
| 5 | The films act on light. This is where information begins to interact with the horizon: an incoming wave deposits it through the layers. |
| 6 | The interior past the horizon edge is an accessibility denial gate. The films are the source of the gravitational waves of a merger; it all comes from there. |
| 7 | A film has the same strength for light as for gravitational waves. |
| 8 | There is one stack for all waves. A quantum more energetic than the background passes the top of the band above the first film (13.7 bits above for visible light), and still meets the same stack. |
| 9 | The waveform of a merger is that of general relativity. |
| 10 | The films carry the waves in a merger, which originate at the surfaces of both holes, and they carry the hole's angular momentum if they rotate. |
| 11 | A black hole is primarily information density, nearly the same across all holes. Its content is not really mass. |
| 12 | (2026-10-11) The top of the band is the Planck energy built with ħ. The band is ln(T_P/T_γ) = 73.0285 wide, the critical frequency is κ, and the remnant has 30 films. Numbers below that quote 28 films and 235 ms were computed with the corpus's √(2π); the onset moves 2 to 5 ms earlier, inside every scanned window. |
| 13 | (2026-10-11) Two strength laws are carried: halving inward with y₀ free (registered), and the cells law 4⁻ʲ from the floor (a candidate; see `ECHO_SEARCH_V3.md` for its test). |
| 14 | (2026-10-11) The films dissipate and the floor stores. |
| 15 | (2026-10-11) Whether the cosmological horizon carries a film stack is left open. |
| 16 | (2026-10-12) Returned light keeps its energy and its angular momentum: the films are uniform sheets. The reading of §6 and of `RETURNED_LIGHT_CYGX1.md` that the hole sends light back the way it came is withdrawn. |

With decision 3 the chain of `EVAPORATION_LOG_SPACE.md` §6 is complete on its own terms. The area law is an input, the first law turns it into the temperature T_H = ħκ/2πk, and the thermal spectrum and rates follow from the films.

## 2. Summary

1. **Light meets the same rule as gravitational waves.** A film is a resistive sheet; the floor is a sheet of 377 ohms with nothing behind it, which absorbs everything. *Standard electromagnetism; the 377 ohms is the membrane value of a horizon.*
2. **A light wave is deposited through the layers, less in each.** At y₀ = 0.7 the outermost film takes 39%, the next 14%, then 6%, 3%, 1%; the floor receives 28%; 7.6% comes back out. *Derived.*
3. **Two bits carried by one photon end in one place:** the outermost film (39%), a deeper film (25%), the floor (28%), or back outside (7.6%). *Derived.*
4. **Two bits carried by a strong pulse are copied into every layer and return as one fading number.** The echo holds them as a four-level number that halves each round trip. *Derived.*
5. **A message of two bits makes room for 4×10¹³.** One photon of visible light, absorbed, adds that many bits to the horizon. *Standard.*
6. **A new prediction follows from decision 5: black holes are not perfectly black to light.** They return a fraction of the light that falls in, after the same delay as the gravitational echo: 29 to 48 ms for 10 solar masses, 3.5 to 5.7 hours for Sgr A\*, 7 to 12 months for M87\*. *Derived, given the same y₀ for light.*
7. **The films as the source: exact as a ledger, not as the emitter of the main signal.** A hole's mass, spin and information are all surface quantities of its horizon, and the energy of the waves is exactly the drop in that ledger. But in the model the shape of the main signal is set outside, at the barrier; what the films themselves send out arrives later and is small. *Section 7; my assessment. The author has since fixed the waveform as that of general relativity (decision 9).*
8. **The films carry the angular momentum, at ħ/2π per nat times the rim speed in units of c.** For the remnant that is one ħ for every 23 bits. No horizon can carry more than one ħ per 9.06 bits. *Standard relations, rewritten; section 8.*
9. **Every black hole is the same at the floor.** Information per unit area, temperature and energy per cell are identical for all masses and spins. A hole is two counts, its floor cells N and its angular momentum j, and the mass follows from them. *Checked; section 9.*

## 3. Light on a film

*Standard.* A thin sheet with surface conductance σ, met head-on by a wave, keeps the electric field continuous and makes the magnetic field jump by σE. With y = σ × 377 ohms:

    transmitted 2/(2 + y),    reflected −y/(2 + y),    absorbed 4y/(2 + y)².

- This is the rule already used for even-parity gravitational waves (`LEAF_FILM_STACK.md` §2), with the sheet's conductance in place of its viscosity.
- Both polarisations of light see the same film. There is no parity factor as there is for gravity, because the two polarisations obey the same wave equation.
- A sheet with y = 1 and nothing behind it absorbs everything. That is the floor (decision 2). For light its resistance is 377 ohms, the value the membrane picture gives a horizon (Znajek 1978; Damour 1978).
- Near the horizon all infalling light is radial for an observer at rest, so head-on incidence is the only case needed.

**Same strengths.** *Author's decision 7.* The films have the same strengths for light as for gravitational waves: y₀ for the outermost, halving per film.

## 4. Where a light wave goes

Light has a frequency far above κ, so it samples the whole comb. Averaged over the comb (`light_and_sources.py`, 28 films):

| y₀ | Comes back out | Absorbed in the films | Reaches the floor | Outermost film alone |
|---|---|---|---|---|
| 0.1 | 0.3% | 18% | 82% | 9% |
| 0.3 | 2.1% | 42% | 56% | 23% |
| 0.5 | 4.6% | 56% | 40% | 32% |
| 0.7 | 7.6% | 64% | 28% | 39% |
| 1.0 | 12% | 70% | 18% | 45% |
| 2.0 | 26% | 69% | 5% | 52% |

- **Deposit by layer** at y₀ = 0.7: 39.0%, 13.9%, 5.9%, 2.7%, 1.3%, 0.6%, 0.3%, 0.2% in films 1 to 8, and 0.16% in the other twenty together. For weak films each layer takes half the share of the one above; for strong films less than half, because less arrives.
- These fractions do not depend on the hole's mass.
- The weak-film estimate y₀²/3 for the reflected part, used in the last note, holds only below y₀ ≈ 0.1. The table replaces it.

## 5. Two bits

**One photon.** A single quantum cannot be shared out. With the fractions above as probabilities (y₀ = 0.7), a photon carrying two bits:

| Where it ends | Probability |
|---|---|
| The outermost film | 39% |
| A deeper film | 25% |
| The floor | 28% |
| Back outside, after the echo delay | 7.6% |

**A strong pulse.** A classical wave is copied: every film takes its share of the same waveform, and so does the floor. Send the two bits as two pulses one round trip (two depth steps) apart. The echo, sampled once per round trip, in units of the outermost film's reflection:

| Bits sent | Echo samples, y₀ = 0.1 | Echo samples, y₀ = 0.7 |
|---|---|---|
| 0 1 | 0, 1.00, 0.47, 0.22, 0.11 | 0, 1.00, 0.32, 0.14, 0.07 |
| 1 0 | 1.00, 0.47, 0.22, 0.11, 0.06 | 1.00, 0.32, 0.14, 0.07, 0.03 |
| 1 1 | 1.00, 1.47, 0.69, 0.34, 0.17 | 1.00, 1.32, 0.45, 0.20, 0.10 |

- Once both pulses have passed, the echo is a single number that depends on both bits (for weak films, b₂ + b₁/2) and falls by about half each round trip. The two bits have become one four-level number. This is the encoder of `ENCODER_SCRAMBLING.md` §2 at its smallest.
- The outside can read the two bits for as long as the four levels stay apart. With 10²⁰ photons per pulse they stay more than one photon apart for about 30 round trips (61 ms for this remnant). After that the outside copy is gone.
- The copies in the films and on the floor are heat. For the outside they are denied, which is decision 6.

**What the horizon gains.** *Standard.* A photon of 2 eV that stays adds E/kT_H = 2.8×10¹³ nats, or 4.0×10¹³ bits, to the horizon. At ¼ nat per floor cell that is 1.1×10¹⁴ new floor cells. The room made is 2×10¹³ times the message.

**Through the film surface.** *Derived, given the cell size.*

| Quantity | Value for a 2 eV photon (620 nm) |
|---|---|
| Cells under one square wavelength, outermost film | 8×10⁴⁰ |
| Cells under one square wavelength, floor | 1.5×10⁵⁷ |
| Growth per layer | ×4 |
| Wavelengths per cell height, the same on every film | 7×10¹¹ |

A light wave is smooth across an enormous number of cells. No cell holds the two bits by itself: each layer records the same pattern on four times as many cells as the last, with a smaller share of the energy.

**A point the band raises.** *Settled by the author (decision 8): one stack for all waves.* The stack begins where a quantum of the cosmic background reaches the top of the corpus's band, at 106.56 bits. A more energetic quantum reaches the top earlier: a 2 eV photon at 93.6 bits, 13.7 bits above the outermost film. The model treats it like any other wave. The alternative, in which each quantum meets its first film where it tops out, would spread an echo of light by one round trip per octave of colour, and it would remove the 235 ms gravitational echo, because ringdown gravitons top out only at the floor.

## 6. What decision 5 predicts

*Derived.* A black hole returns part of the light that falls into it. The fraction is the first column of the table in section 4. It comes back after the round trip to the outermost film, the same delay as the gravitational echo.

| Hole | Films | Delay at spin 0 | Spin 0.68 | Spin 0.9 |
|---|---|---|---|---|
| 10 solar masses | 25 | 29 ms | 35 ms | 48 ms |
| GW250114 remnant (source frame) | 28 | 182 ms | 216 ms | 299 ms |
| Sgr A\* (4.3×10⁶ solar masses) | 44 | 3.5 hours | 4.1 hours | 5.7 hours |
| M87\* (6.5×10⁹ solar masses) | 55 | 218 days | 258 days | 360 days |

**Where this stands against observation.**

- **Images.** The Event Horizon Telescope's analysis of Sgr A\* finds a fully reflecting surface unlikely and notes that a surface returning less than about 30% is hard to tell from a black hole. The stack returns 26% at y₀ = 2 and 7.6% at y₀ = 0.7. So present images do not limit y₀ below about 2. *Standard, quoted.*
- **Timing.** A delayed copy of the light that fell toward the hole puts a ripple in the power spectrum of an X-ray binary, with period 1/delay. **Tested in Cyg X-1** (`RETURNED_LIGHT_CYGX1.md`, rules frozen before the data were fetched): no copy; smaller than 0.72% of the direct light for delays of 0.11 to 2.6 s. Because the hole sends light back the way it came, the copy is as strong as the returned fraction only for a compact source seen through the hole's capture cone; in that case y₀ < 0.16. For a source spread round the hole the limit is weaker (0.42 at 5 GM/c²). *(Corrected 2026-10-12: the hole does not send light back the way it came. A film keeps a ray's angular momentum, so the returned light goes on round the hole. The best limit from Cyg X-1 is y₀ < 0.31, not 0.16; see `RETURNED_LIGHT_CYGX1.md`.)* A repeat of Sgr A\* flares hours later would be under 0.5% and is not testable with present data.
- The same y₀ sets the gravitational echo and the returned light. A limit from either is a limit on both. The echo searches give y₀ below 0.13 to 0.54 depending on the source assumed (`ECHO_SEARCH_V2.md`, `ECHO_SEARCH_GW250114.md`), so a black hole returns less than 0.5% to 5% of the light that falls in.

## 7. The films as the source

**The ledger.** *Standard (Smarr 1973), and it fits decision 6 exactly.* The mass of a black hole is a surface quantity of its horizon:

    M = 2·T_H·S + 2·Ω_H·J,        2·T_H·S / M = √(1 − a²).

Nothing from the interior enters. For the remnant, 73.3% of the mass is the heat term 2T_H·S and 26.7% is rotation. For a hole without spin the whole mass is twice the Landauer energy of its bits.

**The merger on that ledger** (33.6 + 32.2 → 62.7 solar masses, final spin 0.68; initial spins taken as zero):

| Quantity | Before | After |
|---|---|---|
| Bits | 1.71×10⁸⁰ + 1.57×10⁸⁰ = 3.28×10⁸⁰ | 5.16×10⁸⁰ |
| Heat term 2T_H·S | 65.8 solar masses | 46.0 |
| Rotation 2Ω_H·J | 0 | 16.7 |
| Radiated as gravitational waves | | 3.1 (5.5×10⁴⁷ J, 4.7%) |
| Films | 27 and 27 | 28 |
| Depth of the floor | 133.2 and 133.1 bits | 134.3 bits |

- The merger **writes 1.9×10⁸⁰ new bits**, 57% more than the two holes had. The measured area increase of GW250114 is this statement.
- The energy of the waves is exactly the drop in the ledger: the heat term falls by 19.8 solar masses, 16.7 go into the remnant's rotation and 3.1 into the waves.
- With no new bits written the merger could have radiated 19.3 solar masses (29%). It radiated 4.7% and wrote bits instead.
- The well gains one level and the stack one film.

**What the films themselves can send out.** *Derived.* If every film emits at once, each in proportion to its strength, an outside observer receives pulses one depth step apart, each half the last for weak films: an amplitude falling as e^(−κt). Stronger films add echoes of the part sent downward. General relativity already has a component of this kind, the "horizon modes" of a newly formed hole, which ring at mΩ_H and decay at a rate set by the surface gravity (κ according to Mino and Brink 2008; 2κ according to Zimmerman and Chen 2011). It is a small, late part of the signal.

**My assessment.**

- **As a ledger the statement is exact.** Mass, spin and information are on the films and the floor, the interior contributes nothing, and the waves' energy is the change in what the films hold.
- **As a statement about emission it does not hold in the model as built.** The main signal's shape is set at the potential barrier, far above the stack. A wave leaving the outermost film needs 349 GM/c³ (0.11 s) to climb out. In the time-domain runs of `HORIZON_DEFINITION.md` §5 the signal is identical, to 10⁻¹², to that of an absorbing horizon until a wave has had time to go down to the reflector and back. What the films send out is the echo, the decaying train above, and the thermal radiation.
- **A wording that keeps both.** *Confirmed by the author (decisions 9 and 10).* With the interior denied, each hole's mass and spin are carried by its films and floor. Two such stacks in orbit radiate as two masses in orbit, and the wave outside is the one general relativity gives. The films are the source in the sense that a star's matter is the source of its waves; the waveform does not change. This is the membrane viewpoint (Thorne, Price and Macdonald 1986).

## 8. The films carry the angular momentum

*Author's decision 10. What follows is standard black-hole physics read on the films, with the numbers for the remnant.*

**The stack turns as one body.** *Derived.* This close to the horizon nothing can turn at any other rate. The outermost film lags the horizon by 9×10⁻⁶⁵ of its angular velocity. For the remnant that velocity is Ω_H = 0.196 c³/GM: 101 turns per second, with a rim speed of 0.392 c.

**The angular momentum is a surface quantity.** *Standard; checked.* Integrated over the horizon, the surface density of angular momentum gives a·M to six digits. None of it sits at the poles, and half lies within 19° of the equator.

**How much each nat carries.** *Standard relations, rewritten.*

    J = (ħ·S / 2π) × (rim speed / c).

| Quantity | Remnant | Largest possible |
|---|---|---|
| Angular momentum | 2.35×10⁴⁵ J s = 2.2×10⁷⁹ ħ | |
| Per nat | 0.062 ħ | ħ/2π = 0.159 ħ |
| Bits per unit ħ | 23.1 | 9.06 |
| Share of the limit | 39%, the rim speed in units of c | 100% |

The limit is the inequality A ≥ 8π|J| (Dain and Reiris 2011), which holds for any horizon with an axis of symmetry. In this language: a nat of horizon can carry at most ħ/2π.

**In energy.** Stopping the rotation without erasing a bit would free 6.9% of the mass, 4.3 solar masses. (The rotation term of the ledger in section 7, 16.7 solar masses, is a different sum and is not all extractable.)

**How the films and the waves exchange it.** *Standard (Hartle 1973; the membrane picture).* A pattern that turns with the films is seen from outside at mΩ_H, which is 185 Hz in the detector for m = 2. At exactly that frequency the barrier is closed and nothing is exchanged. A wave pattern turning more slowly than the films takes rotation from them; one turning faster gives rotation to them. The agent is the viscosity of the surface, which is the films' strength y.

**In the merger.** The two holes barely rotated (spins under 0.26), so nearly all of the remnant's 2.2×10⁷⁹ ħ was orbital angular momentum, handed to the merged stack.

**How pure the waveform is.** *Standard scaling; the film effect is not computed.* For holes that do not rotate, the wave energy entering the horizons is smaller than the energy leaving by about v⁸, with v the orbital speed in units of c (Poisson and Sasaki 1995): 10⁻⁴ to 10⁻³ late in the inspiral. The films return part of what a bare horizon would take, so they change that small term and nothing else before the echoes. Decision 9 therefore holds to about one part in a thousand or better for GW250114. For a small body spiralling into a large rotating hole the term is larger, and it is a possible test with a space detector.

## 9. What is the same in every black hole

*Author's decision 11, checked.*

**At the floor, every black hole is identical.**

| Quantity | Value, for every mass and spin |
|---|---|
| Information per unit horizon area | 1/(4ℓ_P²): 1.38×10⁶⁹ bits per square metre |
| Information per floor cell | ¼ nat |
| Temperature of the floor | T_P/2π |
| Heat energy per nat, measured at the floor | E_P/π = 6.2×10⁸ J |
| Heat energy per floor cell | E_P/4π |

This is exact, given the area law of decision 3. It is the standard area law and Smarr's formula read at the floor.

**Mass is not the same.**

| Hole | Floor cells N | Mass per unit area, kg/m² | Mean density, kg/m³ |
|---|---|---|---|
| M_Planck/4 (the smallest) | π | 7×10⁶⁰ | 2×10⁹⁶ |
| 10 solar masses | 4.2×10⁷⁹ | 1.8×10²¹ | 1.8×10¹⁷ |
| GW250114 remnant | 1.4×10⁸¹ | 3.3×10²⁰ | 7×10¹⁵ |
| Sgr A\* | 7.8×10⁹⁰ | 4.2×10¹⁵ | 1.0×10⁶ |
| M87\* | 1.8×10⁹⁷ | 2.8×10¹² | 0.44, thinner than air |

The information per unit area does not change by one part across this table. The mass per unit area changes by 48 powers of ten.

**A black hole is two counts.** *Standard (Christodoulou's mass formula), rewritten.* With N the number of floor cells and j the angular momentum in units of ħ:

    (M / M_Planck)² = N/16π + 4π·j²/N,        j ≤ N/8π.

- The remnant: N = 1.43×10⁸¹ and j = 2.23×10⁷⁹ give 62.70 solar masses. The information part alone, (M_Planck/4)·√(N/π), is 58.4.
- The depth of the well is ½·log₂(N/π) bits (plus 0.34 for this spin). Temperature, lifetime and the number of films follow.
- Without spin the mass is the same Planck-scale energy on every cell, seen from the top of the well: Mc² = N × (E_P/4π) × 2^(−depth). A larger hole has more cells and a deeper well, so its mass grows only as √N.

**The word "density".** The statement is exact per unit area and per floor cell. It is not true per unit volume: the mean density inside the horizon radius falls as 1/M². The invariant is on the surface.

## 10. Decisions

| # | Question | Status |
|---|---|---|
| 1 | Is the strength of a film the same for light as for gravitational waves? | **Yes** (author, 2026-10-10). |
| 2 | Does a quantum more energetic than the background still meet the stack where the background does? | **Yes: one stack for all waves** (author, 2026-10-10). |
| 3 | The films as the source of merger waves | **The films carry the mass, spin, information and the waves; the waveform is that of general relativity** (author, 2026-10-10). The films add the echoes and change the small part of the waves that enters the horizons (section 8). |
| 4 | What the films emit in a merger, beyond thermal noise | **Open.** The model still has no source term on the films. Section 7 shows what any such emission looks like from outside. |
| 5 | Where on the stack the angular momentum sits | **Open.** It is a surface quantity of the whole stack. Whether it rides on the floor with the nats or is shared among the films has not been needed yet. |

## 11. Limits of this note

- Light is treated head-on and averaged over the comb. The barrier is taken as open, which holds for light inside the capture cross-section.
- The returned fraction is of the light that enters the hole. How much of a source's observed light that is depends on the accretion flow and is not modelled.
- Spin enters the delays through the surface gravity only; the image of the returned light is not computed.
- The merger ledger takes the initial spins as zero (the measurement allows up to 0.26).
- The photon-count estimate for how long two bits stay readable ignores detector noise and backgrounds.
- No search of any data has been made for returned light.
- Sections 8 and 9 restate standard results (Komar, Smarr, Christodoulou, Dain and Reiris) in the model's terms. Electric charge is left out.
- The change the films make to the wave energy entering the horizons during an inspiral is not computed.
