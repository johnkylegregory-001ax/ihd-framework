# The binary encoder: content, spreading, and the cost of erasure

Working note, 2026-10-10. It follows `LEAF_FILM_STACK.md` §13–14 and takes the two directions the author asked for: what the encoder does to a signal's content, and how information spreads across the horizon. It also records the author's remarks on the bias of the pulse ratio and on the energy cost of erasure.

Code: `ringdown/encoder.py`, `ringdown/horizon_tree.py`, `ringdown/scrambling.py`, `ringdown/hawking_emission.py`. The stack is the author's binary encoder: film n sits where the blueshift is 2ⁿ, with strength y₀·2^−(n−n₁), the outermost film at n₁ = 107 (107.31 once the films are counted up from a floor one Planck length above the horizon; see `EVAPORATION_LOG_SPACE.md`). One depth step is a = ln 2/κ. Numbers are for the GW250114 remnant (62.7 solar masses, spin 0.68) unless stated.

Statements are marked **derived** (from the model, checked numerically), **standard** (established physics quoted, not rederived), or **proposal** (mine, for the author to decide).

## 1. Summary

1. **The stack writes the signal as a binary number.** Sampled once per film round trip, the echo amplitude is the number whose binary digits are the signal's past samples, newest first. *Derived.*
2. **The code can always be undone.** No frequency is lost, and a two-tap filter recovers the input. *Derived.*
3. **The pulse ratio is 1/2 for weak films and larger for strong ones**, as the author said: 0.50 at y₀ = 0.01, 0.52 at 0.5, 0.56 at 1. *Derived.*
4. **In the model as it stands, nothing spreads across the horizon.** Each angular pattern is processed on its own; the encoder acts in depth only. *Derived.*
5. **The stack is a quad-tree.** Each film has four times the cells of the one above. The film with as many cells as the horizon has units of information is film 133.3, where a cell is exactly 2 Planck lengths across. Going down to it and back takes the scrambling time. With the author's floor at one Planck length it is the first film above the floor. *Derived, given the cell size.*
6. **Erasing a bit costs kT_H·ln 2, and that energy buys exactly one bit of horizon area.** This is how the second law is kept. *Landauer gives the minimum; that erasure heat sits exactly at it is an IHD postulate. The area per bit is Hawking's ¼ ('t Hooft's count), not Bekenstein's coefficient. The author's remark.*
7. **The heat of erasure cannot leave as fast as it is made.** It is banked as horizon area and returned slowly as thermal radiation. *Derived from standard bounds.*
8. **Read as erasure heat, the remnant's radiation is 6.6 bits per second** in the ℓ = m = 2 graviton mode, one bit every 150 depth steps, and over its life the hole can erase exactly its entropy in bits. *Derived, given the author's identification (section 5). An earlier version of this note said 41 bits per second; that counted rotational work as heat.*
9. **Today the remnant is written to far faster than it erases:** the cosmic background is 3.6×10⁹ times hotter than the hole. *Standard.*

## 2. Content: the stack as a binary encoder

**The rule.** For weak films the reflected wave is the input passed through

    S(z) = y₀ / (1 − z/2),        z = e^(2ika).

In time, with samples 2a apart, this is e_n = s_n + e_(n−1)/2, so

    e_n = Σ_j 2⁻ʲ s_(n−j).

If the samples are bits, e_n is the binary number b_n.b_(n−1)b_(n−2)…. The newest sample is the leading digit; each older one has moved one place to the right. Older information is not destroyed. It is pushed into less significant digits, one place per step, which is the "one bit per step" decay of `LEAF_FILM_STACK.md` §14 seen from the other side.

| Check (`encoder.py`) | Result |
|---|---|
| 64 random bits sent in as short pulses; echo sampled once per pulse | Equals the binary number to 0.01 of one bit (y₀ = 0.01) |
| Example: bits 1,1,1,1,1,1,1,0 | Echo samples 1.000, 1.496, 1.743, 1.867, 1.928, 1.959, 1.975, 0.982 |
| Decoding with s_n = e_n − e_(n−1)/2 | 0 errors in 64 bits |
| Strong films, y₀ = 1 | 0 errors with the same decoder; the reflectivity stays between 0.27 and 0.50 at every frequency |

**The bias.** With internal reflections included, the ratio of successive pulses is:

| y₀ | First ratio | Late ratio |
|---|---|---|
| 0.01 | 0.496 | 0.500 |
| 0.1 | 0.465 | 0.502 |
| 0.5 | 0.356 | 0.523 |
| 1.0 | 0.267 | 0.560 |
| 2.0 | 0.167 | 0.624 |

The first pulse stands out more as the films strengthen (its ratio to the next is 4/((4 + y₀)(2 + y₀)) exactly), and the later pulses fall more slowly than 1/2, because waves bouncing between films arrive late.

**What comes back.**

- The stack colours the spectrum by a factor 2 where the films add (the comb teeth) and 2/3 between them.
- The barrier removes everything below its top. That part of the content goes into the hole.
- By Shannon's formula an echo with signal-to-noise ratio 5 carries 2.4 bits about one known waveform, and at most 18 bits however it is spread. At signal-to-noise ratio 2 it is 1.2 bits.

**Where the energy goes** (first comb trough / tooth):

| y₀ | Reflected | Absorbed in the films | On to the horizon |
|---|---|---|---|
| 0.1 | 0.1% / 0.8% | 18% / 17% | 82% / 83% |
| 0.5 | 2% / 11% | 60% / 44% | 38% / 44% |
| 0.7 | 4% / 17% | 70% / 48% | 26% / 35% |
| 1.0 | 7% / 25% | 77% / 50% | 15% / 25% |

At the strength needed for a detectable echo (y₀ near 0.7) the films absorb about half of what passes. The stack is then not a small correction to the horizon; it does most of the absorbing.

## 3. Spreading across the horizon

**What the model does now.** The films are uniform over the sphere and the waves are linear, so each angular pattern (ℓ, m) is reflected on its own. A quadrupole stays a quadrupole. Nothing is mixed across the horizon. *Derived.*

**The tree.** Film n sits at proper height h_n = 2⁻ⁿ/κ above the horizon. A signal with exterior frequency of order κ has local frequency κ·2ⁿ there, so the film can hold transverse structure down to a scale of order h_n. Taking h_n as the cell size:

    cells(n) = A/h_n² = Aκ²·4ⁿ.

| Film | Height above the horizon | Cells | log₂(cells) |
|---|---|---|---|
| 1 | 219 km | 7.8 | 3.0 |
| 10 | 428 m | 2.0×10⁶ | 21.0 |
| 107 (outermost film of the stack) | 2.7×10⁻²⁷ m | 5.1×10⁶⁴ | 215.0 |
| 133.31 | 3.2×10⁻³⁵ m, or 2.00 Planck lengths | 3.6×10⁸⁰ = I_H | 267.6 |
| 134.31 (the floor; author, 2026-10-10) | 1.6×10⁻³⁵ m, exactly one Planck length | 1.4×10⁸¹ = 4·I_H | 269.6 |

- The film on which the cell count equals the horizon information is n_P = ½·log₂(I_H/Aκ²) = 133.31. It lies 26.3 steps (26.6 ms, source frame) below the outermost film.
- Down to film n_P and back takes 873.7 GM/c³. The scrambling time ln(I_H)/κ is 876.9. So the scrambling time is the round trip to the film that has one cell per unit of horizon information.
- The cell size is "of order" h_n. A different numerical factor moves n_P by a fraction of a step.
- With the floor at one Planck length, n_P is the first film above the floor, each floor cell holds ¼ nat, and the round trip to the floor itself is 875.8 GM/c³ (`EVAPORATION_LOG_SPACE.md` §2).

**Mixing within a film.** *Proposal:* let a film's transverse transport be diffusion with the viscosity it already has, D = η/(Ts) = 1/(4πT_local) for the black-hole value. In exterior time that is D_n = α_n²/2κ.

- One cell is crossed in 2/κ (2.9 depth steps) on every film, whatever its depth.
- The whole sphere is another matter: film 5 would take 0.4 s, film 20 about 4×10⁸ s, film 107 about 10⁶¹ s.
- Only films above n = 4.7 would mix the whole sphere within the scrambling time, and the stack starts at 107.

So, seen from outside, the stack scrambles in depth and is frozen across the sphere. *Updated 2026-10-11:* this is true of transport inside a film. The field outside does spread a deposit over the sphere, with the position surviving at weight (lapse at source / lapse at viewer)²; see `MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §6. *Standard, for comparison:* in the membrane picture the image of a conserved charge on a fixed film does spread over the whole horizon in a time of order ln(r_H/h_n)/κ, one doubling per depth step. That spreading is carried by the fields outside, not by diffusion on the film. Whether IHD's films have such a mechanism is open.

## 4. The cost of erasure

**One bit.** *Standard, plus one IHD postulate.* Erasing one bit at temperature T releases at least kT·ln 2 of heat (Landauer). *IHD postulate:* the erasure heat equals this minimum. At the Hawking temperature, absorbing exactly kT_H·ln 2 raises the horizon entropy by ln 2 (first law), which is an area of 4·ln 2 = 2.77 Planck areas (Hawking's ¼ = 1/4ℓ_P² nat per area, counted per bit by 't Hooft 1993; Bekenstein 1973's own coefficient would give 8π ℓ_P² per bit). *Corrected 24 October 2026: this line earlier credited the area per bit to Bekenstein and read Landauer's bound as an equality without saying so.* The corpus's own conversion, bits = A/(4ℓ_P²·ln 2), is the same statement. The second law is kept bit for bit: what the outside can no longer read, the horizon gains.

| Quantity | Value |
|---|---|
| Hawking temperature | 8.3×10⁻¹⁰ K |
| Energy per bit, kT_H·ln 2 | 8.0×10⁻³³ J, or 5.0×10⁻¹⁴ eV |
| Area per bit | 2.77 Planck areas |
| Entropy added by one absorbed 220 graviton, 2πk/κ | 3.9 nats, or 5.6 bits |
| Frequency below which a quantum adds less than one bit | κ·ln 2/2π, or 11 Hz in the horizon frame |
| Erasing down to one part in I_H | 267.6 bits; 2.1×10⁻³⁰ J |
| Power at one bit per depth step, kT_H·κ | 7.9×10⁻³⁰ W |

**Why this is consistent with IHD.** Horizon sector Rev2 (postulate 5) holds that the fine-grained accounting preserves information and that apparent loss is restriction to a sector. Section 2 shows the encoder itself is reversible. What is "erased" is what the outside can still read, and the horizon's entropy rises to match.

**Rates.** *Derived from standard bounds.* A single thermal channel at T_H can carry at most (π/12)(kT_H)²/ħ of power and κ/12 nats of entropy per unit time. Erasure at one bit per step makes heat 24 times faster than one channel can remove it, and entropy 12 times faster. So the heat of erasure is banked as horizon area and comes back out as thermal radiation only slowly. Each unit of energy radiated at T_H carries at least 1/T_H of entropy, so the second law holds on the way out too.

For scale, the blackbody estimate of the Hawking power of a non-spinning hole of this mass is 2.3×10⁻³² W.

**For a real signal the margin is enormous.** Absorbing even a hundredth of a solar mass of wave energy raises the horizon entropy by about 2×10⁷⁷ bits, against the few bits of section 2 that an echo could return.

## 5. Hawking radiation as the heat of erasure

Code: `ringdown/hawking_emission.py`. The author's identification (2026-10-10): the heat of erasure is the Hawking radiation, and this is why a black hole radiates at all.

**What the identification fixes.**

- **The total.** By the first law, radiating energy dM at T_H at the Landauer bound erases dM/(kT_H·ln 2) = dS/ln 2 bits. Over its life the hole can erase exactly its entropy in bits, A/(4ℓ_P²·ln 2). For this remnant that is 5.2×10⁸⁰ bits. *Derived from the first law, given the IHD postulate that erasure heat meets Landauer's bound with equality (Landauer proves only the bound).*
- **The rate.** The luminosity sets the number of bits erased per second, L/(kT_H·ln 2).

**The luminosity, computed.** Gravitons in the ℓ = m = 2 mode, from the greybody factors of `LEAF_FILM_STACK.md` §9:

| Quantity | Value | Check |
|---|---|---|
| No spin, ℓ = 2 gravitons | 3.80×10⁻⁶ ħc⁶/G²M² | Page (1976) gives about 2% of 2.0×10⁻⁴, that is 4×10⁻⁶, for all ℓ |
| Spin 0.68, ℓ = m = 2 gravitons | 2.93×10⁻⁴ ħc⁶/G²M² | 11% of it comes from below ω = mΩ_H (spontaneous superradiance) |
| For 62.7 solar masses | 3.2×10⁻³¹ W | About what one thermal channel at T_H can carry (3.3×10⁻³¹ W) |
| Energy divided by kT_H·ln 2 | 41 per second | One every 24 depth steps |
| Heat: 16% of that energy | 6.6 bits per second | One bit every 150 depth steps |

Spin raises the output of this one mode about 77 times above the whole non-spinning ℓ = 2 graviton power, because the mode's frequency in the horizon's frame is low while its frequency at infinity is high enough to cross the barrier. Other modes and photons are not included, so the total is larger.

**Heat and work.** A quantum of energy ħω and angular momentum mħ lowers the horizon entropy by 2πk/κ, with k = ω − mΩ_H, so only the fraction k/ω of its energy is heat. The rest is rotational work, which slows the hole and erases nothing. For this mode the heat is 16% of the luminosity. The erasure rate is therefore 6.6 bits per second, not the 41 an earlier version of this note gave.

**How this sits with section 4.** The encoder's clock is one bit per step; the radiation carries heat away at one bit per 150 steps in this channel. A signal's readable contrast fades at the clock rate, the heat goes into the films and the horizon, and it comes back out at the slower rate. The two statements describe different things and do not conflict.

**Films that absorb must also emit.** *Derived; computed in `EVAPORATION_LOG_SPACE.md` §5.4.* A passive stack in equilibrium at the hole's temperature radiates in proportion to what it absorbs. At y₀ = 0.7 the films are the source of 72% of the radiation and the floor of the rest. The total falls by 2%, and the spectrum becomes a comb with the echo spacing.

**The hole is cold, and the sky is not.**

| Quantity | Value |
|---|---|
| Background temperature at the source | 2.97 K |
| Hawking temperature of the remnant | 8.3×10⁻¹⁰ K, lower by a factor 3.6×10⁹ |
| Background power absorbed | about 1.3×10⁷ W, adding 1.6×10³⁹ bits of horizon entropy per second |
| Absorbed against radiated (this graviton channel) | 4×10³⁷ |

Today the remnant takes in far more than it gives out. It radiates, as any body at a temperature does, but on balance it is being written to. The two balance only when the background has cooled by 3.6×10⁹.

**What is and is not established.** The bookkeeping is exact and the rate follows from the luminosity. The reverse derivation, from the film model to the radiation, is attempted in `EVAPORATION_LOG_SPACE.md` §6. It gives the thermal form, a temperature proportional to surface gravity and the rates, and leaves one number to be put in: the 2π of the Hawking temperature, which is the same input as ¼ nat on each floor cell.

**The far future.** With the band tied to the background temperature, the outermost film leaves the band each time that temperature halves. The author has fixed the floor of the well at exactly one Planck length (2026-10-10), so the stack does not sink further: after 27.6 halvings (about 335 billion years) the last film has left and the hole has no films and no echoes (`EVAPORATION_LOG_SPACE.md` §5.3).

## 6. Decisions

| # | Question | Status |
|---|---|---|
| 1 | Sideways transport on a film | **Mirrors heat transport** (author, 2026-10-10): diffusion, as in Rev3 §17. With the film's own diffusivity: one cell per 2/κ, frozen across the whole sphere as seen from outside (section 3). |
| 2 | Cell size | **The film's height above the horizon** (author, 2026-10-10). The tree of section 3 and the round-trip reading of the scrambling time stand. |
| 3 | Heat of erasure and Hawking radiation | **Identified** (author, 2026-10-10): this is why a black hole radiates. Totals and rate are in section 5; the reverse derivation is attempted in `EVAPORATION_LOG_SPACE.md` §6 and closes except for one number. |
| 4 | Floor of the well | **Exactly one Planck length above the horizon; nothing lower** (author, 2026-10-10). It absorbs everything, and each of its cells holds ¼ nat, from the entropy–area relation. Consequences in `EVAPORATION_LOG_SPACE.md` §2. |
| 5 | Light | **The films act on light**; the interior past the horizon edge is an accessibility denial gate (author, 2026-10-10). What happens to two bits carried by light is worked out in `LIGHT_AND_SOURCES.md`. |

Still open: the diffusivity itself (taken here as 1/4πT, which assumes each film carries the membrane's entropy per area), and whether anything spreads information over the whole horizon faster than diffusion.

## 7. Limits of this note

- Section 2 is the stack alone, in flat space. The barrier and the real source are in `LEAF_FILM_STACK.md` §12–13.
- The tree of section 3 rests on taking the cell to be as wide as the film is high, which is an order-of-magnitude statement.
- The diffusion constant assumes each film carries the membrane's entropy per area. Nothing in the corpus fixes it.
- Nothing here is quantum: no entanglement, no out-of-time-order correlators. "Scrambling" means the decay of what the outside can read, as in Rev2 eq. 122.
- The binary structure is the author's input. It is not derived and has not been tested against data.
