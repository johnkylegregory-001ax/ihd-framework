# Gravitational collapse in stages: the object as information density

Working note. It assembles, as a single stage-by-stage account, what the corpus
already fixes about gravitational collapse, horizon formation, and the fate of
what falls in. The through-line is the author's decision D16-11 / decision 11 of
`LIGHT_AND_SOURCES.md`: **a black hole is primarily information density, nearly
the same across all holes; its content is not really mass.** Every stage below
is read on that invariant, not on the mass.

It builds on, and does not replace, the model notes it cites: `HORIZON_DEFINITION.md`,
`LEAF_FILM_STACK.md`, `ENCODER_SCRAMBLING.md`, `EVAPORATION_LOG_SPACE.md`,
`LIGHT_AND_SOURCES.md`, `MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md`, and the
accessibility-collapse treatment of cosmology Rev 11 (§§11–21, Experiment 10).
Checkable numbers are reproduced in `notebooks/rev-staged-collapse.Rmd` and come
from `ringdown/*.json` and `cosmology/*.json`.

Statements are marked **derived** (from the model, checked numerically),
**standard** (established physics, quoted), or **proposal** (mine, for the
author to decide). Numbers are for the GW250114 remnant (62.7 solar masses,
spin 0.68, redshift 0.09) unless stated. Units G = c = M = 1 in the horizon
sections; depth d is the tortoise coordinate, blueshift α⁻¹ = e^{κd}; one depth
step ("tick") is a = ln2/κ.

---

## 0. Why information density, not mass

*Derived; `LIGHT_AND_SOURCES.md` §9, Rev 16 eq. 18 (the ledger).*

The quantity that is the **same for every black hole** is information per unit
horizon area:

    rho_I^H = 1 / (4 l_P^2 ln2) = 1.3807e69 bits per square metre
           ( = 1/(4 l_P^2) = 9.57e68 NATS per square metre ),   one quarter nat per cell.

[Units corrected per the collapse review (18 Oct 2026) §9: `1/(4 l_P^2)` is
nats/m^2; the literal bit density carries the `1/ln2`. One Planck-area cell holds
1/4 nat = 1/(4 ln2) bit; a full bit is 4 ln2 = 2.77 cells.]

Mass is not invariant. Across real holes the information per unit area does not
change by one part; the **mass per unit area changes by 48 powers of ten**
(`LIGHT_AND_SOURCES.md` §9): 1.8e21 kg/m² for a 10-solar-mass hole, 2.8e12 for
M87\*, whose mean interior density (0.44 kg/m³) is thinner than air. Reading the
object by its mass hides this; reading it by its surface information makes it
one law.

So a black hole is **two integer counts**, not a mass (Christodoulou, rewritten):

    (M / M_Planck)^2 = N / 16pi + 4pi j^2 / N,     j <= N / 8pi,

with N the number of floor cells and j the spin in units of ħ. Mass is an
*output* of the two counts. The depth of the well is ½·log₂(N/π) bits; the
temperature, the lifetime, and the number of film layers all follow from N.
Newton's constant itself is a statement about this surface density (Rev 9.2,
Rev 7.1): G = c³/(4ħ·rho_I^H) = c³ l_P²/ħ.

The staged account below never asks "how does matter get dense enough." It asks
**how a region loses the accessible volume it occupies and is forced onto a
surface that stores a fixed information density**, and then **what becomes of
the information, light, and matter that cross that surface, layer by layer.**

---

## Stage 1 — A star with the right properties: losing accessible volume

*Accessibility collapse: cosmology Rev 11 §§11–21 (Experiment 10); the
`<W>`/D_I machinery of `rev-cosmo-11.md`.*

Rev 11 treats collapse not as mass compression but as the **loss of
accessibility** along a congruence falling toward where a horizon will form. The
observable is the operator-access weight `<W>_rho = Tr(rho W_acc)`, 0 ≤ W ≤ I,
and the **accessibility depth** `D_I = -ln <W>`. As a surface falls, the
redshift of a signal it emits grows; the accessible fraction `<W>` of what it
carries falls with it.

- **Differential accessibility.** `X_A = dD_I/dZ = -d ln<W>/d ln(1+z)` measures
  how fast access is lost per e-fold of redshift (Rev 11 §9). The elasticity
  reading `X_A = p` gives `<W> ∝ (1+z)^{-p}`.
- **The horizon condition is an integral, not a radius.** A horizon forms where
  access is lost completely along the congruence (Rev 11 §15):

      <W>_H = 0   iff   integral X_A dZ = +infinity.

  A power-law loss `X_A ∝ Z^{-q}` with q > 1 leaves residual access (no
  horizon); q < 1 gives complete loss (a horizon). The "right star" is one whose
  collapse drives `X_A` into the complete-loss class.
- **For a freely collapsing surface** (Rev 11 §14), the near-horizon limit gives
  `ℓ_I → ℓ/(2p)` and `<W> ∝ ℓ^{2p}`: the accessible content vanishes as a power
  of the proper distance to the forming horizon, a factor 2 steeper than for a
  static hovering surface.

**Read in information-density terms:** collapse is the process by which the
accessible information of a volume is squeezed toward zero while the quantity per
unit *area* of the forming horizon climbs to the universal `1/(4l_P²)`. The star
does not "become mass"; its accessible volume closes, and its content is handed
to a surface. What is lost to the outside (`<W> → 0`, `D_I → ∞`) is exactly what
the horizon's area must account for.

**Forward Time.** The one-way character is built in: `u^μ ∇_μ D_I = Γ_I ≥ 0`
(Rev 9.1 §18, Rev 11 §20). Accessibility can only be lost along the flow, never
spontaneously regained. This is the arrow that makes "crossing" irreversible for
the outside before any horizon has even formed.

---

## Stage 2 — Horizon formation: the surface and its floor

*Standard + `EVAPORATION_LOG_SPACE.md` §2; author's decisions 2026-10-10.*

Once access is lost, the content sits on a surface with a definite internal
structure — not a single sharp membrane but a **well of depth**, bounded below
by a floor:

- **The floor** is exactly **one Planck length** above the leaf. It absorbs
  everything and stores `1/4` nat per cell (from the area law, decision 3). The
  floor has `A/l_P² = 4·I_H` cells; the film that holds exactly `I_H` cells
  (cells 2 l_P across) is the first film above it (`ENCODER_SCRAMBLING.md` §3).
- **Every hole is identical at the floor.** The floor is at `T_P/2π = 2.3e31 K`
  for every black hole. Holes differ only in **how many rungs** sit above the
  floor (`EVAPORATION_LOG_SPACE.md` §2). This is the information-density
  statement made concrete: the floor is the same surface everywhere; the mass is
  only the rung count read from the top.
- **The well depth** in bits is `log₂(1/κl_P)` = 134.31 for this remnant. The
  Hawking temperature is the floor's temperature seen from the top of the well:
  `T_H = (T_P/2π)·2^{-depth}` = 8.33e-10 K. **A hole is cold because its well is
  deep** — i.e. because it holds many bits — not because it is heavy.

The causal boundary of no return is the **event horizon** (the leaf), a global
surface whose identification needs the full future geometry; in a dynamical
collapse it need not coincide with the trapping horizon (collapse review §5).
The response structure — the stack that intercepts what falls in — begins one
Planck length *outside* that boundary and runs up through the well. **The
outermost film is the first IHD *response* level, not the point of no return: it
lies outside the horizon and can in principle scatter a signal back out.** There
are many films below it, each with its own layer of cells and its own share of
what passes, down to the floor one Planck length above the leaf. [Corrected per
the review: do not equate "first response layer" with "no-return boundary."]

---

## Stage 3 — The 2ⁿ layers: the film stack as a quad-tree

*Derived; `LEAF_FILM_STACK.md` §13, `ENCODER_SCRAMBLING.md` §3.*

The well is a **binary stack**: film n sits where the blueshift is 2ⁿ, at height
`h_n = 2ⁿ l_P` above the floor, with strength that halves per film (registered
law) — one film per **bit of depth**, spacing `a = ln2/κ`.

The transverse structure is a **quad-tree**: each film has four times the cells
of the one above it, because its proper height (hence its resolvable cell size)
halves:

    cells(n) = A / h_n^2 = A kappa^2 * 4^n.

So the stack is "2ⁿ layers" in depth and **4ⁿ cells per layer** across. The
remnant's stack:

| Film n | Height above horizon | cells (log₂) |
|---|---|---|
| 1 | 219 km | 3.0 |
| 10 | 428 m | 21.0 |
| 107 (outermost) | 2.7e-27 m | 215.0 |
| 133.3 (= I_H cells) | 2.00 l_P | 267.6 |
| 134.3 (floor) | 1 l_P | 269.6 (= 4·I_H) |

The number of films is set by how far the hole's temperature sits below the sky's
(`EVAPORATION_LOG_SPACE.md` §2): `films = log₂(T_sky/T_H) − 2.65` (ħ band),
rounded up — 30 for this remnant. **A film is one doubling of the gap between
what the sky delivers and what the horizon can hold.** A heavier hole simply has
more rungs, all added at the bottom; the surface information density per cell
never changes.

---

## Stage 4 — What crosses, layer by layer

The outermost film is the first *response* level (the causal no-return boundary
is the event horizon, below the whole stack), but **what** reaches each
successive layer, and what it becomes, differs for information, light, and
matter. All three obey the same stack rule; they differ only in how they are
read.

### 4a. Information

*Derived; `ENCODER_SCRAMBLING.md` §2, `LEAF_FILM_STACK.md` §14.*

The stack is a **binary encoder**. Sampled once per round trip, the reflected
amplitude is

    e_n = s_n + e_{n-1}/2    =>    e_n = sum_j 2^{-j} s_{n-j},

the binary number whose digits are the past samples, newest first. Each older
bit is pushed one place less significant **per depth step** — "one bit per tick."
The code is reversible (`s_n = e_n − e_{n-1}/2`, 0 errors in 64 bits): no
frequency is lost. Information is not destroyed at a layer; it is **redistributed
deeper**, into less significant digits, and onto exponentially more cells
(the 4ⁿ tree).

What the *outside* can still read fades at the tick rate. That fading, to a
resolution `ε = 1/I_H`, is the scrambling time (Stage 5). The fine-grained
content is preserved on the films and the floor — this is Rev 2 postulate 5,
restriction-not-loss.

### 4b. Light and radiation

*Derived; `LIGHT_AND_SOURCES.md` §§3–5. Decision: the films act on light.*

A film is a **resistive sheet** (surface conductance y in units of 377 Ω); the
floor is a 377 Ω sheet with nothing behind it, which absorbs everything. A light
wave is **deposited through the layers, less in each.** At the registered
strength y₀ = 0.7, the deposit by layer is:

| Film 1 | 2 | 3 | 4 | 5 | ... | floor | returns |
|---|---|---|---|---|---|---|---|
| 39.0% | 13.9% | 5.9% | 2.7% | 1.3% | → | 28% | 7.6% |

- **Two bits carried by one photon end in one place** (probabilistic): outermost
  film 39%, a deeper film 25%, the floor 28%, back outside 7.6%.
- **Two bits carried by a strong pulse are copied into every layer** and come
  back as a single fading four-level number, readable from outside for ~30 round
  trips (61 ms) before the levels merge into the noise.
- There is **one stack for all waves.** A photon more energetic than the sky
  tops the band higher up but still meets the same films (decision 8). Light
  obeys the same encoder as gravity, with **no parity factor** (both
  polarisations share the wave equation).

Consequence — a **prediction**: black holes are not perfectly black to light;
they return the first-column fraction after the echo delay (`LIGHT_AND_SOURCES.md`
§6). Cyg X-1 bounds it: < 0.72% returned, i.e. y₀ < 0.31.

### 4c. Matter

*Derived (ledger) + standard; `LIGHT_AND_SOURCES.md` §§7–9, Rev 16 eq. 18.*

Matter is read on the **ledger**, not as stuff piling up. What a horizon holds is
entirely a surface account:

    M = 2 T_H S + 2 Omega_H J,     2 T_H S / M = sqrt(1 - a^2).

For this remnant 73.3% of the mass is the heat (information) term and 26.7% is
rotation; **nothing from the interior enters.** When matter or waves cross, the
measured response is the change in that surface account:

- The merger (33.6 + 32.2 → 62.7 solar masses) **writes 1.9e80 new bits** — a
  57% increase — and that written-information increase *is* the measured area
  increase of GW250114.
- The energy radiated is exactly the drop in the ledger: the heat term fell by
  19.8 solar masses, of which 16.7 went to the remnant's spin and 3.1 (4.7%) to
  waves. With no new bits written it could have radiated 29%; it wrote bits
  instead.

So "matter crossing a layer" is, in information terms, **new floor cells being
written**: one absorbed 2 eV photon adds 4.0e13 bits (1.1e14 new cells) — the
room made is 2e13 times the message. Matter never occupies the interior volume;
its content is transcribed onto the growing surface at the universal density.

---

## Stage 5 — Scrambling: redirection along the 2ⁿ paths

*Derived; `LEAF_FILM_STACK.md` §14, `ENCODER_SCRAMBLING.md` §§3–4,
`ringdown/scrambling.json`, `ringdown/horizon_tree.json`.*

Scrambling is **not erasure**; it is **redirection**. What falls in is reflected
along the 2ⁿ depth paths of the stack, returning as a pulse train with amplitudes
∝ 2⁻ʲ at delays 2ja. Because information is quadratic in the carrier (Rev 2
postulate 4), the *readable* content falls as 4⁻ʲ — one bit per depth step:

    I(t) ∝ 2^{-t/a} = e^{-kappa t}.

- **The clock.** The resolution threshold `ε = 1/I_H` (Rev 2 eq. 123) gives the
  scrambling time `t_scr = a·log₂ I_H = ln(I_H)/κ` = 876.9 GM/c³ = 0.271 s
  (source frame). This is the standard **fast-scrambling time** `(1/2πT_H)·ln S`,
  and the decay rate κ = 2πT_H is the Maldacena–Shenker–Stanford chaos bound,
  reached because of the two binary choices together (spacing and strength).
- **Scrambling is the round trip to the floor.** `t_scr` equals the time to fall
  to the floor (the film with `I_H` cells) and back, 875.8 vs 876.9 GM/c³
  (`horizon_tree.json`). The 2ⁿ depth paths *are* the scrambling paths:
  information is routed down the quad-tree, each step quartering what the outside
  can read and quadrupling the cells it is spread over.
- **Redirection in depth, frozen across the sphere (as transport).** Diffusion on
  a film crosses one cell in 2/κ but takes ~10⁶¹ s to cross the whole sphere at
  film 107; the stack scrambles in **depth**, not laterally (`horizon_tree.json`
  `diffusion`). *Updated (Rev 16.1 §6):* the field *outside* does spread a
  deposit over the sphere, with position surviving at weight
  `(lapse_source/lapse_viewer)² = (κl_P)² ≈ 1/I_H` — the very threshold Rev 2 eq.
  123 needed, now derived.

The echo delay (696.8 GM/c³, twice 107 steps) is 0.79 of the scrambling time:
the observable echo probes the upper part of the same path structure that
scrambling runs to the bottom of.

---

## Stage 6 — Information transfer and Hawking radiation

*The author's identification (decision 3 of `ENCODER_SCRAMBLING.md`): the heat
of erasure is the Hawking radiation. Derivation: `EVAPORATION_LOG_SPACE.md` §6.*

Scrambling redistributes; **erasure** is what costs energy and what the hole
radiates. The two are linked by Landauer + the first law + Kirchhoff:

1. **Erasing one bit costs `kT_H ln2`, which buys exactly one bit of horizon
   area** (Landauer's minimum, met with equality by IHD postulate; Hawking's ¼ per
   't Hooft's bit count, not Bekenstein's coefficient): the second law is kept bit-for-bit — what the
   outside can no longer read, the horizon gains (`ENCODER_SCRAMBLING.md` §4).
2. **Whatever absorbs must radiate**, in proportion, at its own temperature
   (Kirchhoff/Nyquist/Callen–Welton). The films absorb, so the films emit; a
   noise source on any film re-radiates its absorption to ten digits
   (`EVAPORATION_LOG_SPACE.md` §5.4). **All of the Hawking radiation is thermal
   noise of the films and floor** — the membrane/stretched-horizon picture, with
   the floor as the stretched horizon.
3. **The rate is one pure number per channel.** On the hole's own clock the
   entropy lost per tick is `∫ x Γ(x)/(e^{2πx}−1) dx`; an open channel gives
   exactly **1/24** (`log_space.json`). The encoder *fades* a signal at one bit
   per tick; a channel *carries heat away* at 1/24 bit per tick — the same "24"
   (`EVAPORATION_LOG_SPACE.md` §3). With photons+gravitons a non-spinning hole
   loses one bit per 265 ticks; the radiation carries 1.49 bits out for each bit
   the horizon loses, so evaporation has room for everything the hole held with
   half again to spare (Rev 2 postulate 5).
4. **Heat and work.** For a spinning hole only the fraction `k/ω` of a quantum's
   energy is heat (k = ω − mΩ_H); the rest is rotational work that erases
   nothing. For the ℓ=m=2 graviton channel the heat is 16% of the luminosity, so
   the remnant erases **6.6 bits/s**, not the 41 an energy-only count gives.

**The information-transfer/radiation relationship, stated plainly:**

- *Fast channel (scrambling):* what the outside can read fades at **κ = one bit
  per tick** — redistribution down the 2ⁿ paths, no energy cost.
- *Slow channel (erasure/Hawking):* the horizon returns the banked content as
  thermal radiation at **~1/265 bit per tick** — this costs `kT_H ln2` per bit
  and is the Hawking flux. The heat made by erasure cannot leave as fast as it is
  made (24× faster than one channel can carry it), so it is **banked as area and
  released slowly** (`ENCODER_SCRAMBLING.md` §4, `horizon_tree.json` `emission`).

The two rates do not conflict: one is the fading of a *readable copy*, the other
is the energetic *return of the banked content*.

**The missing number.** The derivation closes except for one constant: the model
gives `T_∞ = ħκ/(b·k)` and needs `b = 2π`. That is the **same input as ¼ nat per
floor cell** — the area-law coefficient (`EVAPORATION_LOG_SPACE.md` §6). Fix the
information density per cell and the temperature, the spectrum, and all the rates
follow. This is why the object must be read as information density: the one
number the whole radiation sector rests on is a number *about the surface
information*, not about mass.

**Today the hole is written to, not erased.** The sky is 3.6e9 times hotter;
~3e18 channels are open to the background, and each absorbed photon adds 2.7e9
times the entropy it carried (`EVAPORATION_LOG_SPACE.md` §5.2). Net erasure
(Hawking-dominated) begins only after the sky cools by 2^31.6, in ~383 billion
years. The last film leaves the band at 2^27.6 (~335 billion years); after that,
no echoes.

---

## Stage 6b — The conservation law: one bit in, one bit out, throttled

*Derived + standard; `ENCODER_SCRAMBLING.md` §4–5, `EVAPORATION_LOG_SPACE.md` §3,
`ringdown/horizon_tree.json`.*

The clean statement the whole account converges on: **one bit crossing = one cell
written = one bit the hole can eventually radiate.** It is the same conservation
law read in three places.

- **In.** A bit that crosses raises the horizon entropy by exactly `ln2`, which
  is **one bit** of capacity = `4 ln2 = 2.77` Planck areas (Landauer at equality,
  an IHD postulate + the first law + Hawking's ¼ as counted by 't Hooft 1993). What the outside can no longer read, the surface holds. The
  second law is kept bit-for-bit.
- **Out, in principle.** Over its life the hole can erase **exactly its entropy
  in bits**, `A/(4 l_P^2 ln2)` = 5.2e80 for the remnant. The radiation even
  carries **1.49 bits out per bit the horizon loses**, so it has room for
  everything the hole held, with half again to spare — the headroom Rev 2
  postulate 5 (restriction, not loss) requires for a unitary account.
- **Out, in practice: a stupid amount of time.** On the hole's own clock an open
  channel carries only **1/24 bit per tick** (`∫x/(e^{2πx}−1)dx = 1/24`); through
  the barrier, photons+gravitons give **1 bit per 265 ticks**. So

      lifetime in ticks = (entropy in bits) / r = 265 x (entropy in bits),

  nothing else entering — ~2.9e72 years for this remnant. The heat of erasure is
  produced **24x faster than one channel can carry it away**
  (`horizon_tree.json` `emission`), so it is **banked as horizon area and dripped
  back thermally**. The information is never trapped; it is **throttled**. Fast
  channel (scrambling, Stage 5): the readable copy fades at κ, one bit per tick,
  at no energy cost. Slow channel (erasure/Hawking, Stage 6): the banked content
  returns at ~1/265 bit per tick, costing `kT_H ln2` each. The two rates measure
  different things — a readable copy fading versus the energetic return of stored
  content — and do not conflict.

## Stage 7b — Adding mass without changing density

*Derived; `LIGHT_AND_SOURCES.md` §9.*

Why black holes take on more and more mass at their horizons with no change in
"density": **because the conserved density is surface information, not
mass/volume.** When anything crosses, the surface simply **writes more cells at
the fixed `1/(4 l_P^2)` = ¼ nat per cell**. The area grows (∝ M²), the cell
count N grows, but **info per cell and info per area never move** — the GW250114
merger wrote 1.9e80 new bits (+57%), and that written-information increase *is*
the measured horizon-area increase.

Meanwhile the **mean interior (volume) density falls as 1/M²**: a 10-solar-mass
hole is 1.8e17 kg/m³ inside; M87\* is 0.44 kg/m³, thinner than air. "Marginally
more mass without impact on density" is exactly this — mass is `√N` read from the
top of a `½log₂(N/π)`-deep well, so piling on bits deepens the well and widens
the surface but leaves every cell holding the same ¼ nat. **Density-as-mass/
volume is a non-invariant artifact that collapses with 1/M²; density-as-info/
area is the conserved invariant that never changes.** This is the whole reason
the object must be described as information density: it is the only reading in
which "what a black hole is" stays fixed as it grows.

## Stage 7 — The lifecycle on the information ledger

*Derived; `EVAPORATION_LOG_SPACE.md` §4.*

Evaporation takes the well apart **one level at a time**, read entirely on the
information count:

- Each **halving of the mass** removes one rung, erases **three quarters** of the
  remaining bits, quarters the floor cells, and divides the remaining lifetime by
  8.
- Lifetime in ticks = (entropy in bits)/r = 265 × bits; nothing else enters.
- The end is at `κl_P = 1` → `M = M_Planck/4`, horizon area π Planck areas, 1.1
  bits. The hole is then as hot as its own floor and the model says nothing
  beyond.

The entire arc — formation, layer structure, scrambling, radiation, evaporation
— is one monotone statement about **N, the floor-cell count**: it rises when
anything crosses (bits written), falls as the hole radiates (bits erased), and
the mass is only `√N` read from the top of a well `½log₂(N/π)` deep. The object
was never mass; it is an information surface whose cell density is fixed and
universal.

---

## Open items this staging inherits (unchanged)

- **y₀** — the leaf's strength — has no value or lower bound (Rev 16.1 N1). It
  sets both the echo size and the returned-light fraction. Until bounded, no
  layer-deposit fraction in Stage 4 is pinned and H3 is undefinable.
- **The wave entering the horizon (N2)** — the share of the merger signal that
  came up through the barrier — is the largest unknown for Stage 4c.
- **b = 2π** (Stage 6) is an input (the ¼-nat area coefficient), not derived.
- **Lateral spreading mechanism** — whether anything mixes information across the
  whole sphere faster than diffusion (beyond the `(κl_P)²` deposit weight) is
  open.
- Whether the **cosmological** horizon carries a film stack is left open
  (D16.1-12).

These are exactly the gates the convergence revisions (16.2 / later) are meant to
move. Reading the object as information density is what makes each gate a
statement about N, the surface, and its ¼-nat cells — testable rather than
metaphysical.
