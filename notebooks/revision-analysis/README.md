# Numerical checks

> **Whole-framework overview:** [framework/FRAMEWORK_MODEL.md](framework/FRAMEWORK_MODEL.md) (theory as it stands, sources, errata, open items).

The [current research baseline](../corpus/CURRENT_STATUS.md) records which later revisions amend the calculations below. In particular, Revision 16.1 changes the band convention to `L_log = 73.028468`; older numerical checks that explicitly state `73.94740646` retain their original historical inputs.

The [microscopic derivation and PSD gate audit](PSD_GATE_AUDIT.md) tests what the accepted equations actually determine. It records the remaining normalization and coherence freedom without treating a constructed example as a physical PSD.

The map of where IHD departs from ΛCDM and standard gravity, and which departures are testable, is in [TESTABLE_DIFFERENCES.md](TESTABLE_DIFFERENCES.md).

Working notes with derivations and the author's decisions: [HORIZON_DEFINITION.md](HORIZON_DEFINITION.md), [LEAF_FILM_STACK.md](LEAF_FILM_STACK.md), [ENCODER_SCRAMBLING.md](ENCODER_SCRAMBLING.md), [MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md](MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md), [NORMALISATION.md](NORMALISATION.md), [PB1_CLOSURE.md](PB1_CLOSURE.md).

Independent calculations against the corpus, run on 2026-10-10. Each script writes a `results.json` next to it.

## 1. Jewel occupation laws against Haldane–Wu (`jewel/`)

All three laws use Wu's counting, `W = Γ(N + d) / (Γ(N + 1) Γ(d))` with `d = G·y(n)`, and differ only in the available fraction `y(n)`:

| Law | Available fraction | Source |
|---|---|---|
| Haldane–Wu | `1 − g n` | Wu 1994 |
| Jewel, minimal local kernel | `(1 − g n)·exp(−χ)`, `χ = λ(1−g)/g · [−ln(1 − g n) − g n]` | Foundations Rev9 §6.2 |
| Jewel, self-consistent kernel | `1 − g n − (λ/2) g (1−g) n²` | Foundations Rev9 §10.2 |

The equilibrium occupation is the global maximum of `s(n) − β(E − μ) n`, where `s = ln W / G`. It is checked against the exact Gamma-function count at G = 10³, 10⁴ and 10⁵.

![Jewel occupation laws against Haldane–Wu](jewel/figures/jewel_vs_haldane_wu.png)

### Corpus claims reproduced

- The solver matches Wu's closed form to 2×10⁻¹⁴.
- The minimal kernel's instability onset reproduces the Rev9 §9.7 table to the quoted precision (χ_c = 0.546, 0.750, 0.378, 0.537, 0.292, 0.432).
- The self-consistent kernel has no instability anywhere in a 133-point scan (g from 0.05 to 0.95, λ from 0.05 to 20).
- Both kernels return Bose at g → 0 and Fermi at g → 1.

### Size of the deformation (self-consistent kernel, g = 0.5)

| λ | Saturation occupation (Haldane–Wu: 2) | Occupation deficit at β(E−μ) = +2 | at 0 | largest | at saturation |
|---|---|---|---|---|---|
| 0.5 | 1.657 | 0.3% | 10.7% | 21.3% | 17.2% |
| 1.0 | 1.464 | 0.7% | 17.8% | 32.1% | 26.9% |
| 1.5 (Rev9 upper bound) | 1.333 | 1.0% | 23.1% | 39.2% | 33.5% |

![Occupation deficit](jewel/figures/deformation_size.png)

The laws are indistinguishable when dilute and differ by tens of percent once states fill. The largest deficit sits near β(E−μ) ≈ −1.5.

### Two results not stated in the corpus

**λ can be read from two measurable numbers.** For the self-consistent kernel the saturation occupation is `1/g_sat` with

    g_sat = [g + sqrt(g² + 2λ g (1−g))] / 2      so      λ = 2 g_sat (g_sat − g) / [g (1−g)]

(a rearrangement of Rev9 eq. 29). In Haldane–Wu the dilute-limit exclusion and the saturation density are both fixed by `g`. Here they separate: `g` sets the dilute behaviour and `g_sat` the saturation, and their mismatch measures λ.

**The minimal kernel jumps to saturation instead of failing.** Rev9 §8–9 finds the local instability (dΦ/dn ≥ 0) and reads it as the edge of the kernel's validity. Taking the global maximum of the same counting function shows what happens there: the occupation jumps discontinuously to the saturated value 1/g, before the local instability is reached.

| λ (g = 0.5) | Jump at β(E−μ) | Occupation before → after | χ at the jump | χ at the local instability |
|---|---|---|---|---|
| 0.5 | −1.18 | 1.660 → 2 | 0.47 | 0.76 |
| 1.0 | −0.94 | 1.355 → 2 | 0.45 | 0.87 |
| 1.5 | −0.83 | 1.184 → 2 | 0.46 | 0.96 |

The exact count shows the same jump at every G tested. So the equilibrium branch of the minimal kernel ends at χ ≈ 0.45–0.47 for g = 0.5, well short of the instability onset, and the deficit ceilings quoted from that onset apply to a metastable branch.

### Not done

- No literature comparison yet against earlier nonlinear or occupation-dependent generalisations of exclusion statistics.
- Only g = 0.5 is tabulated; the scripts take any g and λ.
- λ itself is still undetermined.

## 2. IHD and flat ΛCDM on the same DESI DR2 data (`desi/`)

Data: the public 13-point DESI DR2 Gaussian BAO vector and covariance (CobayaSampler/bao_data; the git blob hashes match those recorded in Revision 15 §9.3), plus the Lyα full-shape measurement quoted there. Both models have the same two free parameters, Ω_m and the ruler scale A = c/(H₀ r_d), with A profiled analytically, Ω_r = 9×10⁻⁵ and L_log = 73.94740646 for IHD.

The IHD fit reproduces Revision 15.4 exactly: Ω_m = 0.30138452, interval [0.29379376, 0.30920739], χ² = 12.65699332, A = 29.64738722.

| Data set | Points | χ² IHD | χ² ΛCDM | Difference | Ω_m IHD | Ω_m ΛCDM |
|---|---|---|---|---|---|---|
| BAO, all | 13 | 10.202 | 10.284 | −0.082 | 0.2971 | 0.2971 |
| Low-z BAO | 11 | 10.115 | 10.186 | −0.071 | 0.2985 | 0.2989 |
| Lyα full-shape | 2 | 0 | 0 | 0 | 0.3248 | 0.3244 |
| Low-z BAO + Lyα full-shape | 13 | 12.657 | 12.685 | −0.028 | 0.3014 | 0.3014 |

The ΛCDM all-BAO row matches the DESI collaboration's published flat-ΛCDM result (Ω_m = 0.2975 ± 0.0086, h r_d = 101.54 Mpc), which checks the pipeline.

**Reading.** The two models fit these data equally well. A χ² difference below 0.1 with equal parameter counts carries no statistical weight, and the two expansion histories differ by at most 0.083% in H(z) between z = 0 and 3 at the same Ω_m. Background distance data cannot separate IHD from ΛCDM at current precision; any discriminating test has to come from elsewhere (growth, lensing, the CMB, or the horizon sector).

### Not done

- No supernova or CMB likelihood.
- No perturbation-level (Boltzmann code) calculation for IHD.

## 3. Late-time observables on the IHD background (`cosmology/`)

`pb0_observables.py` computes the equation of state of the IHD sector and the differences from flat ΛCDM in H(z), distances, growth and fσ₈ at the same Ω_m, for the active P-B0 branch. All are at or below 0.16% out to z = 3 and agree with Rev 13.1 §6–7. Results are in `cosmology/pb0_results.json`.

## 4. Evolving dark energy against ΛCDM and IHD (`desi/de_fit.py`, `desi/run_de_fit.py`)

**Question.** DESI's combined analysis prefers dark energy that evolves (w₀ > −1, w_a < 0). How hard does that preference press on IHD?

**Method.** One likelihood, three models through the same code path. CAMB supplies the background (sound horizons, acoustic angle, distances). The IHD sector enters CAMB as a tabulated equation of state computed from the implicit expansion law of Rev 15.4; CAMB's H(z) then matches the implicit law to 8×10⁻⁶.

| Data | Source |
|---|---|
| DESI DR2 BAO, 13 points | CobayaSampler/bao_data |
| CMB prior on (θ*, ω_b, ω_bc) | DESI DR2 paper (arXiv:2503.14738), Appendix A |
| Supernovae: Pantheon+, Union3, DES-SN5YR, DES-Dovekie | CobayaSampler/sn_data (`desi/data/fetch_sn.sh`) |

Free parameters: ω_b, ω_c, h for ΛCDM and IHD; plus w₀, w_a for the evolving model. Supernova absolute magnitude is marginalised analytically.

**Validation.** For DESI + CMB prior the evolving model improves on ΛCDM by Δχ² = −8.08 (2.4σ); DESI's Table VI gives −8.0 (2.4σ). The best-fit (w₀, w_a) for each supernova sample lie close to DESI's published values.

| Data combination | χ² ΛCDM | χ² IHD | χ² evolving | IHD − ΛCDM | Evolving vs ΛCDM | Evolving vs IHD | Best-fit w₀, w_a |
|---|---|---|---|---|---|---|---|
| DESI + CMB | 15.23 | 15.39 | 7.15 | +0.16 | −8.08 (2.4σ) | −8.24 (2.4σ) | −0.44, −1.65 |
| + Pantheon+ | 1421.02 | 1420.87 | 1413.42 | −0.15 | −7.60 (2.3σ) | −7.45 (2.3σ) | −0.85, −0.52 |
| + Union3 | 43.66 | 43.55 | 29.83 | −0.11 | −13.83 (3.3σ) | −13.72 (3.3σ) | −0.69, −1.00 |
| + DES-SN5YR | 1664.73 | 1664.28 | 1646.71 | −0.45 | −18.02 (3.8σ) | −17.57 (3.8σ) | −0.77, −0.78 |
| + DES-Dovekie | 1650.34 | 1650.10 | 1639.52 | −0.24 | −10.82 (2.8σ) | −10.58 (2.8σ) | −0.82, −0.64 |

Significances convert Δχ² for two extra parameters to a Gaussian equivalent, as in DESI DR2 eq. 22.

![w0-wa regions](desi/figures/w0wa_regions.png)

**Reading.**

- IHD and ΛCDM are indistinguishable here: they differ by at most 0.45 in χ² with the same number of parameters. IHD's sector is equivalent to (w₀, w_a) ≈ (−0.997, +0.002), which sits on top of the ΛCDM point.
- The preference for evolving dark energy therefore applies to IHD exactly as it does to ΛCDM: 2.3σ to 3.8σ depending on the supernova sample (2.8σ with the recalibrated DES sample).
- IHD is marginally better than ΛCDM with supernovae (it gains 0.3–0.6 in the supernova and BAO terms because w > −1 is the favoured direction) and loses 0.2 in the CMB term. The effect is about one fortieth of what the data ask for.
- If the evolving-dark-energy signal is confirmed, the present IHD background is excluded with ΛCDM. If it fades, both survive.

**Limits of this test.**

- The compressed CMB prior is used, not the full CMB likelihood. DESI's own numbers show the full likelihood adds about 3 to |Δχ²| (their Pantheon+, Union3 and DES-SN5YR values are −10.7, −17.4 and −21.0).
- These are best-fit χ² differences, not Bayesian evidence.
- IHD is tested on its P-B0 branch only. The response sector (item 2.2 of `TESTABLE_DIFFERENCES.md`) is not included and is the pending computation.

## 5. Horizon reflectivity limit from published ringdown tests (`ringdown/`)

**Independent check of Rev 14.7.** `rw_response.py` solves the Regge–Wheeler equation with a reflecting horizon and computes the response coefficient D in δ(Mω) = D·R.

| Quantity | This calculation | Rev 14.7 |
|---|---|---|
| Mω₂₂₀ | 0.37367169 − 0.08896231i | 0.37367168 − 0.08896232i |
| D | 0.092851 + 0.003453i | 0.092843 + 0.003449i |

**Published constraints used** (90% credible intervals on fractional shifts of the 220 frequency and damping time, pSEOBNR analyses):

| Source | δf/f | δτ/τ |
|---|---|---|
| GW250114, single event (arXiv:2509.08099) | +0.02 (+0.02/−0.02) | −0.01 (+0.10/−0.09) |
| GWTC-4.0, 17 events combined hierarchically (arXiv:2603.19021, eq. 11) | 0.00 (+0.06/−0.06) | +0.16 (+0.18/−0.16) |

**Result.** With R(ω) = R₀/(1 − iωτ), the 90% upper limit on R₀ at fixed memory time τ (`bound.py`):

| τ in units of GM/c³ | 0 | 1 | 2 | 4 | 8 | 12 | 20 |
|---|---|---|---|---|---|---|---|
| GW250114 | 0.16 | 0.15 | 0.17 | 0.20 | 0.28 | 0.37 | 0.55 |
| GWTC-4.0 combined | 0.26 | 0.34 | 0.38 | 0.54 | 0.98 | none below 1 | none below 1 |

![Reflectivity limit](ringdown/figures/reflectivity_limit.png)

**Reading.**

- GW250114 limits the horizon reflectivity of the Rev 14.7 model to about 0.15–0.20 for memory times up to a few GM/c³. The limit weakens roughly linearly at longer memory times, because the reflected amplitude at the ringdown frequency falls as 1/τ.
- For τ of order 1 or more, the damping time is the sensitive channel: a reflectivity of 0.1 lengthens it by 4–7% while moving the frequency by under 2.5%.
- Neither data set requires a nonzero reflectivity. Zero is disfavoured by at most Δχ² = 2.7 in either.
- The GWTC-4.0 combined damping time sits 16% above the GR value, with GR at the edge of the 90% interval; the LVK paper attributes the offset to probable systematics. With the non-spinning coefficient this looked like the direction a reflecting horizon would push it. The spinning calculation in 5.1 reverses that: for remnants with spin near 0.7 the kernel with positive R₀ shortens the ringing, so the offset is not in the model's direction.

**Limits of this bound.**

- **Spin.** The numbers in this subsection use the non-spinning coefficient. Section 5.1 redoes them for spinning remnants and supersedes them.
- **Linear map.** The first-order relation is accurate to about 12% at |R| = 0.14 (Rev 14.7) and degrades above that.
- **Statistics.** The two published marginal intervals are treated as independent Gaussians. The full posteriors are correlated.
- **Universality.** R₀ and τ/M are assumed the same for every remnant.
- **Where the reflection happens.** The model fixes the reflected wave's phase at the tortoise-coordinate origin, which is r = 2.557 GM/c², inside the potential barrier. Section 5.2 works out what follows: the reflectivity limited here is tied to that reference depth, and a layer close to the horizon gives echoes instead of a shifted ringdown.

### 5.3 The leaf as a stack of films (`ringdown/film_stack.py`)

The author chose a thin reflecting structure outside the leaf, made of several films, with membrane coupling. Definition and results are in [LEAF_FILM_STACK.md](LEAF_FILM_STACK.md).

![Film stack](ringdown/figures/film_stack.png)

| Result | Check |
|---|---|
| Stack rule: films add in admittance (even parity) or impedance (odd), gaps turn the phase | One film reproduces the membrane result; coincident films add; equal films at k·a = nπ act as one, all to 10⁻¹⁵ |
| A stack of passive films is passive | Largest \|ρ\| over 200 random stacks: 0.84 |
| Films fading with depth give the single-pole memory kernel, plus poles at nπ/a − i/τ | Closed form to 10⁻¹⁵; continuum limit to 3% at spacing 0.05 |
| Time-domain films agree with the stack rule | 1% of the reflected peak, three films with memory, flat space |
| Echoes on the black hole (Zerilli equation) | First return at twice the outermost depth; before that, identical to the black hole to 10⁻¹³ |
| Frequency selectivity, six equal films 8 apart | \|ρ\| = 0.113, 0.011, 0.104 at the 220, 330, 440 frequencies |

### 5.4 Echo transfer function (`ringdown/echo_transfer.py`, `ringdown/stack_selectivity.py`)

The author fixed the stack family: equal steps in depth, strength fading with depth, no memory per film. The outermost depth is worked out in 5.5.

![Echo transfer](ringdown/figures/echo_transfer.png)

| Result | Check or value |
|---|---|
| Echo = K·Z_H with K = R·T/(1 − R_bh·R) | Applied to the black-hole run it reproduces the evolved stack run to 2% of the echo peak |
| Barrier transmission | Matches the greybody factors of Rev 14.7 §2.3 to 10⁻⁴ |
| Barrier at each mode's own frequency | \|T\| = 0.685, 0.694, 0.697 for the 220, 330, 440 modes |
| Which modes are reflected, no spin | 220 most strongly for films about 8 apart |
| Which modes are reflected, spin 0.68 | The stack sees k = ω − mΩ_H = 0.132 for the 220 mode, so it takes films about 24 apart |
| For the GW250114 remnant | Pulses inside an echo are 2a apart: 4.9 ms for a = 8. Comb teeth are 202 Hz apart for a = 8. |

The barrier with spin and an amplitude estimate are in 5.5. Not done: the wave entering the horizon after merger, which sets the true echo amplitude.

### 5.5 Depth, spinning barrier and echo size (`ringdown/film_depth.py`, `kerr_greybody.py`, `echo_amplitude.py`)

Details in [LEAF_FILM_STACK.md](LEAF_FILM_STACK.md) §8–11.

![Spinning barrier and first echo](ringdown/figures/kerr_echo.png)

| Result | Value | Check |
|---|---|---|
| Depth of the outermost film, from the corpus's band width L_log = 73.947 mapped onto blueshift near the horizon | 347.4 GM/c³ at spin 0.68 (293.8 without spin) | Pole to equator, redshift and the √(2π) each change it by about 1% or less |
| Echo delay for the GW250114 remnant | 0.215 s in the source frame, no free parameter | The alternative rule (horizon temperature) gives 0.279 s but puts the film below the Planck length |
| Escaping energy fraction of the spinning barrier at the 220 frequency | 0.475 at spin 0.68; 0.469 without spin | Zero spin matches Rev 14.7 to 4×10⁻⁶; sign changes at ω = mΩ_H as superradiance requires |
| First echo of the ringdown itself, peak / initial ringdown amplitude | 0.35 × reflectivity without spin; 0.19 × reflectivity at spin 0.68 | Linear growth under resonant drive confirmed by evolution to 1% |
| Even against odd parity with spin | A pure phase for echoes: 158.8° without spin, 133.8° at spin 0.68 | Zero-spin value verified earlier; not checked numerically with spin |

**Correction to 5.1.** With spin, the Sasaki–Nakamura amplitude ratio is not an energy reflectivity. At spin 0.68 and the 220 frequency the energy reflectivity of a layer is 1.28 times that ratio, so the limits of 5.1 and 5.2 are 1.28 times larger when stated as energy reflectivity (0.39 becomes 0.50).

### 5.6 Echo template for GW250114 (`ringdown/kerr_transfer.py`, `ringdown/echo_template.py`)

The author confirmed the depth rule of 5.5. Details in [LEAF_FILM_STACK.md](LEAF_FILM_STACK.md) §12. Template file: `ringdown/templates/gw250114_echo_templates.csv`.

![Echo template](ringdown/figures/echo_template.png)

| Result | Value | Check |
|---|---|---|
| Complex transfer function of the spinning barrier, ℓ = m = 2, spin 0.68 | First-echo factor 0.37 per unit energy reflectivity at the mode frequency | Zero spin reproduces the Regge–Wheeler transmission to 5 digits; the response coefficient of 5.1 is recovered exactly |
| Echo onset, detector frame | 234 ms after the ringdown begins, ±8 ms from mass, spin and redshift | Template signal ahead of onset below 3% of its peak |
| Echo peak for y₀ = 0.1 | 1.1% of the ringdown's initial amplitude | |
| Echo signal-to-noise ratio / that of the 220 mode, y₀ = 0.1 | 0.02 to 0.05 over spacings 2 to 32 GM/c³ and fading ratios 0.3 to 0.95 | Unchanged when the band is cut at 1.3 instead of 1.5 |
| Film strength for an echo at 1/8 of the mode's signal-to-noise ratio | y₀ between 0.41 and 0.78 | |

The source is a stand-in (the ringdown copied into the horizon). Copying it at the level of curvature instead of wave amplitude doubles the echo's signal-to-noise fraction, so sizes are good to a factor of about 2. Timing does not depend on it.

### 5.7 The binary encoder and scrambling (`ringdown/film_depth.py`, `echo_template.py`, `scrambling.py`)

The author fixed the stack as a binary encoder: one film per doubling of blueshift, each half as strong as the last, at whole bits. Details in [LEAF_FILM_STACK.md](LEAF_FILM_STACK.md) §13–14.

| Result | Value |
|---|---|
| Film step | ln 2/κ; the band L_log is 106.68 bits wide, so the outermost film is bit 107 |
| Echo delay in the remnant's own units | 696.8 GM/c³ at spin 0.68, the same for every source out to redshift 0.6, then one step less |
| GW250114, detector frame | Onset 234.6 ms (235.3 ms with the films counted up from the floor, §5.9); pulses 2.21 ms apart; memory time 3.18 ms |
| Free numbers | One: the strength y₀. Signal-to-noise fraction 0.023 at y₀ = 0.1, 0.096 at 0.5, 0.16 at 1.0 |
| Returning information | Falls by one bit per film step for weak films (checked on the exact stack: ratio 0.496 to 0.500 at y₀ = 0.01) |
| Scrambling time | ln(I_H)/κ = 0.271 s for the GW250114 remnant (source frame); the decay rate is 2πT_H |

The binary structure is the author's input. The scrambling rate follows from it and is not an independent result; the resolution 1/I_H is still the corpus's own condition (Rev2 eq. 123).

### 5.8 Content, spreading and the cost of erasure (`ringdown/encoder.py`, `ringdown/horizon_tree.py`)

Details in [ENCODER_SCRAMBLING.md](ENCODER_SCRAMBLING.md).

| Result | Value or check |
|---|---|
| The echo, sampled once per film round trip, is the binary number whose digits are the signal's past samples | 64 random bits: agreement to 0.01 of a bit; decoded with a two-tap filter, 0 errors |
| The code is always invertible | Reflectivity between 0.27 and 0.50 at every frequency for y₀ = 1 |
| Pulse ratio | 0.500 for weak films, 0.523 at y₀ = 0.5, 0.560 at y₀ = 1 |
| Energy absorbed by the films themselves | 17–18% at y₀ = 0.1; about half or more at y₀ = 0.7 |
| Cells on film n | Aκ²·4ⁿ; equal to I_H on film 133.31, where a cell is 2.00 Planck lengths across |
| Round trip to that film | 873.7 GM/c³, against a scrambling time of 876.9 |
| Mixing across the sphere by diffusion on a film | One cell per 2/κ on every film; the whole sphere in 10⁶¹ s on the outermost film |
| Cost of one bit at the Hawking temperature | 8.0×10⁻³³ J, which buys 2.77 Planck areas of horizon |
| Erasure heat against one thermal channel | 24 times more power than the channel can carry away |

In the model as it stands, information is scrambled in depth and frozen across the sphere. Spreading over the whole horizon would need a longer-range mechanism than diffusion on the films.

**Hawking radiation as the heat of erasure** (`ringdown/hawking_emission.py`; the author's identification):

| Result | Value or check |
|---|---|
| Graviton power, no spin, ℓ = 2 | 3.80×10⁻⁶ ħc⁶/G²M²; Page (1976) gives about 4×10⁻⁶ for all ℓ |
| Graviton power, spin 0.68, ℓ = m = 2 | 2.93×10⁻⁴ ħc⁶/G²M², or 3.2×10⁻³¹ W for the remnant |
| Read as erasure heat | 6.6 bits per second, one bit every 150 depth steps. Only 16% of this mode's energy is heat; the rest is rotational work (an earlier version said 41 bits per second) |
| Total the hole can erase, by the first law | Its entropy in bits, 5.2×10⁸⁰ |
| Cosmic background absorbed | About 1.3×10⁷ W: the remnant gains 1.6×10³⁹ bits per second, 4×10³⁷ times what this channel radiates |

The bookkeeping is exact. The derivation from the film model is attempted in §5.9.

### 5.9 The floor, evaporation in logarithmic variables, and the derivation (`ringdown/log_space.py`)

The author fixed the floor of the well at exactly one Planck length above the horizon. Details in [EVAPORATION_LOG_SPACE.md](EVAPORATION_LOG_SPACE.md); figure `ringdown/figures/log_space.png`.

| Result | Value or check |
|---|---|
| Floor of the remnant's well | 134.31 bits of blueshift; 28 films at heights 2ʲ Planck lengths; first echo of GW250114 at 235.3 ms |
| Temperature ladder | A film at height 2ʲ Planck lengths is at T_P/(2π·2ʲ) on every hole; T_H = (T_P/2π)·2^(−134.31) = 8.33×10⁻¹⁰ K |
| Number of films | log₂(T_sky/T_H) − 3.98, rounded up; none for holes lighter than 3.6×10⁻⁷ solar masses today |
| Round trip to the floor | 875.8 GM/c³, against a scrambling time of 876.9 |
| Entropy lost per depth step, open channel | Exactly 1/24 bit (computed 0.0416666667) |
| Graviton and photon power, no spin | 3.8367×10⁻⁶ and 3.3639×10⁻⁵ ħc⁶/G²M²; Page (1976): 3.84×10⁻⁶ and 3.37×10⁻⁵ |
| Radiation entropy per unit of horizon entropy lost | 1.3482 (gravitons), 1.5002 (photons); Page (1983): 1.3481, 1.5003 |
| Erasure rate, no spin, photons and gravitons | One bit every 265 depth steps, independent of mass |
| Evaporation | One level of the well, three quarters of the bits and seven eighths of the remaining lifetime per halving of the mass |
| Absorption today | 3×10¹⁸ open channels at the sky's temperature; each photon adds 2.7×10⁹ times the entropy it carried |
| Films radiate what they absorb | Checked on the 28-film stack to ten digits |
| Thermal output with films, y₀ = 0.7 | 98.1% of the bare hole's; 72% of it starts in the films; a comb with the echo spacing |
| Far future | Last film leaves the band after 27.6 halvings of the sky's temperature (about 335 billion years) |

The derivation from the film model gives a thermal spectrum, a temperature proportional to surface gravity, and the rates. It does not give the 2π in the Hawking temperature, which is the same input as ¼ nat on each floor cell. Steps 1 to 4 of it are the standard membrane picture; the floor is the stretched horizon of Susskind, Thorlacius and Uglum (1993).

### 5.10 Light on the films and the merger ledger (`ringdown/light_and_sources.py`)

The author decided that the films act on light and that the interior past the horizon edge is an accessibility denial gate. Details in [LIGHT_AND_SOURCES.md](LIGHT_AND_SOURCES.md).

| Result | Value or check |
|---|---|
| Rule for light at a film | Resistive sheet: the same transmission, reflection and absorption as an even-parity film; the floor is 377 ohms with nothing behind it |
| A broadband light wave at y₀ = 0.7 | 7.6% comes back, 64% is absorbed in the films (39% in the outermost), 28% reaches the floor |
| Deposit by layer, y₀ = 0.7 | 39.0%, 13.9%, 5.9%, 2.7%, 1.3%, … |
| Two bits sent as two pulses | The echo is one four-level number that halves each round trip; readable for about 30 round trips with 10²⁰ photons per pulse |
| A 2 eV photon that stays | Adds 4.0×10¹³ bits to the horizon, 1.1×10¹⁴ floor cells |
| Delay of returned light | 29 to 48 ms (10 solar masses), 3.5 to 5.7 hours (Sgr A\*), 218 to 360 days (M87\*) |
| Smarr ledger of the remnant | 2T_H·S/M = √(1 − a²) = 0.7332, rotation 0.2668 |
| GW250114 merger | 3.28×10⁸⁰ bits before, 5.16×10⁸⁰ after: 1.9×10⁸⁰ written; 3.1 solar masses radiated against 19.3 allowed by the area law; 27 + 27 films become 28 |
| Sources on the films, weak films | Received pulses halve every depth step: amplitude e^(−κt) |
| The stack turns with the horizon | Outermost film lags by 9×10⁻⁶⁵; 101 turns per second, rim speed 0.392 c |
| Angular momentum on the surface | Surface integral gives a·M to six digits; half within 19° of the equator |
| Angular momentum per nat | J = (ħS/2π)·(rim speed/c): 0.062 ħ per nat for the remnant, at most ħ/2π |
| The same in every hole | 1.38×10⁶⁹ bits per square metre; floor at T_P/2π; E_P/4π of heat energy per floor cell |
| Mass from two counts | (M/M_P)² = N/16π + 4πj²/N reproduces 62.70 solar masses from N = 1.43×10⁸¹, j = 2.23×10⁷⁹ |

The films are the source of a merger's waves as a ledger (mass, spin, information and the energy radiated are all surface quantities). In the model they do not emit the main signal, whose shape is set at the barrier; they add the echoes.

### 5.11 Echo search in the GW250114 strain (`ringdown/echo_search.py`)

Rules frozen in `ringdown/ECHO_SEARCH_CONTRACT.md` before the public strain was downloaded from gwosc.org. Result and cross-checks in [ECHO_SEARCH_GW250114.md](ECHO_SEARCH_GW250114.md); figure `ringdown/figures/echo_search.png`.

| Result | Value |
|---|---|
| Ringdown stand-in fitted to the data | Signal-to-noise ratio 25.5 (H1) and 25.8 (L1), network 36.3; phases 183° apart |
| Statistic at the predicted onset (235.3 ms, scanned ±12 ms) | Coherent signal-to-noise ratio 2.95 |
| Background, 12 618 positions in the same data | Median 2.40, 90% point 3.18, 99% point 4.11 |
| p-value | 0.175: no evidence of the echo |
| 90% upper limit on y₀ | 0.54 with the stand-in as it is; 0.25 if it is doubled, 1.46 if halved |
| Cross-checks | Without the link between detectors p = 0.38; data trimmed to the unbroken stretch p = 0.173, limit 0.55; background within 60 s of the event p = 0.14 |
| Method on simulated noise, before data | Noise statistic correct; echoes with y₀ = 0.5 and 1.0 recovered at p = 0.0001; expected limit 0.35 |

The model is not ruled out: y₀ has no lower bound. The working value y₀ = 0.7 is disfavoured unless the stand-in for the wave entering the horizon is too strong by a factor of 2.

### 5.12 Returned light in Cyg X-1 (`ringdown/returned_light.py`, `ringdown/light_echo_search.py`)

Rules frozen in `ringdown/LIGHT_ECHO_CONTRACT.md` before the public X-ray data were downloaded from NASA's HEASARC archive. Result in [RETURNED_LIGHT_CYGX1.md](RETURNED_LIGHT_CYGX1.md); figure `ringdown/figures/light_echo.png`.

| Result | Value |
|---|---|
| Geometry | The hole sends light back the way it came. A compact source seen through the capture cone is followed by a copy of strength R(y₀); a source spread round the hole at 5 GM/c² by 0.20·R. *Corrected 2026-10-12: the returned light keeps its angular momentum and goes on round the hole; a compact source at 5 GM/c² seen at 27° gives 0.33·R (`RETURNED_LIGHT_CYGX1.md`)* |
| Predicted delay for Cyg X-1 | 0.13 s at spin 0.95, 0.25 s at 0.99, 0.58 s at 0.9985; searched 0.11 to 2.6 s |
| Data | 17 files, 38.7 ks, 604 segments of 64 s at 2 ms resolution |
| One standard error on a copy at 0.25 s | 0.14% of the direct light |
| Largest ripple in the range | 3.76 standard errors at the edge of the range (0.110 s); p = 0.042, not significant; the largest local peak inside is 2.97 |
| Noise check at delays of 3 to 8 s | Spread 0.96 (1 expected) |
| 90% upper limit on a delayed copy | 0.72% |
| What that means for y₀ | 0.16 if the source is compact and in the cone; 0.42 if spread at 5 GM/c²; about 1 if spread at 10 |
| Method on simulated light curves, before data | Copies of 1% and 2% found at the right delay (p = 0.005 and 0.002); expected limit 0.45% |

### 5.13 Second echo search: simulated source, seven mergers (`ringdown/echo_model.py`, `ringdown/echo_search_v2.py`)

Rules frozen in `ringdown/ECHO_SEARCH_CONTRACT_V2.md` before any strain was searched with the new template. Result in [ECHO_SEARCH_V2.md](ECHO_SEARCH_V2.md); figure `ringdown/figures/echo_search_v2.png`.

| Result | Value |
|---|---|
| Source of the echo | Post-merger waveform of SXS:BBH:0389 through the up-going-wave relation of Ma et al. (2022): first echo = stack reflectivity × inner barrier reflectivity × the signal |
| Against the first search's stand-in | Echo 2.3 to 2.5 times larger; 1.47 times larger again if the source starts at horizon formation, 0.49 times if 10 masses after the peak |
| Simulated common horizon, late growth | Deficit decays at 0.169 to 0.175 per unit mass; twice the dominant mode's damping rate is 0.171 |
| Simulated common horizon, early growth | 8.7 times the dominant mode extrapolated back; heat absorbed after formation 4.1% of the mass |
| The relation below the horizon's rotation frequency | Would imply 38% of the mass absorbed as heat: not credible there; 30% of the template's power is in that band |
| Events | GW250114, GW230814, GW240920, GW231226, GW240615, GW150914, GW190521_074359 |
| Per-event p-values | 0.29, 0.35, 0.22, 0.73, 0.85, 0.94, 0.83 |
| Combined p-value | 0.40 (0.69 without GW250114) |
| Combined 90% limit on y₀, by source | 0.09 (formation), 0.13 (peak), 0.15 (peak, above the rotation frequency), 0.29 (10 masses after the peak) |
| Method on simulated noise, before data | Echoes with y₀ = 0.2 and 0.3 found at p = 0.020 and 0.004; three weak events sharing y₀ = 0.15 combined to p = 0.015 |

No echo is seen. How strong a limit that sets on y₀ depends on the wave entering the horizon, which the public simulation data constrain in form (the dominant mode, late on) but not in size.

### 5.14 The microscopic spectrum and seven open items (`ringdown/microscopic_spectrum.py`, `ringdown/open_items.py`)

Derivations and checks in [MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md](MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md); figure `ringdown/figures/open_items.png`.

| Result | Value |
|---|---|
| Horizon channel | Each film is an Ohmic bath, J_j(ν) = 2·y_j·ν; total 4·y₀·ν; y·T = 1.68×10²³ K × y₀ on every film of the GW250114 remnant |
| Rev3's clock ratios for the stack, times κ | 1.386, 2.079, 2.002, 1.999, … tending to 2 |
| Cosmological channel, shape moment M_Z | 1.6×10⁻¹⁶ (number-flat, whole support); 0.0212 = π/2L (energy-flat); 0.912 (accessible band only); the corpus's 0.8 needs a half-width of 0.62 in u |
| Exact identities | ρ_c = kTS/V for the Hubble sphere; artanh(3/5) = ln 2, so the accessible band is one bit wide where E\*₀ = (3/2)ħH (z = 0.2219818) |
| ε_I | Not fixed. Observation only: ε_I/(L_log²·u_γ) = 2.398 to 2.400, which restates H₀ ≈ 67.8 |
| N3, the ¼ | 2π/8π: p/T = 0.250000000000 at every height and spin tried |
| N6 | 220 at infinity crosses √(2π)·κ at spin 0.68763; the equal-mass remnant (0.68642) is 0.189% short; in the films' frame the ratio is 0.614 |
| N4 | 3.977 = log₂ 2π + log₂ √(2π); √(2π)·kT_P = √(hc⁵/G); ħ at the top gives 30 films and a delay 4.4 ms shorter |
| N1 | Order-one normalisations give y₀ = 0.41, 0.50, 0.59, 2.0: all excluded or disfavoured. Cells law y_j = 4⁻ʲ: no free number, reflectivity 0.122 at the 220 mode, delay 292.6 ms, light returned 1.14% |
| N8 | Position survives with weight (lapse ratio)²; (κℓ_P)²·I_H = 0.4872 at spin 0.68, π/4 without spin; fall to the floor 440.1 GM/c³ |
| N2 | The settled mode does not fix the echo (test value 1.27 against 0); echo energy over source energy 1.00, 1.05, 1.06, 0.99 for four rise times |
| N12 | \|𝒞\|² two ways agrees to seven digits at spins 0, 0.3, 0.68, 0.9; the two parity splits differ by 24° at 0.68; phase slopes at most 8.65 GM/c³ = 2.9 ms |
| Kernel weakness found | Energy check fails by 3% to 15% at the one grid point nearest the horizon's rotation frequency; 1.5×10⁻⁴ (median) elsewhere |

### 5.15 Third echo search: the cells law (`ringdown/echo_search_v3.py`)

Rules frozen in `ringdown/ECHO_SEARCH_CONTRACT_V3.md` before any strain was searched with this template. Result in [ECHO_SEARCH_V3.md](ECHO_SEARCH_V3.md); figure `ringdown/figures/echo_search_v3.png`.

| Result | Value |
|---|---|
| Law tested | Film at height 2ʲ Planck lengths has strength 4⁻ʲ of the floor's; no free number; onset 293.6 ms for GW250114 |
| Per-event p-values | 0.989, 0.81, 0.70, 0.52, 0.79, 0.49, 0.73 |
| Combined p-value | 0.996 (0.92 without GW250114) |
| 90% limit on the amplitude scale s (1 = the prediction), as run | 0.25 for all four sources: the bottom of the grid |
| The same, typical (on-source replaced by the background median; added after the run) | 0.46 (formation), 0.64 (peak), 0.74 (peak, above the rotation frequency), 1.30 (late) |
| Chance of p < 0.05 had the law been true | 99.9%, 90%, 73%, 25% |
| On-source percentiles in their backgrounds | 1, 19, 30, 48, 21, 51, 27: low as a set, about 1 in 18; no cause found |
| Earlier searches under ħ at the top of the band | Adopted stack's onset moves 2.0 to 5.1 ms earlier; inside the scanned window for all seven events |

The cells law is excluded unless the wave entering the horizon is at the small end of the range considered.

## 6. The T-B1 response sector (`response/`)

The response sector is the corpus's mechanism for a departure from the smooth background: a "spectral mismatch" mode Φ whose energy adds to the expansion rate (Rev 10.1 §9–13; Rev 14.9–14.11). The work followed the order the corpus requires: reproduce published numbers, run the pre-data identifiability gate, freeze the likelihood, then look at data.

### 6.1 Reproduction of Revision 14.11 (`check_published.py`)

| Quantity | This calculation | Rev 14.11 |
|---|---|---|
| Regular direction v, stationary | (0.21404904, −0.97682292) | (0.21404904, −0.97682292) |
| Regular direction v, adiabatic | (0.23629124, −0.97168228) | (0.23629124, −0.97168228) |
| Regular direction v, nonequilibrium | (0.25225903, −0.96765974) | (0.25225903, −0.96765974) |
| ‖vᵀK_H v‖₂ (S / A / N) | 1.429315 / 1.211751 / 1.069970 | 1.42931513 / 1.21175118 / 1.06996996 |
| Smallest eigenvalue of K_H (A, N) | 0.0040529846 | 0.0040529846 |
| Preflight ξ at z = 0, 1, 3 | 0.35289600, 0.11170540, 0.01729179 | 0.3528959971, 0.1117054032, 0.0172917913 |

The match fixes three things the text leaves implicit: regularity is imposed at z = 3 (the grid edge), the pulse is a Gaussian in N with its z = 0 value subtracted, and the basis is U(0) = I.

### 6.2 Structure of the response, before data (`structure.py`)

![Response structure](response/figures/response_structure.png)

- **Shape.** The response raises H(z) most near z = 1.1–1.5 and hardly at all today (k(0) is 8–19% of its peak).
- **Linear-domain ceiling.** Decision D14.10-3 admits the linear transfer only for φ_i² < 0.1. Inside that domain the largest change in H(z) is 0.16% (stationary), 0.19% (adiabatic), 0.20% (nonequilibrium).
- **No frozen early mode.** With the running scale of Rev 14.11, Q tends to 4/M_Z and B to 4.5 in the matter era, so both solutions decay (exponents −2 and −2.5 for the stationary closure). The regular branch of Rev 10.1 §6.2, which stays finite and at rest at early times, exists for the constant-scale law used there but not for the running-scale law.
- **Consequence.** "Primordial regularity" depends on where it is imposed. Starting the mode at rest at z = 3 gives the numbers above. Starting it at z = 10 reduces the largest linear-domain response to 0.01–0.02%, and at z = 100 to between 4×10⁻⁶% and 10⁻³%. A late-time response of observable size needs either a late starting epoch, which is then an extra assumption, or an early amplitude far outside the linear domain.

### 6.3 Gate 4: conditional identifiability (`gate4_design.py`)

Computed from covariances and redshifts only, under ΛCDM and IHD design fiducials (they agree to 0.3%).

| Design | Baseline rank | σ(s), s = φ_i² | Expected 95% limit on φ_i | Change in H₀ at that limit |
|---|---|---|---|---|
| DESI + CMB | 3 | 0.39–0.43 | 0.80–0.86 | −0.66 to −0.82 km/s/Mpc |
| + Pantheon+ | 3 | 0.33–0.40 | 0.76–0.83 | −0.59 to −0.69 |
| + Union3 | 3 | 0.36–0.41 | 0.78–0.84 | −0.62 to −0.75 |
| + DES-SN5YR | 3 | 0.32–0.39 | 0.75–0.83 | −0.58 to −0.66 |
| + DES-Dovekie | 3 | 0.32–0.39 | 0.74–0.82 | −0.57 to −0.64 |

Ranges span the three closures. Verdict in the terms of Rev 14.9 §5: stable nonzero conditional rank, so the direction is identifiable. But σ(s) is 3 to 4 times the linear-domain ceiling s = 0.1, so the *linear* response cannot be detected with these data. The fit therefore uses the full equation (Rev 10.1 eq. 110), as D14.10-3 prescribes.

### 6.4 Diagnostic fit (`fit_response.py`, contract in `response/LIKELIHOOD_CONTRACT.md`)

The contract was committed before the response model was evaluated on observed values. This is a fitted-shape test on data published before the closures were written, so no holdout is consumed (Rev 14.9 §7).

![Response profiles](response/figures/response_profiles.png)

| Data | Best-fit φ_i (S / A / N) | Statistic T | 95% limit on φ_i | Peak rise in H(z) at the limit | H₀: baseline → at limit |
|---|---|---|---|---|---|
| DESI + CMB | 0 / 0 / 0 | 0 | 0.54 / 0.53 / 0.54 | 0.46–0.56% | 68.28 → 67.9–68.0 |
| + Pantheon+ | 0 / 0 / 0 | 0 | 0.61 / 0.63 / 0.65 | 0.58–0.79% | 68.18 → 67.7–67.8 |
| + Union3 | 0 / 0 / 0 | 0 | 0.61 / 0.62 / 0.65 | 0.58–0.79% | 68.19 → 67.7–67.8 |
| + DES-SN5YR | 0 / 0.25 / 0.35 | 0 / 0.04 / 0.14 | 0.70 / 0.75 / 0.79 | 0.77–1.14% | 68.07 → 67.3–67.6 |
| + DES-Dovekie | 0 / 0 / 0 | 0 | 0.63 / 0.66 / 0.68 | 0.63–0.87% | 68.15 → 67.6–67.8 |

Null calibration (220 mocks, DESI + CMB, stationary): 56% of mocks give T = 0 (expected 50%), and the 90% and 95% quantiles are 1.50 and 2.87 (expected 1.64 and 2.71), so the boundary mixture is adequate.

**Reading.**

- **No preference for the response.** In 12 of 15 tests the best fit is exactly zero amplitude. The largest statistic is T = 0.14 (p = 0.36 before any multiplicity correction).
- **Upper limit.** A mode at rest at z = 3 must have φ_i below 0.53–0.79, which caps the response at a 0.5–1.1% rise in H(z). The limits are somewhat tighter than the pre-data expectation.
- **The linear domain is untouched.** Everything with φ_i² < 0.1 is allowed and currently unobservable.
- **It does not absorb the evolving-dark-energy preference.** The response adds energy at z = 1–2, where the data favour less.
- **Hubble tension.** Allowing the response lowers H₀, by up to 0.3–0.7 km/s/Mpc at the limit. In this form it cannot move H₀ toward the local value near 73.
- **Variant.** Switching the response off above z = 3, instead of freezing it, loosens the limits by 10–15% and changes none of the conclusions (largest statistic there: T = 0.44, p = 0.26).

**Scope.** The result holds for one coherent mode at rest at z = 3 with the closure settings of Rev 10.1 §13 held fixed. It does not test other starting epochs, other closure settings, or the general (non-coherent) ensemble. It says nothing about the physical amplitude, which the corpus has not yet derived.

### 5.1 Spinning remnants (`ringdown/kerr_response.py`, `ringdown/kerr_bound.py`)

The remnants have spins near 0.7, so the response coefficient was recomputed for the Kerr 220 mode from the Teukolsky equation.

**Method.**

- The two horizon solutions (ingoing and outgoing) are built from Frobenius series and integrated outward.
- The solution that is purely outgoing at infinity is obtained by integrating inward along a complex ray, where it is the growing solution, so no asymptotic series is needed.
- Wronskians of these give δω = D·R to first order, and the exact shift for finite R by root-finding.

**Convention.** Rev 14.7 defines R on the Regge–Wheeler function, which exists only without spin, and Rev 14.8 leaves the Kerr map unbuilt. Here R is defined on the Sasaki–Nakamura function, which reduces to Regge–Wheeler at zero spin and is the usual choice for reflective spinning objects: X → e^(−ikr*) + R·e^(+ikr*) at the horizon, with k = ω − mΩ_H. A different convention would change D by a spin-dependent factor of order one.

**Checks.**

| Check | Result |
|---|---|
| Mode frequencies against the `qnm` package, spins 0 to 0.95 | agree to 10 digits |
| Zero-spin D against the independent Regge–Wheeler code | 0.092851 + 0.003453i in both |
| Horizon constant of the Sasaki–Nakamura map against the literature expression | agree to 8 digits at spins 0 and 0.68 |
| First-order map against the exact root, spin 0 | error 0.9% at R = 0.01, 8.8% at 0.1 (Rev 14.7 quotes 0.9% at 0.01) |
| First-order map against the exact root, spin 0.68 | error 2.7% at R = 0.1, 5% at 0.2, 10% at 0.4 |

**Response coefficient.**

| Spin a/M | Mω₂₂₀ | D | \|D\| | Phase of D |
|---|---|---|---|---|
| 0 | 0.37367 − 0.08896i | +0.0929 + 0.0035i | 0.0929 | +2° |
| 0.3 | 0.41953 − 0.08773i | +0.0810 − 0.0325i | 0.0873 | −22° |
| 0.5 | 0.46412 − 0.08564i | +0.0555 − 0.0494i | 0.0743 | −42° |
| 0.68 | 0.52398 − 0.08151i | +0.0260 − 0.0470i | 0.0537 | −61° |
| 0.7 | 0.53260 − 0.08079i | +0.0230 − 0.0454i | 0.0509 | −63° |
| 0.8 | 0.58602 − 0.07563i | +0.0109 − 0.0342i | 0.0359 | −72° |
| 0.9 | 0.67161 − 0.06487i | +0.0048 − 0.0201i | 0.0207 | −77° |

![Kerr reflectivity](ringdown/figures/kerr_reflectivity.png)

Two things change with spin. The mode becomes less sensitive to reflectivity (|D| falls by 42% at spin 0.68), and the direction of the shift rotates: without spin a real positive R mostly raises the frequency and slightly lengthens the ringing, while at spin 0.68 it mostly shortens the ringing.

**Limits (90%).**

| | GW250114, spin 0.68 | GWTC-4.0 combined, spin 0.70 |
|---|---|---|
| \|R\|, most constrained phase | 0.08 | 0.11 |
| \|R\|, least constrained phase | 0.39 | 0.84 |
| Rev 14.7 kernel, R₀ at τ = 0 | 0.21 | 0.12 |
| R₀ at τ = 2 GM/c³ | 0.24 | 0.12 |
| R₀ at τ = 4 | 0.30 | 0.18 |
| R₀ at τ = 8 | 0.42 | 0.83 |
| R₀ at τ = 20 | 0.73 | none below 1 |

The kernel is R = R₀/(1 − ikτ) with k the frequency in the horizon's co-rotating frame. Using the inertial-frame frequency ω instead weakens the limits at long memory times (0.52 at τ = 2 and 0.83 at τ = 4 for GW250114).

**Reading.**

- For any phase, GW250114 limits the reflectivity to below 0.39. For the Rev 14.7 kernel with memory times up to 4 GM/c³ the limit is 0.21–0.30, compared with 0.16–0.20 from the non-spinning coefficient. The earlier estimate was right to within a factor of 1.5.
- The first-order relation is accurate to 10% at these values, in the direction that makes the true limits slightly weaker.
- The remaining uncertainty is definitional, not numerical: the corpus has to state how its horizon response is defined on a spinning hole (the Kerr channel map of Rev 14.8) and which frequency enters the memory kernel.
- Rev 14.7's statement that a reflective horizon rings longer holds without spin. With this convention it reverses for spins above about 0.03, where the imaginary part of D changes sign.
- These limits and directions are for a positive reflectivity at the reference depth, in the odd-parity convention. Section 5.2 restates them for either sign and for a layer at a given depth.

### 5.2 Where the response acts (`ringdown/layer.py`, `ringdown/wall_evolution.py`, `ringdown/layer_bound.py`)

Full derivation, tables and the proposed Kerr channel map are in [HORIZON_DEFINITION.md](HORIZON_DEFINITION.md).

![Layer evolution](ringdown/figures/layer_evolution.png)

| Result | Check |
|---|---|
| A layer at depth d with local reflectivity r acts as R = r·e^(2iωd): magnitude ×e^(2\|Im ω\|d), phase turning 0.75 rad per GM/c³ of depth (0.26 at spin 0.68) | Exact layer roots agree with the formula to 0.3% at depth 30 and 5×10⁻⁶ at depth 50 |
| A layer near the horizon gives echoes after 2d; before that the signal is exactly the black-hole signal | Time-domain evolution, depths 10 to 80; change before light can return below 10⁻¹² |
| A single-pole memory kernel equals a memoryless response spread over depth with weight e^(−2d/τ) | Perturbed mode equation, τ = 3 to 10, to 0.06% |
| The slow "kernel mode" of Rev 14.7 §5 is not excited observably | No e^(−t/τ) term above 2×10⁻⁶ (τ = 20) or 2×10⁻¹⁰ (τ = 40) of the peak |
| A smooth self-energy near the barrier does shift the ringdown | Fitted shift 0.00078 + 0.00081i against 0.00081 + 0.00081i from the mode equation |
| Even and odd parity shift differently: D_even/D_odd = (24 − 12iω)/(24 + 12iω) = 0.918∠−21.2° | Independent Zerilli and Regge–Wheeler solutions, 8 digits |
| With membrane boundary conditions the two parities shift in nearly opposite directions (ratio −0.8555 + 0.3319i) | Exact layer roots: −0.8557 + 0.3335i |

**Limits restated (90%).** Kernel R₀/(1 − ikτ) at the reference depth:

| τ | GW250114: R₀ > 0 | R₀ < 0 | GWTC-4.0 combined: R₀ > 0 | R₀ < 0 |
|---|---|---|---|---|
| 0 | 0.21 | 0.10 | 0.12 | 0.58 |
| 4 | 0.30 | 0.07 | 0.18 | 0.66 |
| 1/κ | 0.32 | 0.07 | 0.24 | 0.71 |

- The two data sets pull in opposite directions (the catalogue toward R₀ < 0 with Δχ² = 2.6, GW250114 toward R₀ > 0 with Δχ² up to 2.5). Neither is significant.
- The limit that holds whatever the depth, sign and parity phase is |R_eff| < 0.39 from GW250114. For a layer at depth 5, 10, 15 that is |r| < 0.17, 0.08, 0.03.
- The observed 220 mode is even parity, so the coefficient that applies without spin is D_even = 0.0806 − 0.0279i, not the odd-parity value of Rev 14.7. Its generalisation to spin is open.

## 6a. The normalisation of the energy floor (`cosmology/normalisation.py`)

Derivation and limits in [NORMALISATION.md](NORMALISATION.md).

| Result | Value |
|---|---|
| Exact, given ζ_I = 1 | E\*₀ = 4π·kT_ε; quanta per horizon volume = S_ε/4π (ratio 1.000000000); n_I = (3/4π)(H_ε/c)/(4ℓ_P²) = 1.407067×10⁴² per m³ |
| The only H₀-free form | ε_I = C·Lᵖ·(kT_γ)⁴/(ħc)³; C = 118, 1.62, 0.022, 0.0003 for p = 1 to 4 |
| In rates, with ħ (L = 73.028468) | H_ε/(L·H_γ) = 1.56799 (Rev 9) and 1.56877 (active); π/2 = 1.57080 |
| Squared coefficient allowed by independent data | 2.40 ± 0.05 (Planck 2018), 2.51 ± 0.02 (DESI DR2 + CMB) |
| Candidate ε_I = (πL/2)²·u_γ | 5.4935×10⁻¹⁰ J/m³ ± 0.084%; Ω_m = 0.3059 at H₀ = 67.81; H₀ = 67.98 with the CMB's Ω_m·h²; 67.38 ± 0.42 with DESI BAO alone |
| Its epoch | Exact at a = 1.00065; the right-hand side falls 1% every 36 million years |
| ħ at the top of the band | L 73.94741 → 73.02847; Ω_m 0.307546 → 0.307715 |

The coefficient is an observation, not a derivation: it was found after seeing the target and it holds at the present epoch only.

**Pursued at the author's request** (`cosmology/candidate_tests.py`; `NORMALISATION.md` §9):

| Result | Value |
|---|---|
| π²/4 in the corpus's own mathematics | Σ over odd integers of 1/n²; [∫sech 2u du]²; the variance of ln(E_u/E_g) under the weight sech 2u; ζ(2) + η(2). All checked to ten digits |
| Pipeline check, Ω_m free | DESI + BBN: H₀ = 68.48 ± 0.60 (DESI: 68.51 ± 0.58) |
| Candidate, H₀ the only free number | DESI + BBN: H₀ = 67.73 ± 0.39, Δχ² = +2.6. DESI + Planck: H₀ = 67.90, Ω_m = 0.3077, Δχ² = +2.8 |
| Rivals, DESI + Planck Δχ² | 12/5: +14.5; √6: +5.1; 5/2: +0.5; the data prefer c = 2.52 ± 0.03 |
| ħ at the top of the band, corpus fits | Ω_m changes in the sixth decimal, χ² by 0.001 |
| Bandwidth and K (`cosmology/floor_bandwidth.py`; `NORMALISATION.md` §12) | A bath wholly above the mode contributes (ħγ/2π) × its own log-width (remainder 0.499889 at L = 5, 20, 72.83), so the bandwidth is the band's, L_× = 72.83. Then K = γ/(3π·H_γ,×): 1/π for the bath's Hubble friction against 1.396 ± 0.007 measured; the data need γ = (13.16 ± 0.07)·H_γ,× |
| The dynamics as a quantum effect (`cosmology/floor_dynamics.py`; `NORMALISATION.md` §11) | A mode with friction γ gains ħγ/2π of ground-state energy per e-fold of its bath's bandwidth (checked: 0.477465 against 3/2π = 0.477465). The map mode's Hubble friction is of this kind, and the one-bit crossing is E\*₀ = ½ħγ exactly. With the bath's rate as friction the effect gives 0.4775 per e-fold where the closure needs 2.094 ± 0.011 |
| The four parts of a proof (`cosmology/closure_proof.py`; `NORMALISATION.md` §10) | Link forced to be ħH_γ (E\*₀ ÷ (kT_γ)²/E_P = 538; other powers off by 10²⁹). ε_I ∝ E\*₀² exactly, so one power of L in the quantum; direct addition gives 3.138, quadrature 26.8. π²/4 ⟺ kT_ε = ¼·L·ħH_γ; √6 ⟺ 0.2491. Today's form fixes the epoch (N = 2.3706 against 2.3712 required), not ε_I. At the one-bit crossing the constant is 1.396 ± 0.007 |

## 7. P-B1 under a conserved closure (`cosmology/pb1_closure.py`)

Derivation, gate-by-gate status and the decisions it leaves open are in [PB1_CLOSURE.md](PB1_CLOSURE.md).

**Idea.** The IHD energy density is a function of the expansion rate alone (Rev 14, R1). If that rate is read as the local expansion of the slicing that defines the coarse-graining, the background fixes the action, L = −U(θ) with U − θU′ = ρ_I(θ). The sector is then conserved by construction, has no propagating mode and no anisotropic stress.

![P-B1 closures](cosmology/figures/pb1_closures.png)

| Quantity | Result |
|---|---|
| Background against Rev 13.1 | w_I(0), ε_H(0) and B_I(0) reproduced to 8 digits |
| Conservation (00 equation, not imposed during the evolution) | Residual 2–4×10⁻¹⁰ |
| μ, Σ, slip | Exactly 1 at every scale (against the comoving matter contrast) |
| Growth equation | Source and friction modified by g = ε_I/(1 + κ²), ε_I = 0.0049 today, κ² = 2k²/(9Ω_m a²H²) |
| Growth change today | 9×10⁻⁴ at the Hubble scale, 3×10⁻⁶ at 0.01 h/Mpc, 3×10⁻⁸ at 0.1 h/Mpc |
| (k/ℋ)² coefficient named as the target in Rev 14 | B_I⁽²⁾ = −2B_I/(9Ω_m) = −0.00508 today |
| Largest μ − 1 for any conserved closure without anisotropic stress (fluid with zero sound speed) | 1.3×10⁻³ |

**Reading.**

- Under this closure P-B1 cannot be told from P-B0 by any planned survey.
- The limit holds for the whole class of conserved closures without anisotropic stress, because the sector's inertia is proportional to 1 + w_I, which is 0.002 to 0.004.
- The values withdrawn in Rev 13.1 (about 1%) are ten times larger. An effect of that size needs anisotropic stress, for example from a running effective Planck mass, and the background does not determine it.

### 7.1 The curvature and shear terms of Rev 7.1 eq. 13 (`cosmology/g_variation.py`)

Rev 7.1 defines the scalar as Ξ_R = Θ²/9 + ³R/6 + σ²/6. The closure above keeps the first term. The other two were checked against data.

| Result | Value |
|---|---|
| Action function in closed form | U = ε_I[1 − artanh(Δ)/L_log]; the term C_eff of the dressed background is its metric response |
| Tensor mass from the dressed background | 1 − M_T²/M² = κ_I C_eff/2 = 0.003070 today, identical to Rev 7.1 eq. 179 with the dressed susceptibility |
| Slip if Ξ_R is evaluated locally | Ψ/Φ − 1 = 194.2834 at 0.1 h/Mpc and z_A; Rev 13.1 quotes τ = 194.2833831 |
| Variation of G if Ξ_R is coarse-grained | +2.6×10⁻¹³ per year. Lunar laser ranging measures (0.71 ± 0.76)×10⁻¹³; ranging to Mercury limits it to below 0.4×10⁻¹³ |

- The corpus's magnified term τ is the physical slip of a locally evaluated curvature coupling, not a breakdown of the approximation. It is excluded by galaxy clustering.
- Coarse-graining removes it but also removes screening. The resulting drift of Newton's constant is 2.4σ above the lunar measurement and 6.4 times the Mercury limit.
- Three rescue routes were checked and fail: no averaging length satisfies both clustering and the Solar System, and either term alone changes the speed of gravitational waves by 0.15%.
- The author retired these terms (2026-10-10). The expansion-only closure is the active one; this analysis is kept as a tested prediction.

**Scope.** Linear and late-time; radiation and neutrinos are left out of the perturbation runs. The closure is a classical effective action, not the in-in construction the corpus requires. Whether the expansion rate in u is that of the coarse-graining slices is the author's decision.

