# Second echo search: a simulated source, seven mergers

Working note, 2026-10-11. The search was run under `ringdown/ECHO_SEARCH_CONTRACT_V2.md`, committed (`8a4f22b`) before it was run on any strain and before the strain of the six new events was downloaded. It follows `ECHO_SEARCH_GW250114.md` (first search: no echo; y₀ < 0.54).

Code: `ringdown/echo_model.py`, `ringdown/kerr_kernel.py`, `ringdown/nr_horizon_check.py`, `ringdown/echo_search_v2.py`, `ringdown/echo_search_v2_summary.py`. Output: `ringdown/echo_search_v2.json`.

![Second echo search](ringdown/figures/echo_search_v2.png)

## 1. Result

**No echo, in any of seven mergers or in all of them together.** The combined p-value is 0.40.

**The limit on y₀ depends on what is taken as the wave entering the horizon, and that is still not settled.**

| Source of the echo | Limit on y₀, all seven events |
|---|---|
| The simulated waveform from the peak of the strain, through the published relation (the choice fixed in the contract) | 0.13 |
| The same from the moment the common horizon forms | 0.09 |
| The same from the peak, keeping only frequencies above the horizon's rotation frequency | 0.15 |
| The same from 10 remnant masses after the peak | 0.29 |
| For comparison, the single-mode stand-in of the first search (GW250114 alone) | 0.54 |

The two things asked of this step came out differently:

- **More events:** done, and it helps a little. GW250114 carries half the weight; the other six together are about as sensitive as it is alone.
- **Replacing the stand-in:** it did not remove the uncertainty. It showed where it comes from. Section 3 explains why I do not regard the smaller numbers in the table as safe.

## 2. What changed from the first search

**The source.** The first search took the wave entering the horizon to be a copy of one ringdown mode. Here the waveform seen at infinity after the merger, Z(ω), comes from the numerical-relativity simulation SXS:BBH:0389 (equal masses, no spin, remnant spin 0.686), and the wave sent back toward the horizon is the one the same up-going wave must send (Ma et al. 2022). The echoes at infinity are then ρ·R_bh/(1 − ρ·R_bh) × Z(ω): the first echo is the film stack's reflectivity times the barrier's inner reflectivity times the signal itself.

**Found before any strain was used** (`echo_model.py`):

- For the same single-mode source this relation gives an echo 2.0 to 2.2 times larger than the first search's kernel. The two differ in how they continue the mode's response away from its complex frequency.
- With the full simulated waveform at its true amplitude, the predicted echo is 2.3 to 2.5 times larger than the first search assumed.
- The size still depends on when the source is switched on: 1.47 times larger from horizon formation than from the peak, and 0.49 times from 10 masses after the peak.

**The events.** Seven mergers picked by a rule fixed in advance (loud, heavy, nearly equal masses, small spins; `echo_events.json`). Each has its own remnant mass, spin, delay and scan window.

## 3. What the simulation's own horizon says

The public catalogue gives the common horizon's area against time (`nr_horizon_check.py`). The area still to be gained measures the heat still to be absorbed.

**Late on, the horizon takes up exactly the dominant mode.** *Derived from the simulation.* The remaining area deficit decays at 0.169 to 0.175 per unit mass. Twice the damping rate of the dominant mode is 0.171. This is direct support, from numerical relativity, for the picture that the wave entering the horizon late in the ringdown is that mode.

**Early on, it takes up far more.**

| Time after the common horizon forms | Area still to be gained | Dominant mode alone, extrapolated back | Ratio |
|---|---|---|---|
| 0 | 11.7% | 1.35% | 8.7 |
| 2 | 3.9% | 0.96% | 4.0 |
| 5 | 1.1% | 0.57% | 2.0 |
| 7.6 (the label of the strain peak) | 0.53% | 0.37% | 1.4 |
| 10 | 0.30% | 0.24% | 1.2 |
| 20 | 0.045% | 0.044% | 1.0 |

By the first law the heat absorbed after formation is about 4.1% of the total mass, against 0.5% for the dominant mode alone, and against 2.3% radiated outward over the same span. So more than the dominant mode goes down the well early on. Whether that early uptake is wave energy at frequencies that can come back out through the barrier, the area alone does not say.

**The published relation cannot be right at all frequencies in the template.** *Derived; found after the contract, without using any strain.* Applied across the whole band, it implies the horizon absorbed heat equal to 38% of the total mass (source from the peak). The simulated horizon absorbed 4%. The excess comes from frequencies below the horizon's rotation frequency (185 Hz in the detector for GW250114), where the barrier is nearly closed and the relation multiplies whatever leaks out by a very large factor. About 30% of the template's power sits there. Hence the extra row in the table of section 1, with that band removed.

**I could not fix the absolute size against the simulation.** Even above the rotation frequency, my estimate of the heat implied by the templates exceeds what the horizon absorbed, by a few times to tens of times depending on how the horizon's time label is matched to the waveform's. That may mean the templates overstate the wave entering the horizon, or that the estimate is too crude: it is dominated by frequencies near the rotation frequency, where it is very sensitive to how the source is switched on. Either way it is a warning that **the limits of section 1 could be too strong**.

## 4. Numbers

| Event | Detectors | Fitted waveform SNR | Predicted onset and window, ms | On-source | Background median, 90% | p |
|---|---|---|---|---|---|---|
| GW250114 | H1, L1 | 45.7, 47.7 | 236.0 ± 9.4 | 2.31 | 1.96, 2.81 | 0.29 |
| GW230814 | L1 | 33.9 | 215.1 ± 11.6 | 2.31 | 2.08, 2.90 | 0.35 |
| GW240920 | H1, L1 | 21.0, 25.8 | 273.4 ± 19.2 | 2.63 | 2.18, 2.98 | 0.22 |
| GW231226 | H1, L1 | 24.4, 18.9 | 296.6 ± 20.0 | 1.84 | 2.16, 2.95 | 0.73 |
| GW240615 | H1, L1 | 14.5, 16.2 | 252.8 ± 18.9 | 1.69 | 2.21, 2.99 | 0.85 |
| GW150914 | H1, L1 | 17.3, 12.4 | 232.8 ± 17.3 | 1.50 | 2.22, 3.01 | 0.94 |
| GW190521_074359 | H1, L1 | 11.7, 18.1 | 304.8 ± 31.7 | 1.89 | 2.35, 3.10 | 0.83 |

- H1 has no data at GW230814, so that event is L1 alone.
- In every two-detector event the arrival times differ by under 7 ms and the two fitted phases are 150° to 195° apart, as the detectors' orientation requires.
- The noise statistic has median 1.36 to 1.43 in every event, against 1.386 for Gaussian noise.

**Combination.** Weights: GW250114 0.49, GW240920 0.13, GW230814 0.12, GW231226 0.10, GW190521 0.06, GW240615 0.05, GW150914 0.05. Combined p-value 0.40. Without GW250114: 0.69.

**Limits on y₀** (90%). "As run" is the contract's definition: where 90% of added echoes exceed the on-source value. "Typical" replaces the on-source value by the background's median.

| | Formation | Peak | Peak, above the rotation frequency | Late |
|---|---|---|---|---|
| All seven, as run | 0.09 | 0.13 | 0.15 | 0.29 |
| All seven, typical | 0.08 | 0.12 | 0.14 | 0.26 |
| GW250114 alone, as run | 0.10 | 0.15 | 0.19 | 0.39 |
| GW250114 alone, typical | 0.09 | 0.13 | 0.14 | 0.28 |
| The other six, as run | 0.10 | 0.14 | 0.17 | 0.33 |
| The other six, typical | 0.13 | 0.19 | 0.23 | 0.46 |

Four of the six other events happen to sit low in their backgrounds, GW150914 at the 6th percentile. Their as-run limits are then tighter than the search can support (for GW150914 the limit lands on the bottom of the grid), so for single events the figure shows the safer of the two. For all seven together the as-run limit is the safer one, and it is the one quoted.

## 5. Reading the limit

Putting the first search, this one and section 3 together:

- Nothing is seen. That part does not depend on the source.
- If the published relation holds from the peak of the strain: y₀ < 0.13 to 0.15.
- If it holds only once the horizon's uptake is the dominant mode, 10 masses later: y₀ < 0.29.
- If only the dominant mode enters, with the size the first search gave it: y₀ < 0.54.
- If the wave entering the horizon is smaller still, which section 3 cannot exclude, the limit is weaker than any of these.

My own reading is that y₀ above about 0.3 is unlikely and y₀ above about 0.5 is hard to keep, with the honest caveat that both rest on a source that numerical relativity has not yet pinned down. The model is not ruled out at any y₀: it has no lower bound.

## 6. Departures from the contract

None in the search statistic or the p-values. The following were added or changed, none in response to a result:

1. **Interrupted first attempt.** The first run was cut off when the session ended, after four events had printed their results. The run was restarted with one random stream per event and with each event's result saved, so it can be resumed. On-source values and p-values are identical to those printed the first time.
2. **Faster calculation of added echoes.** Done on a 16 s grid instead of the full stretch. Checked against the original form on GW250114: expected signal-to-noise ratios agree to four digits.
3. **One more source for the limits:** the peak source with frequencies below the rotation frequency removed (section 3).
4. **Typical limits** (section 4), added after GW150914's on-source value came out at the 6th percentile.

## 7. Limits of this result

- The source of the echo, as in sections 3 and 5. It is the largest uncertainty by far.
- One simulated waveform (equal masses, no spin) stands for every event; mass ratios run from 0.77 to 0.96.
- Remnant spins come from a fitting formula, rounded to 0.02.
- The scan windows rest on the catalogue's mass errors; an echo outside the window would be missed.
- All as in the first search otherwise: one spectrum per stretch of data, a template band of 0.2 to 1.5 in units of the remnant's c³/GM, the film stack exactly as the author fixed it.

## 8. What would settle it

The horizon-going wave itself, taken from inside a simulation. Ma et al. (2022) built exactly this for two simulations with unequal masses; it is not in the public catalogue. With it the factor between 0.13 and 0.54 would close. Nothing else of the kind tried here will do so: more events add little, because GW250114 already carries half the weight.
