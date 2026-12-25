# Second echo search: contract

Frozen 2026-10-11, before `echo_search_v2.py` was run on any strain and before the strain of any event other than GW250114 was downloaded. The commit that adds this file is the record. Until then the code had been run only on simulated Gaussian noise (`echo_search_v2.py --simulate`, results in `echo_search_v2_simulated.json`).

It follows `ECHO_SEARCH_CONTRACT.md` (first search, GW250114 alone: no echo, p = 0.18) and changes two things: the source of the echo, and the number of events.

## Status of this test

- Same prediction as before: an echo beginning one round trip to the outermost film after the merger, with no free parameter in the delay and one, y₀, in the size.
- It can find the echo or limit y₀. It cannot rule the model out, because y₀ has no lower bound.
- GW250114 has already been searched once with a different template. This is a second look at that event, and it is said so wherever its result is quoted.
- All events were published before the model was written. None is a holdout.

## What changed in the model, and why

**The source of the echo.** The first search took the wave entering the horizon to be a copy of one ringdown mode, with a factor fixed at the mode's complex frequency. Here the waveform at infinity after the merger, Z(ω), is taken from a numerical-relativity simulation (SXS:BBH:0389: equal masses, no spin, remnant spin 0.686), and the wave sent back toward the horizon is the one the same up-going wave must send, R_bh/T × Z at each real frequency (Ma et al. 2022, eq. 8a). The echoes at infinity are then

    E(ω) = ρ·R_bh / (1 − ρ·R_bh) × Z(ω),

with ρ the film stack's reflectivity and R_bh the barrier's reflection from inside (`kerr_kernel.py`, `echo_model.py`).

**Established before data** (`echo_model.py`):

- For the same single-mode source this relation gives an echo 2.0 to 2.2 times larger than the first search's kernel. With the simulated waveform and its true amplitude the predicted echo is 2.3 to 2.5 times larger than the first search assumed. The first search was therefore conservative, roughly as its "stand-in × 2" column.
- What stays open is the time from which the relation applies. Three choices are carried through:

| Source starts | Meaning | Echo size relative to "peak" |
|---|---|---|
| formation | When the common horizon first exists in the simulation, 8.0 remnant masses before the strain peak | 1.47 |
| peak | The peak of the strain; the choice of the first search | 1 |
| late | 10 remnant masses after the peak, from where Ma et al. find the description valid | 0.49 |

- The simulation's own horizon supports the description at late times: the common horizon's remaining area deficit decays at 0.166 to 0.175 per unit mass, against twice the damping rate of the dominant mode, 0.171. Earlier, in its first few masses of time, the horizon grows about nine times more than that mode extrapolated back would give.

## Events

**Rule.** From the GWTC catalogue as served by gwosc.org on 2026-10-11, latest version of each event: network signal-to-noise ratio at least 25; remnant mass at least 50 solar masses; mass ratio at least 0.7; |χ_eff| at most 0.12, with χ_eff given; no documented subtraction of a glitch at the event.

| Event | Network SNR | Remnant mass (source) | z | Remnant spin used |
|---|---|---|---|---|
| GW250114_082203 | 78.6 | 62.9 | 0.09 | 0.68 |
| GW230814_230901 | 43.0 | 59.0 | 0.06 | 0.68 |
| GW240920_124024 | 37.4 | 65.6 | 0.21 | 0.68 |
| GW231226_101520 | 34.7 | 71.6 | 0.23 | 0.66 |
| GW240615_113620 | 26.4 | 57.8 | 0.29 | 0.66 |
| GW150914 | 26.0 | 61.5 | 0.10 | 0.68 |
| GW190521_074359 | 25.9 | 72.6 | 0.21 | 0.70 |

Excluded by the rule: GW241127_061008 (mass ratio 0.33), GW240621_195059 (no χ_eff listed), GW200129_065458 (glitch subtraction in L1 at the event).

- Parameters, file addresses and windows are frozen in `echo_events.json`.
- The remnant spin is from the fit of Barausse and Rezzolla (2009) with both spins set to χ_eff, rounded to the nearest 0.02.
- Every event uses the same simulated waveform, scaled in time by its remnant mass.

## Data

- For each event the 4096 s, 4096 Hz HDF5 files of H1 and L1 named in its gwosc.org record. Virgo is not used.
- Each detector's data are cut to the unbroken stretch around the event. The stretch common to the detectors is used, its ends faded over 4 s. A detector with less than 256 s there is dropped; if the common stretch is under 256 s, the detector with the longest stretch is used alone.

## Method

As in the first contract, with these changes:

1. **Reference time and amplitude.** The simulated waveform, from 90 remnant masses before its peak onward, is fitted by matched filter within ±100 ms of the catalogue time. The data are read as Re[A·F(t − t₀)].
2. **Search template.** The echo for y₀ = 0.3 with the source starting at the peak, kept from 25 ms before the predicted onset to 3.3 delays after the peak.
3. **Window.** Half-width = delay × √(σ_M² + 0.015²) + 4 ms, with σ_M the larger 90% error of the remnant mass as a fraction and 0.015 for the spin.
4. **Statistic, background** as before: largest coherent signal-to-noise ratio squared in the window; background at every 0.1 s in the same stretch, excluding 2 s around the event and 8 s at the ends.
5. **Upper limits.** For each of the three source choices and each y₀ in 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, the predicted echo (c = 1) is added at 1000 background positions with its onset uniform across the window less the 4 ms allowance. The 90% limit is where 90% exceed the on-source value.
6. **Combination.** S = Σ μ_i²·ρ_i², with ρ_i² each event's statistic and μ_i the expected signal-to-noise ratio of the search template in that event. Its background is 20 000 random draws of one background value per event. Combined limits use the same draws of the added echoes, with one y₀ for all events.

Random seed 20261011.

## What is tested and how it is read

- **Primary:** the combined p-value over the seven events.
- **Also reported, no separate claim:** each event's p-value and limits; the combination without GW250114; each detector alone.
- **p above 0.05:** no evidence. Report the limits.
- **p between 0.0013 and 0.05:** not significant. Report as such.
- **p at or below 0.0013:** evidence of excess at the predicted times. Before any claim: more than one event must contribute, and the implied y₀ must be below about 2.
- A single event standing out needs p at or below 0.0013/7.
- The limit quoted as the result is the one for the source starting at the peak. The other two are its stated range.

## What was established before data

On simulated Gaussian noise (design spectrum, two detectors, fitted waveform at signal-to-noise ratio 30 in each):

| Check | Result |
|---|---|
| Reference time | Recovered to 0.2 ms |
| Noise statistic | Median 1.38 against 1.386 |
| Expected echo signal-to-noise ratio, source from the peak | 1.5 at y₀ = 0.1, 2.8 at 0.2, 3.9 at 0.3, 5.9 at 0.5 |
| No echo | p = 0.30; limits 0.22 (peak), 0.14 (formation), 0.53 (late) |
| Echo with y₀ = 0.2 | Recovered at 3.4; p = 0.020 |
| Echo with y₀ = 0.3 | Recovered at 3.8; p = 0.004 |
| Three events sharing y₀ = 0.15 (fitted at 30, 12, 12) | Single p-values 0.024, 0.12, 0.12; combined 0.015 |

## Known weaknesses, accepted in advance

- One simulated waveform (equal masses, no spin) stands for every event. The selected events have mass ratios 0.77 to 0.96 and small spins.
- The relation used for the horizon-going wave holds for waves that come up from inside the barrier. How early after the merger that is true is the open point; hence the three start times. The "formation" time is the simulation's own time label and may be off by several masses.
- The remnant spins come from a fitting formula, not from each event's published posterior.
- Other items as in the first contract: one spectrum per stretch, a template band of 0.2 to 1.5 in units of the remnant's c³/GM, and technical changes forced by the files allowed and listed.
