# Echo search in GW250114: contract

Frozen 2026-10-10, before the strain was downloaded. The commit that adds this file is the record; `echo_search.py` was first run on data after it. Until then the code had been run only on simulated Gaussian noise (`echo_search.py --simulate`, results in `echo_search_simulated.json`).

## Status of this test

- It tests one prediction of the binary film stack (`LEAF_FILM_STACK.md` §13, `EVAPORATION_LOG_SPACE.md` §2): an echo of the GW250114 ringdown beginning 235.3 ms after the ringdown begins, detector frame.
- The delay has no free parameter. The size has one, the strength y₀, and y₀ has no lower bound in the model. So the test can find the echo or limit y₀. **It cannot rule the model out.**
- The size also rests on a stand-in for the wave that enters the horizon after merger (a copy of the dominant ringdown mode), good to a factor of about 2. Limits on y₀ are therefore given for the stand-in amplitude as it is, halved, and doubled.
- GW250114 was published before the model was written, so by the corpus's own rule (Revision 14.9 §7) this is a post-hoc test on existing data, not a holdout.

## Model, fixed

- Template: `echo_template.echo(stack=binary_stack(y₀))` with the kernel of `kerr_transfer.json`, as committed at `dc32482`.
- Remnant: 62.7 solar masses (source frame), spin 0.68, redshift 0.09. Films at heights 2ʲ Planck lengths from the floor, strengths halving, 28 films.
- Ringdown stand-in: `echo_template.RINGDOWN` (247.7 Hz, damping time 4.13 ms, switched on over 2 ms).
- Echo train kept from 20 ms before the predicted onset to 1.0 s after the ringdown begins (the first three echoes).
- Search shape: the template for y₀ = 0.5.

## Data

- `H-H1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5` and `L-L1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5` from `https://gwosc.org/archive/data/O4b_4KHZ_R1/1420820480/` (about 41 MB each; 4096 s at 4096 Hz).
- Event time from the catalogue (GWTC-5.0, version 2): GPS 1420878141.2.
- Samples without data are set to zero, and no background position is taken within 2 s of one. No other data-quality cut is made.

## Method

1. **Whitening.** One spectrum per detector: Welch's method with 4 s segments and the median. Band 40 to 1500 Hz.
2. **Reference time and amplitude.** In each detector the ringdown stand-in is fitted by matched filter within ±30 ms of the catalogue time. The peak gives that detector's reference time t₀ (to a fraction of a sample) and complex amplitude A, with the data read as Re[A·R(t − t₀)].
3. **Prediction.** The model then gives the echo in each detector as Re[c·A·E(t − t₀ − τ)], with E the complex echo train, c = 1 and τ = 0.
4. **Statistic.** The complex number c is left free (two real numbers for the whole network; the link between the detectors is kept). The onset shift τ is scanned over ±12 ms: ±8 ms from the remnant's mass, spin and redshift, and 4 ms for the ambiguity in when the stand-in begins. The statistic is the largest coherent signal-to-noise ratio squared in that window.
5. **Background.** The same statistic with both reference times moved together by every multiple of 0.1 s through the file, except within 2 s of the event and 8 s of the file's ends. The p-value is (1 + number of background values at or above the on-source value)/(1 + number of background values).
6. **Upper limit.** For each y₀ in 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0 the predicted echo (c = 1, shape for that y₀, onset shift uniform in ±8 ms) is added at 2000 background positions. The 90% upper limit is the y₀ at which 90% of these exceed the on-source statistic, by linear interpolation. It is computed three times: stand-in amplitude ×1, ×0.5 and ×2.

One test is made: one template, one window, one statistic. Random seed 20261010.

## What will be reported whatever the outcome

- The fitted reference times, amplitudes and signal-to-noise ratios of the stand-in.
- The on-source statistic, the background distribution, and the p-value.
- The three upper limits on y₀.
- As cross-checks only, with no claim attached: the statistic without the link between detectors, and the signal-to-noise ratio against onset shift from −250 ms to +800 ms.

## Reading of outcomes, fixed in advance

- **p above 0.05:** no evidence of the echo. Report the upper limits on y₀.
- **p between 0.0013 and 0.05:** not significant. Report it as such, with the upper limits. No claim.
- **p at or below 0.0013 (three standard deviations, one-sided):** evidence of excess signal at the predicted time. Before any claim it must also hold that both detectors contribute, that the wide scan shows no comparable peak away from the predicted delay, and that the implied y₀ is below about 2 (the limit from horizon-scale images of light, `LIGHT_AND_SOURCES.md` §6). It would then be a result about one event, to be tested on others.
- The fitted phase of c and the onset shift are not interpreted. The echo is narrow in frequency, so a shift of the onset and a turn of the phase are nearly the same thing. (Seen in the simulations below.)
- A limit on y₀ applies equally to the returned light of `LIGHT_AND_SOURCES.md` §6, since the author fixed one strength for both.

## What was established before data

On simulated Gaussian noise with the advanced-LIGO design spectrum, two detectors, and a ringdown stand-in of network signal-to-noise ratio 40 (`echo_search.py --simulate`):

| Check | Result |
|---|---|
| Reference time recovered | To 0.1 ms in each detector |
| Statistic at a single shift in noise | Mean 2.00 and 99% point 9.2, as for two Gaussian degrees of freedom (2 and 9.21) |
| Background, largest value in the ±12 ms window | Median signal-to-noise ratio 2.1; 90% point 2.95; 99% point 3.7 |
| Expected echo signal-to-noise ratio | 0.86 at y₀ = 0.1, 3.6 at 0.5, 4.6 at 0.7, 5.9 at 1.0, 8.8 at 2.0 |
| No echo present | p = 0.52; upper limit y₀ < 0.35 (0.17 to 0.83 across the stand-in range) |
| Echo with y₀ = 1.0 added | Recovered at 6.7, p = 0.0001 |
| Echo with y₀ = 0.5 added | Recovered at 5.0, p = 0.0001 |

So if the real noise and ringdown are like the simulation, the search can find an echo with y₀ of about 0.5 or more and otherwise limits y₀ to about 0.35, within a factor of about 2 either way.

## Known weaknesses, accepted in advance

- The simulation has no inspiral or merger before the ringdown. In the data the stand-in fit can be pulled by the last cycles of the merger: the reference time by a few milliseconds (covered by the window) and the amplitude by some tens of percent (inside the factor of 2 already allowed).
- The spectrum is taken as constant over the 4096 s. Drifts and glitches broaden the background, which makes the p-value conservative.
- The template covers 95 to 709 Hz, the range over which the transfer kernel was computed.
- The common spin-dependent phase of the echo is not derived (`LEAF_FILM_STACK.md` §11). Leaving c free covers it.
- Technical changes forced by the data files (their format, or gaps) are allowed. Any such change will be listed with the result.
