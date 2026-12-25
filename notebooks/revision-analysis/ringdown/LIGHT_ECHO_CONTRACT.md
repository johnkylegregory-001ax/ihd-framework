# Returned light in Cyg X-1: contract

Frozen 2026-10-11, before the data files were downloaded. The commit that adds this file is the record. Until then only file headers had been read (to learn the format), and the code had been run only on simulated light curves (`light_echo_search.py --simulate`, results in `light_echo_simulated.json`).

## Status of this test

- The author fixed that the films act on light with the same strength as on gravitational waves (`LIGHT_AND_SOURCES.md`). A black hole then returns a fraction R(y₀) of the light that falls in, one round trip to the outermost film later.
- Near the films every infalling ray is radial, so it is turned straight back and retraces its path. Light from a source returns to it and carries on outward. An observer who sees a compact source through the hole's capture cone receives a delayed copy of strength f = R. For a source spread round the hole the copy has strength f = R × g, with g the fraction of its light the hole captures (0.2 at 5 GM/c², 0.06 at 10).
- **So this test measures f, the strength of a delayed copy, not y₀.** Turning a limit on f into a limit on y₀ needs the geometry of the X-ray source, which is not known. A detection would not need it.
- The data are from 1999. This is not a holdout.

## Prediction

A light curve x(t) = s(t) + f·s(t − τ) has its power spectrum multiplied by 1 + 2f·cos(2πντ) + f²: a ripple of period 1/τ.

For Cyg X-1 the delay depends strongly on the spin, which is close to its maximum:

| Mass, solar | Spin | Delay τ |
|---|---|---|
| 19.0 | 0.95 | 0.116 s |
| 21.2 | 0.95 | 0.129 s |
| 21.2 | 0.99 | 0.247 s |
| 21.2 | 0.9985 | 0.576 s |
| 23.4 | 0.9999 | 2.32 s |

The range searched is 0.11 to 2.6 s.

## Data

- Rossi X-ray Timing Explorer, Proportional Counter Array, proposal 40099 (monitoring of Cyg X-1, 1999).
- The first ten observations in archive order that hold binned-mode files (mode B_2ms_8B_0_35_Q, 2 ms bins, 2 to 13 keV): 18 files named in `light_echo_files.json`, 55 MB in all, from `https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO4/P40099/`.
- Counts are summed over the eight energy bands. Rows flagged for spillage or with no counts are treated as gaps.

## Method

1. Cut the data into unbroken 64 s segments. Average their power spectra (Leahy normalisation).
2. Counting-noise level: the mean power between 180 and 250 Hz.
3. Smooth model: a polynomial of degree 7 in log-log through the logarithmically binned power between 2 and 128 Hz.
4. For each trial delay, in steps of 2 ms, the least-squares size of the ripple between 3 and 100 Hz, weighted by the share of the power that comes from the source: f(τ) and its standard error σ_f.
5. **Statistic:** the largest f/σ_f over 0.11 to 2.6 s. One-sided: the copy is added light.
6. **p-value:** from 400 artificial spectra drawn about the smooth model and analysed the same way.
7. **Upper limit:** ripples of size f in 0.2%, 0.3%, 0.5%, 0.75%, 1%, 1.5%, 2%, 3%, 5% are put into artificial spectra at a random delay in the range. The 90% limit is where 90% exceed the observed statistic.
8. **Check on the noise:** f/σ_f for delays of 3 to 8 s, where nothing is predicted, should have unit spread.

One test. Random seed 20261011.

## Reading of outcomes, fixed in advance

- **p above 0.05:** no evidence of a copy. Report the limit on f, and what it would mean for y₀ if f = R and if f = 0.2·R.
- **p between 0.0013 and 0.05:** not significant. Report as such.
- **p at or below 0.0013:** evidence of a ripple. Before any claim: the ripple must appear in the first five and the last five observations separately at the same delay, and the spread outside the predicted range must be close to 1.
- A limit on f here does not replace the gravitational-wave limit on y₀. It is a separate statement about returned light.

## What was established before data

On simulated light curves (38 ks, 5000 counts per second, a spectrum of broad components with 30% variability):

| Check | Result |
|---|---|
| Noise outside the predicted range | Mean 0.0, spread 0.91 to 1.01 |
| Smallest detectable copy at 0.25 s (one standard error) | 0.15% |
| No copy | p = 0.73; limit f < 0.45% |
| Copy of 1% at 0.3 s | Found at 0.306 s, 4.2 standard errors, p = 0.005 |
| Copy of 2% at 0.3 s | Found at 0.300 s, 12.3 standard errors, p = 0.002 (the smallest the 400 draws allow) |

## Known weaknesses, accepted in advance

- The geometry factor, as above.
- The predicted range of delays is wide because the spin is near its maximum, where the delay changes fast. That costs sensitivity through the number of delays tried.
- The source's spectrum changes between observations. The average is still smooth, and a ripple at a fixed delay survives averaging.
- A smooth model can absorb part of a slow ripple (short delays). The added ripples pass through the same model, so the limit accounts for it.
- The copy is taken to vary exactly as the direct light does, in the same energy band.
- Dead time in the detector changes the counting-noise level smoothly and is not expected to make ripples of these periods. This is not tested.
