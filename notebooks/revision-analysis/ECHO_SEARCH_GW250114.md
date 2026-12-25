# Echo search in GW250114: result

Working note, 2026-10-10. The search was run under `ringdown/ECHO_SEARCH_CONTRACT.md`, which was committed (`abd0283`) before the strain was downloaded. The first run on data is committed unchanged as `b30189f`.

Code: `ringdown/echo_search.py`, `ringdown/make_echo_search_figure.py`. Output: `ringdown/echo_search.json`.

![Echo search in GW250114](ringdown/figures/echo_search.png)

## 1. Result

**No echo is seen at the predicted time.** The on-source statistic is ordinary for this noise (p = 0.18).

**Limit on the film strength:** y₀ < 0.54 at 90% confidence with the stand-in as it is. Across the factor of 2 allowed for the stand-in, the limit runs from 0.25 to 1.46.

By the contract's own terms this does not rule the model out, because y₀ has no lower bound. It removes the upper part of the range.

## 2. Numbers

**The data.** Two public files from gwosc.org, 4096 Hz: `H-H1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5` and `L-L1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5`. Each holds one unbroken stretch from its start: 1285 s for H1 and 1275 s for L1. The event is 317 s in, with every data-quality flag passing.

**The ringdown stand-in, fitted to each detector.**

| | H1 | L1 |
|---|---|---|
| Signal-to-noise ratio | 25.5 | 25.8 |
| Reference time, from the catalogue time | +18.60 ms | +16.25 ms |
| Phase of the amplitude | −18.6° | +164.0° |

- Network signal-to-noise ratio 36.3. Arrival difference 2.35 ms.
- The two phases differ by 183°. The two detectors are known to be nearly opposite in sign, so this is as it should be.

**The search** (figure, left and middle).

| Quantity | Value |
|---|---|
| Predicted onset | 235.3 ms after the reference time; scanned over ±12 ms |
| On-source, largest coherent signal-to-noise ratio | 2.95 |
| Background, 12 618 positions: median, 90% point, 99% point | 2.40, 3.18, 4.11 |
| p-value | 0.175 |
| Fitted factor c | 0.84 (not interpreted, by the contract) |

**Upper limits** (figure, right). The predicted echo for each y₀ was added at 2000 background positions.

| y₀ | Expected echo signal-to-noise ratio | Recovered above on-source: stand-in × 0.5 | × 1 | × 2 |
|---|---|---|---|---|
| 0.2 | 1.6 | 21% | 35% | 81% |
| 0.3 | 2.3 | 26% | 54% | 98% |
| 0.5 | 3.5 | 38% | 88% | 100% |
| 0.7 | 4.6 | 53% | 98% | 100% |
| 1.0 | 5.8 | 73% | 100% | 100% |
| 2.0 | 8.8 | 97% | 100% | 100% |
| **90% upper limit** | | **1.46** | **0.54** | **0.25** |

## 3. Cross-checks

| Check | Result |
|---|---|
| Statistic without the link between detectors (declared in the contract) | 3.22; p = 0.38 |
| Each detector alone | H1 2.92, L1 2.58, against a background median of 2.39 in each |
| Onset scanned from −150 to +780 ms (declared in the contract) | The largest value is 3.11, at +480 ms. That is close to where a third echo would fall (+471 ms), but it is below the 90% level of a single window (3.18) and the scan holds about 40 such windows, so it carries no weight. At the second echo (+236 ms) the largest value is 2.11. |
| Background within 60 s of the event only | p = 0.14 |
| Data trimmed to the unbroken 1275 s with faded ends, instead of zeros in the missing part | On-source 2.95; p = 0.173; limit 0.55 (0.25 to 1.47) |
| Noise at a single position | Median 1.41 against 1.39 for Gaussian noise. The bulk is Gaussian. |
| Outliers | 0.2% of positions lie far above Gaussian. They are glitches: the loudest is in H1, 644 s after the event; others are 190 s before and 390, 930 and 950 s after. None is near the event. They stay in the background, which makes the p-value slightly conservative. |

## 4. Against what was expected

Before data, on simulated noise with a ringdown of signal-to-noise ratio 40, the contract recorded an expected limit of 0.35. The data gave 0.54 for two reasons: the fitted ringdown is weaker (36.3), and the on-source value sits at the 82nd percentile of the background, not at its median. Both are ordinary.

## 5. What the limit means

With the stand-in as it is, y₀ < 0.54:

| Quantity | Limit |
|---|---|
| Amplitude reflected by the outermost film, y₀/(2 + y₀) | under 21% |
| Share of a passing wave absorbed in the films | under about 58% |
| Light returned by a black hole (`LIGHT_AND_SOURCES.md` §4; one strength for light and gravity) | under about 5% |
| Comb in the thermal spectrum, peak to trough | under about 1.6 |

The earlier working value y₀ = 0.7, chosen as the strength giving an echo at one eighth of the mode's signal-to-noise ratio, is now disfavoured: 98% of such echoes would have been louder than what is seen. It survives only if the stand-in overstates the wave entering the horizon by a factor of 2.

## 6. Departures from the contract

None in the result. Three things were added after the first run on data, none of which changes a reported number:

1. A diagnostic print of the noise median and outliers.
2. The trimmed cross-check of section 3, prompted by finding that only the first 1285 s of each file hold data. The contract's rule for missing samples (zeros, and no background within 2 s) was applied as written in the main result.
3. The location of the outliers and the single-detector values in section 3.

## 7. Limits of this result

- One event.
- The size of the predicted echo rests on a stand-in for the wave that enters the horizon after merger. That is the largest uncertainty here, a factor of about 2 either way, and it is why three limits are given.
- The stand-in fit may be pulled by the last cycles of the merger (contract, "known weaknesses").
- The template covers 95 to 709 Hz.
- The limit assumes the film stack as the author fixed it: 28 films at heights 2ʲ Planck lengths, strengths halving, delay 698.86 GM/c³. It says nothing about other spacings or delays.

**Follow-up.** Items 1 and 2 below were done in `ECHO_SEARCH_V2.md` and item 3 in `RETURNED_LIGHT_CYGX1.md`. In short: no echo in seven mergers together (p = 0.40); the simulated source predicts a larger echo than the stand-in used here, giving limits of 0.13 to 0.29 depending on when the source starts, but the size of the wave entering the horizon could not be pinned down from public simulation data, so 0.54 stays as the cautious figure.

## 8. What would sharpen it

1. **Replace the stand-in.** A numerical-relativity estimate of the wave entering the horizon would remove the factor of 2, which is larger than anything more data of this kind can give.
2. **More events.** Each loud ringdown gives an independent limit, and limits combine as the root of the summed squares of the ringdown signal-to-noise ratios. Ten events at a ringdown signal-to-noise ratio of 12 alongside this one would tighten the limit by about 1.4.
3. **Light.** The same y₀ sets the light a hole returns, which can be tested without gravitational waves (`LIGHT_AND_SOURCES.md` §6).
