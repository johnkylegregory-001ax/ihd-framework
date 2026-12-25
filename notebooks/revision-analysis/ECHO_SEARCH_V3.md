# Third echo search: the cells law, seven mergers

Working note, 2026-10-11. The search was run under `ringdown/ECHO_SEARCH_CONTRACT_V3.md`, committed (`f24e468`) before any strain was searched with this template. The author approved it the same day.

Code: `ringdown/echo_search_v3.py`, `ringdown/echo_search_v3_summary.py`, `ringdown/make_echo_search_v3_figure.py`. Output: `ringdown/echo_search_v3.json`, `ringdown/echo_search_v3_summary.json`.

![Third echo search](ringdown/figures/echo_search_v3.png)

## 1. Result

**No echo at the cells law's delay.** Combined p-value 0.996 over seven events.

**The cells law is excluded unless the wave entering the horizon is at the small end of the range considered.** The law has no free number, so the test is of the prediction itself, s = 1.

| Source of the wave entering the horizon | 90% limit on s, as run | 90% limit on s, typical | Chance of p < 0.05 had the law been true |
|---|---|---|---|
| From horizon formation | 0.25 | 0.46 | 99.9% |
| From the strain peak | 0.25 | 0.64 | 90% |
| From the peak, above the rotation frequency | 0.25 | 0.74 | 73% |
| From 10 remnant masses after the peak | 0.25 | 1.30 | 25% |

- "As run" is the contract's rule. By its letter all four are below 1 and the law is excluded.
- I do not rest on that column, for the reason in section 3. By the typical column the law is excluded for three of the four sources and not for the fourth.
- With the Cyg X-1 result (`RETURNED_LIGHT_CYGX1.md`: excluded if the X-ray source is compact and inside the capture cone), the cells law survives only if the horizon-going wave is small and the X-ray source is spread out. *(Corrected 2026-10-12: the light limit does not exclude the cells law in any geometry; see the correction in `RETURNED_LIGHT_CYGX1.md`. This search's own limits are unaffected.)*

## 2. Numbers

**The law tested** (`MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §5.4): the film at height 2ʲ Planck lengths has strength 4⁻ʲ of the floor's, j = 1 to 24. Reflectivity 0.122 at the dominant mode. The echo begins one round trip to the film above the floor.

| Event | Detectors | Fitted SNR | Onset and window, ms | On-source | Background median, 90% | p | Expected SNR of the prediction (formation / peak / late) |
|---|---|---|---|---|---|---|---|
| GW250114 | H1, L1 | 45.7, 47.7 | 293.6 ± 10.8 | 0.96 | 2.04, 2.89 | 0.989 | 5.13 / 3.79 / 1.63 |
| GW230814 | L1 | 33.9 | 267.6 ± 13.5 | 1.72 | 2.17, 2.97 | 0.81 | 2.55 / 1.88 / 0.80 |
| GW240920 | H1, L1 | 21.0, 25.8 | 340.0 ± 22.9 | 2.02 | 2.28, 3.04 | 0.70 | 2.67 / 1.99 / 0.86 |
| GW231226 | H1, L1 | 24.4, 18.9 | 372.3 ± 24.0 | 2.23 | 2.26, 3.02 | 0.52 | 2.41 / 1.76 / 0.75 |
| GW240615 | H1, L1 | 14.5, 16.2 | 314.5 ± 22.6 | 1.90 | 2.31, 3.07 | 0.79 | 1.68 / 1.23 / 0.52 |
| GW150914 | H1, L1 | 17.3, 12.4 | 289.6 ± 20.6 | 2.33 | 2.32, 3.08 | 0.49 | 1.62 / 1.18 / 0.50 |
| GW190521_074359 | H1, L1 | 11.7, 18.1 | 382.6 ± 38.7 | 2.16 | 2.46, 3.19 | 0.73 | 1.71 / 1.27 / 0.55 |

- The noise statistic has median 1.37 to 1.40 in every event, against 1.386 for Gaussian noise.
- **Combination.** Weights: GW250114 0.49, GW240920 0.13, GW230814 0.12, GW231226 0.11, GW240615 0.05, GW150914 0.05, GW190521 0.05. Combined p = 0.996. Without GW250114: 0.92.

**Limits on s** (90%; "above 2.8" is off the grid):

| | Formation | Peak | Peak, above the rotation frequency | Late |
|---|---|---|---|---|
| All seven, as run | 0.25 | 0.25 | 0.25 | 0.25 |
| All seven, typical | 0.46 | 0.64 | 0.74 | 1.30 |
| GW250114 alone, typical | 0.48 | 0.68 | 0.80 | 1.34 |
| The other six, typical | 0.71 | 1.01 | 1.19 | 2.03 |

Had the law been true, the share of predicted echoes that would have exceeded even the background's median is 100%, 99.7%, 98.4% and 80% for the four sources.

## 3. The on-source values are low

| Event | Percentile of the on-source value in its background |
|---|---|
| GW250114 | 1.1 |
| GW230814 | 19 |
| GW240920 | 30 |
| GW231226 | 48 |
| GW240615 | 21 |
| GW150914 | 51 |
| GW190521_074359 | 27 |

- All seven are at or below the middle. Fisher's combination for "too low" gives 23.3 on 14 degrees of freedom, about 1 in 18.
- For the combined statistic the on-source value is at the 0.3rd percentile.
- I found no cause. For GW250114 each detector alone gives 1.47 (H1) and 2.05 (L1). The stored scan from −150 to +500 ms has median 1.17 and its largest value, 3.22, lies 25 ms before the window; with about thirty windows in the scan that is ordinary. A signal cannot lower the statistic, so this is either chance or a property of the noise just after a loud event that the background does not share.
- **Consequence.** With the on-source value that low, every added echo exceeds it and the as-run limit sits on the bottom of the grid (0.25). The typical limit replaces the on-source value by the background's median. It answers "how strong an echo would this search usually have seen", and it is the column I rely on.

## 4. Departures from the contract

None in the run. Added afterwards, changing no stored number (`echo_search_v3_summary.py`):

1. The typical limits, for the reason above. The second search needed the same addition.
2. The power of the search at s = 1.
3. The percentiles and the look at the on-source value.

The contract's reading table used the as-run limit. I report what it gives and state that I rely on the typical one, which is the weaker claim.

## 5. What it means for the model

- The adopted law (strengths halving inward from a free y₀) is untouched: this search did not look at its delay.
- The cells law was the one proposal with no free number. It needed the reflecting films at the bottom of the stack, with a reflectivity of 0.12 fixed by the ratio of cells. That is now excluded for the three larger sources and by light for a compact source.
- A law anchored at the floor with a weaker first film (strength below about 0.64 × ¼ for the source from the peak) is not excluded. Any such law would need its own reason and its own search.
- The size of the wave entering the horizon (N2) is again what limits the conclusion.

## 6. Limits of this result

- Those listed in the contract: one simulated waveform for every event, the relation for the horizon-going wave, spins from a fitting formula, the kernel's weakness at one frequency.
- The first and second searches had already scanned this delay with a different template (contract, "What I have already seen").
- The low on-source values are unexplained.
