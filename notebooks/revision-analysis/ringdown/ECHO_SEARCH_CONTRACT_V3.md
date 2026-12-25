# Third echo search: contract

Frozen 2026-10-11, before `echo_search_v3.py` was run on any strain. The commit that adds this file is the record. Until then the code had been run only on simulated Gaussian noise (`echo_search_v3.py --simulate`, results in `echo_search_v3_simulated.json`).

It follows `ECHO_SEARCH_CONTRACT_V2.md` and changes one thing: the film stack in the template. The author approved the search on 2026-10-11 (decisions 1 and 2 of `../MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §10).

## Status of this test

- **What is tested.** The cells law, a proposal the author agreed to carry beside the adopted halving rule: the film at height 2ʲ Planck lengths has strength 4⁻ʲ of the floor's. It has no free number in delay or in size.
- **What it can do.** Because the size is fixed, a missing echo counts against this law, within the assumptions below. That was not so for the adopted law, whose strength has no lower bound.
- **What it cannot do.** The size of any echo rests on the wave entering the horizon after the merger, which is not settled (the same note, §7). The result is therefore stated for four choices of source, and the law is taken as excluded only if every one of them fails.
- All events were published before the model was written. None is a holdout.

## What I have already seen

- **GW250114.** The first search scanned onsets from −150 to +780 ms about 235.3 ms with the halving template. That covers this prediction (+58 ms). Its largest value anywhere was 3.11, below the 90% level of a single window.
- **All seven events.** The second search stored and plotted its statistic from −150 to +500 ms about each event's predicted onset, again with the halving template. This prediction lies 50 to 75 ms inside that range. I saw the figure. I did not examine this delay and recall nothing notable there, and I have not reopened those numbers before writing this.
- The cells template has a different shape (pulses growing fourfold up to the main one, where the halving template fades), so its statistic is a different number, but the two are not independent.

## The template

    film j at height 2ʲ Planck lengths above the horizon, j = 1 … 24, strength y_j = 4⁻ʲ;
    behind it the floor, which absorbs everything.

- The stack is anchored at the floor, one Planck length above the horizon with ℓ_P = √(ħG/c³). It does not depend on where the corpus's band ends, so the author's choice of ħ at the top of the band (2026-10-11) does not enter.
- Films above the 24th are omitted; each is weaker than 4⁻²⁴.
- **Predicted onset:** the round trip to the film above the floor. For GW250114 (62.9 solar masses in the catalogue, spin 0.68, z = 0.09): 293.6 ms after the reference time.
- **Echoes:** E(ω) = ρR_bh/(1 − ρR_bh) × Z(ω), as in the second search, with the same simulated waveform (SXS:BBH:0389), the same kernels and the same four sources: from horizon formation, from the strain peak, from 10 remnant masses after the peak, and from the peak with only frequencies above the horizon's rotation frequency.
- **The scale s.** The predicted echo is multiplied by an amplitude s; s = 1 is the prediction. It stands for the share of the signal that came up through the barrier.

## Events and data

The seven events, files and data rules of the second contract, unchanged (`echo_events.json`). No new downloads.

## Method

As in the second contract, with these changes:

1. **Search template.** The predicted echo (s = 1) with the source from the peak, kept from 30 ms before the predicted onset to 3.3 delays after the peak.
2. **Window.** The same rule applied to the new delay: half-width = delay × √(σ_M² + 0.015²) + 4 ms.
3. **Added echoes.** For each of the four sources and each s in 0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, the echo is added at 1000 background positions. The 90% limit on s is where 90% exceed the on-source value.
4. **Combination.** Weights μ_i², with μ_i the expected signal-to-noise ratio of the prediction (s = 1, source from the peak) in event i.

Random seed 20261012. Each event has its own random stream and its result is kept on disk, so an interrupted run resumes without changing a number.

## What is tested and how it is read

- **Primary:** the combined p-value over the seven events.
- **p at or below 0.0013:** evidence of an excess at the predicted times. Before any claim, more than one event must contribute and the fitted scale must be below about 3.
- **p between 0.0013 and 0.05:** not significant. Report as such.
- **p above 0.05:** no evidence. Then read the combined 90% limit on s:

| Combined limit on s | Reading |
|---|---|
| Below 1 for all four sources | The cells law is excluded by these events, within the assumptions |
| Below 1 for some sources | Excluded if the wave enters the horizon as those sources say; not otherwise. Name them. |
| At or above 1 for all four | Not tested at this sensitivity |

- **Also reported, no separate claim:** each event's p-value and limits; the combination without GW250114; each detector alone.
- A single event standing out needs p at or below 0.0013/7.

## What was established before data

On simulated Gaussian noise (design spectrum, two detectors, fitted waveform at signal-to-noise ratio 30 in each; GW250114's parameters):

| Check | Result |
|---|---|
| Predicted onset and window | 293.6 ± 10.8 ms |
| Noise statistic | Median 1.37 to 1.40 against 1.386 |
| Expected signal-to-noise ratio of the prediction | 3.8 (formation), 2.8 (peak), 2.2 (peak, above the rotation frequency), 1.2 (late) |
| No echo | p = 0.73; limits on s: 0.47, 0.67, 0.78, 1.39 in the same order |
| The predicted echo added | Recovered at 3.69; p = 0.008 |
| Half the predicted echo added | Recovered at 2.91; p = 0.080 |
| Three events with the predicted echo (fitted at 30, 12, 12) | Single p-values 0.032, 0.11, 0.38; combined 0.025 |

GW250114 was fitted at 46 and 48 in the second search, so the prediction should stand at about 4.3 there (source from the peak). From this the search is expected to decide the "formation" and "peak" sources and probably not the "late" one.

## Known weaknesses, accepted in advance

- All those of the second contract: one simulated waveform for every event; the relation for the horizon-going wave and the time from which it holds; spins from a fitting formula.
- The kernel fails its energy check by 3% to 15% at the single frequency nearest the horizon's rotation frequency (found 2026-10-11, the same note §8). The kernels are used as they are.
- The parity factor's form with spin is one of two candidates 24° apart at spin 0.68. A phase common to the whole echo is absorbed by the fitted complex factor; its slope moves the onset by under 3 ms, inside every window.
- The cells law is one of several laws that could be anchored at the floor. A different one would need its own search.
