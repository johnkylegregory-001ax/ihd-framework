# Returned light in Cyg X-1: result

Working note, 2026-10-11. The search was run under `ringdown/LIGHT_ECHO_CONTRACT.md`, committed (`802ba95`) before the data were downloaded.

Code: `ringdown/returned_light.py`, `ringdown/light_echo_search.py`, `ringdown/make_light_echo_figure.py`. Output: `ringdown/light_echo_search.json`.

![Search for returned light in Cyg X-1](ringdown/figures/light_echo.png)

## Correction, 2026-10-12: where the returned light goes

*Mine. Found while tracing rays for `visuals/kerr_shadow/`. It changes the reading of the limit in sections 2 and 4, not the search or the limit itself. Accepted by the author on 2026-10-12. Draft entries for the next revision: `revision/IHD_Revision_16_2_Returned_Light_and_Literature_Corrections.tex`.*

**The error.** Section 2 says the hole sends light back the way it came. The first step is right: near the films every infalling ray is radial for an observer at rest. The second does not follow. A film is a uniform sheet (`LIGHT_AND_SOURCES.md` §3), so it cannot change a ray's angular momentum L. To retrace its path a ray would need L reversed. It leaves with the L it came with and goes on round the hole in the same sense. For the observer at rest the two differ by an angle of order the lapse, 10⁻⁴⁰; back at large radius that is the whole of L.

**Where a returned ray leaves** (no spin; 0° is back the way it came, 180° is straight on; `ringdown/returned_light_direction.py`, and by ray tracing in `visuals/kerr_shadow/trace.py --check`, which agree to 0.02°):

| Impact parameter b, GM/c² | 0.25 | 0.5 | 1 | 2 | 3 | 4 | 4.5 | 5 |
|---|---|---|---|---|---|---|---|---|
| Leaves at | 14° | 29° | 58° | 120° | 192° | 291° | 8° after one turn | 170° after one turn |

Only rays aimed almost at the centre come back toward their source.

**The copy an observer sees from a compact source**, as a fraction of R, against the angle between observer and source seen from the hole:

| Source at | 0–5° | 5–10° | 10–20° | 20–35° | 35–60° | 60–90° | 90–120° | 120–150° | 150–180° | Mean over all directions |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 GM/c² | 1.76 | 0.85 | 0.50 | 0.32 | 0.24 | 0.21 | 0.22 | 0.25 | 0.29 to 0.30 | 0.203 |
| 10 GM/c² | 0.53 | 0.21 | 0.12 | 0.073 | 0.052 | 0.045 | 0.049 | 0.063 | 0.08 to 0.09 | 0.057 |

- The mean equals the captured fraction, as it must. So the rows for a source spread round the hole stand: 0.20·R and 0.057·R.
- Rays that leave after one whole turn all cross the line through the source. Near that line the copy grows as 1/sin of the angle: a glory. That is why the copy is of order R within about 10° of the line. Exactly on the line the nearly radial rays alone give R/(r − 1)², which is R/16 at 5 GM/c².
- A compact source "outside the cone" does not give nothing. It gives 0.2·R to 0.3·R at 5 GM/c².

**The reading of the limit, corrected.** Cyg X-1 is seen 27° from its axis.

| If the X-ray source is | Copy | Limit on R | Limit on y₀ | Was |
|---|---|---|---|---|
| Compact, on the axis at 5 GM/c² | 0.33·R | 2.2% | 0.31 | 0.16 |
| Compact, on the axis at 10 GM/c² | 0.074·R | 9.7% | 0.84 | 0.16 |
| Spread round the hole at 5 GM/c² | 0.20·R | 3.5% | 0.42 | 0.42 |
| Spread round the hole at 10 GM/c² | 0.057·R | 12.6% | about 1 | about 1 |

- **The light limit on y₀ is 0.31 at best, not 0.16.** It is no longer stronger than the gravitational-wave limits in any geometry.
- **The cells law is not excluded by light.** It returns 1.14%; the copy would be 0.37% for a compact source at 5 GM/c² and 0.08% at 10, against the limit of 0.72%. `ECHO_SEARCH_V3.md` §1 and §5 said the opposite for a compact source.
- What still holds: no copy was found, and it is smaller than 0.72% of the direct light for delays of 0.11 to 2.6 s.

**Limits of the correction.** No spin and a source at rest, as in the original. Cyg X-1 spins near its maximum, where two more things enter: the turn of the returned light about the spin axis while it is below, and a change of the ray's polar momentum at a film of fixed height (`visuals/kerr_shadow/trace.py`, `check_kick.wls`). The table is a guide to the size of the effect, not a model of Cyg X-1.

**In the corpus.** The retro-reflector sentence and the readings that rest on it are in Revision 16 §11 (Light) and §13.2 (Reading: "y₀ < 0.16 only if the X-ray source is compact and seen through the capture cone"), and in Revision 16.1 §9 (last paragraph: the cells law "excluded for a compact X-ray source inside the capture cone"). The contract `ringdown/LIGHT_ECHO_CONTRACT.md` carries the same sentence and is left as frozen.

## 1. Result

**No delayed copy of the light curve is found.** The largest ripple in the predicted range has p = 0.042, which by the contract is not significant, and it sits at the very edge of the range where it is explained by broad features of the spectrum (section 3).

**Limit:** a delayed copy of Cyg X-1's X-ray light is smaller than 0.72% of the direct light (90% confidence), for any delay between 0.11 and 2.6 s.

**This is a limit on the copy, not directly on y₀.** What it means for y₀ depends on where the X-ray source sits (section 4).

## 2. What was predicted

With the films acting on light (author, 2026-10-10), a black hole returns the fraction R(y₀) of the light that falls in, one round trip to the outermost film later (`LIGHT_AND_SOURCES.md` §4 and §6).

**The hole sends light back the way it came.** *Derived.* *(Wrong: see the correction above. The table below is replaced by the one there.)* Near the films every infalling ray is radial for an observer at rest. It is turned straight back and retraces its path. So the hole is a retro-reflector: light from a source returns to that source and carries on outward, in the direction opposite to the one it left in. It is not a mirror ball that scatters light to all sides.

| Where the source is | Strength f of the delayed copy the observer sees |
|---|---|
| Compact, and seen through the hole's capture cone (between observer and hole) | R |
| Spread evenly round the hole at 5 GM/c² | 0.20·R |
| Spread evenly round the hole at 10 GM/c² | 0.057·R |
| Compact, but outside the cone as seen by the observer | 0 |

The capture cone of a source at rest at radius r (no spin) has a half-angle of 54° at 5 GM/c² and 28° at 10.

**Delay.** For Cyg X-1 (21.2 solar masses) it depends strongly on the spin, which is close to its maximum: 0.13 s at spin 0.95, 0.25 s at 0.99, 0.58 s at 0.9985. The range searched, 0.11 to 2.6 s, covers masses 19 to 23.4 and spins 0.95 to 0.9999.

**Signature.** A copy of strength f at delay τ multiplies the power spectrum by 1 + 2f·cos(2πντ): a ripple of period 1/τ, between 0.4 and 9 Hz here.

## 3. Numbers

**The data.** Rossi X-ray Timing Explorer, proposal 40099, the first ten observations of Cyg X-1 in 1999 with binned-mode data: 17 files, 55 MB, from NASA's HEASARC archive. 604 unbroken segments of 64 s, 38.7 ks in all, at 3000 to 4500 counts per second. (The contract says 18 files; the list it froze holds 17.)

| Quantity | Value |
|---|---|
| Share of the measured power that comes from the source | 91% at 3 Hz, 59% at 10 Hz, 17% at 30 Hz |
| One standard error on a copy at 0.25 s | 0.14% |
| Largest ripple in the range | 0.50% at 0.110 s, 3.76 standard errors |
| p-value (400 artificial spectra) | 0.042 |
| Noise check, delays of 3 to 8 s | Mean +0.01, spread 0.96 (1 expected) |
| 90% upper limit, any delay in the range | 0.72% |

**The largest value is not an echo-like peak.** *Diagnostics added after the run.*

- It is at 0.110 s, the first delay scanned. Just below the range the scan swings from −3.9 standard errors at 0.05 s to +3.8 at 0.11 s and back to −2.5 at 0.16 s. A slow, large swing at short delays is what a broad feature of the spectrum, a few hertz wide, leaves when a smooth curve does not follow it exactly. The contract named the smooth model as a weakness.
- The largest true local peak inside the range is 2.97 standard errors at 0.332 s. With a few hundred independent delays tried, that is ordinary.
- In the two halves of the data the largest values fall at different delays (0.354 s in the first five observations, 0.110 s in the last five).

The limit of 0.72% is computed against the inflated edge value, so it is conservative.

## 4. What the limit means for y₀

*(The first and last rows are replaced by the table in the correction above.)*

| If the X-ray source is | Then | Limit on y₀ |
|---|---|---|
| Compact and seen through the capture cone (f = R) | R < 0.72% | 0.16 |
| Spread round the hole at 5 GM/c² (f = 0.20·R) | R < 3.6% | 0.42 |
| Spread round the hole at 10 GM/c² (f = 0.057·R) | R < 12.6% | about 1 |
| Compact and outside the cone | nothing | none |

Cyg X-1 is seen 27° from its axis. A compact source on the axis lies inside the cone if it is within about 10 GM/c² of the hole. Where the X-ray source of Cyg X-1 actually is in its hard state is debated, so none of these rows can be picked with confidence.

**How this sits with the gravitational-wave limit.** The echo searches give y₀ below 0.15 to 0.54 depending on the source model (`ECHO_SEARCH_V2.md`). The light limit is as strong only in the most favourable geometry. It is an independent check with different physics and different weaknesses, and it found nothing.

## 5. Other places to look, and why not

| Source | Delay | Assessment |
|---|---|---|
| Other X-ray binaries (GRS 1915+105, GX 339-4, MAXI J1820+070) | 25 to 150 ms | Same method applies. Ripple periods of 7 to 40 Hz, where the source's share of the power is small, so more data are needed. |
| Sgr A\* | 3.5 to 5.7 hours | Flares come from about 8 GM/c², where 9% of the light is captured. The copy would be under 0.5% of a flare, hours later, against variability that is itself correlated over hours. Not testable with present data. |
| M87\* | 8 to 12 months | No suitable variability record. |
| Images of the shadow | | A surface returning under about 30% cannot be told from a black hole (`LIGHT_AND_SOURCES.md` §6). |

## 6. Departures from the contract

None in the result. Added after the run, and marked as such above: the scan below the range, the list of local peaks, and the two halves of the data. The count of files in the contract was wrong by one.

## 7. Limits of this result

- The geometry factor, as in section 4. It is the main uncertainty and is not small.
- The capture cone and its fractions are for a hole without spin and a source at rest. Cyg X-1 spins fast, which changes them.
- The copy is assumed to vary exactly as the direct light does, in the same band (2 to 13 keV).
- One source, one epoch, one instrument.
- The smooth model of the spectrum leaves structure at the shortest delays. A better model would sharpen the limit there.
