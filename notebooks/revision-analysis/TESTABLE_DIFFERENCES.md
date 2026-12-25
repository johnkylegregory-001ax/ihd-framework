# Where IHD differs from ΛCDM and standard gravity

**Historical analysis snapshot.** This map was compiled before the accepted Revisions 16 and 16.1. Use the [current research baseline](../corpus/CURRENT_STATUS.md) for the active model and source hierarchy. In particular, the 28-film and 235 ms figures in item 2.5 and the three-mode relation in item 2.6 are no longer current.

Compiled 2026-10-10 from a full read of the cosmology and horizon documents (Revisions 7.1, 8.3, 9–9.4, 10.1, 11, 13.1–15.4, the Roman programme, horizon sector Rev1–3 and 14.7–14.9), plus independent calculation in `analysis/`. Quotations are the corpus's own words.

## Summary

There are three kinds of difference:

1. **Computed and different, but too small to measure.** The background expansion and everything that follows from it on the active branch (P-B0).
2. **Potentially large and distinctive, but the size is not yet derived.** The blind matter fraction, the response-sector shift in H(z), scale-dependent gravity (P-B1), gravitational-wave propagation, and black-hole ringdown.
3. **Not differences.** The Hubble constant, dark matter, the CMB angle, and the 20-object residuals.

Revision 14.2 §1 states the current position: "The framework currently has no result that could fail." The one exception is noted in 1.2 below: the sign of the dark-sector evolution is already fixed and is opposite to what DESI's combined analysis hints at.

## 1. Computed, different, too small to measure (P-B0 branch)

### 1.1 Sizes

Independent calculation at the same Ω_m (`analysis/cosmology/pb0_observables.py`), agreeing with Rev 13.1 §6–7:

| Quantity | IHD relative to ΛCDM, z = 0 to 3 |
|---|---|
| Dark-sector equation of state | w = −0.9979 today, −0.9958 at z = 1 (ΛCDM: −1) |
| Expansion rate H(z) | up to +0.083% |
| Comoving distance | down to −0.062% |
| Growth factor D | down to −0.084% |
| fσ₈ (same primordial amplitude) | down to −0.16% |
| Lensing efficiency D_l D_ls / D_s (Rev 13.1) | −0.06% to −0.08% |
| Distance to last scattering (Rev 7.1) | −0.029% |

Stage-IV surveys target roughly percent-level growth and distance measurements. Rev 15.4 §7 labels this branch "below Stage-IV discrimination".

### 1.2 The sign is already testable

Fitted with the standard two-parameter form, the IHD background is w₀ = −0.9977, w_a = +0.004 (Rev 7.1 Table 4): always slightly above −1, never phantom. The DESI DR2 + CMB + Pantheon+ combination quoted in Rev 7.1 is w₀ = −0.838 ± 0.055, w_a = −0.62 (+0.22/−0.19). Rev 7.1 tested forcing agreement and rejected it (it needs L_log = 3.24 and breaks the CMB distance by 1.8%).

Consequence: if the evolving-dark-energy signal firms up, the present IHD background is excluded together with ΛCDM. If it fades, IHD survives with ΛCDM. On this question IHD and ΛCDM stand or fall together.

## 2. Potentially distinctive, size not yet derived

| # | Difference | What is fixed | What is missing | Data that could test it |
|---|---|---|---|---|
| 2.1 | **Blind matter fraction.** Ω_m derived from the Gamma Energy Floor ε_I instead of fitted (Rev 15–15.4) | The chain ε_I → α_I → Δ₀ → Ω_m(H₀) | The microscopic spectrum that gives ε_I, to 0.33%. No number exists. | DESI / Euclid / Roman Ω_m |
| 2.2 | **Response-sector shift in H(z)** (Rev 10.1 §11–13; 14.9–14.11) | Sign: it "can raise H(z) but cannot suppress it"; distances and supernova magnitudes go down. Redshift shape for three closures. | The amplitude ("blocked by PSD-1 through PSD-8") and a well-defined starting epoch (see `analysis/README.md` §6.2). Fitted limit: at most a 0.5–1.1% rise in H(z). | Cosmic chronometers, radial BAO, supernovae |
| 2.3 | **Scale-dependent gravity (P-B1):** μ, Σ, slip ≠ 1 | Under the minimal conserved closure (`analysis/PB1_CLOSURE.md`): μ = Σ = slip = 1 exactly, growth changed by at most 0.09% at the Hubble scale. For any conserved closure without anisotropic stress, \|μ − 1\| ≤ 1.3×10⁻³. The Rev 7.1 values (μ = 1.0118, Σ = 1.0088, slip = 0.9942 at z = 0.347) were withdrawn in Rev 13.1. | Whether the IHD functional contains a non-minimal coupling (a running effective Planck mass). Only that could give an effect surveys can see. Also the author's decision on what the expansion rate in u refers to. | Euclid, Roman, Rubin weak lensing and clustering |
| 2.4 | **Running tensor mass and gravitational-wave friction** (Rev 7.1 §18). **Retired by the author, 2026-10-10.** | It predicted, with no free parameter, 1 − M_T²/M² = 0.0031 today and Ġ/G = +2.6×10⁻¹³ per year (`analysis/PB1_CLOSURE.md` §6–7). | Nothing: the prediction was tested and failed. Ranging to Mercury limits \|Ġ/G\| to 0.4×10⁻¹³ per year. Evaluated locally the same terms are excluded by clustering, and either term alone changes the speed of gravitational waves. | Solar System ranging (done) |
| 2.5 | **Echoes from a binary stack of reflecting films** outside the horizon leaf (author's choices, 2026-10-10; replaces the shifted ringdown of Rev 14.7–14.8) | Prompt ringdown as in general relativity. One film per doubling of blueshift, each half as strong as the last, from a floor exactly one Planck length above the horizon up to the end of the corpus's band (28 films for GW250114). **Echo delay with no free parameter:** 697 to 699 GM/c³ at spin 0.68, depending on how the grid is anchored; for GW250114 the first echo begins 235 ± 8 ms after the ringdown begins (detector frame), with pulses 2.21 ms apart. Holes lighter than about 4×10⁻⁷ solar masses have no films today and give no echoes. A template exists (`analysis/LEAF_FILM_STACK.md` §12–13, `analysis/EVAPORATION_LOG_SPACE.md` §2). | One number, the strength y₀. With no lower bound on it, a missing echo limits it (below about 0.7 if nothing is seen at 1/8 of the mode's signal-to-noise ratio) and does not rule out the model. Sizes rest on a stand-in for the wave entering the horizon and are good to a factor of about 2. | **Searched** (`analysis/ECHO_SEARCH_GW250114.md`, contract frozen before the data were fetched): no echo, p = 0.18; y₀ < 0.54 at 90% (0.25 to 1.46 across the stand-in range). **Second search** (`analysis/ECHO_SEARCH_V2.md`): seven mergers, echoes sourced by a simulated waveform; no echo, combined p = 0.40; y₀ < 0.13 to 0.29 depending on when the source starts. The size of the wave entering the horizon is the open point; it needs the horizon-going wave from inside a simulation. |
| 2.5a | **Black holes return part of the light that falls in** (author, 2026-10-10: the films act on light) | A fraction of infalling light comes back after the same delay as the gravitational echo: 29 to 48 ms for 10 solar masses, 3.5 to 5.7 hours for Sgr A\*, 7 to 12 months for M87\*. Light and gravitational waves share one strength (author, 2026-10-10), so the fraction is 0.3% at y₀ = 0.1, 7.6% at 0.7, 12% at 1 (`analysis/LIGHT_AND_SOURCES.md`). | The one number y₀. Present horizon-scale images cannot tell a surface returning under about 30% from a black hole, so they do not limit y₀ below about 2. **Searched in Cyg X-1** (`analysis/RETURNED_LIGHT_CYGX1.md`): no delayed copy of the X-ray light; smaller than 0.72% for delays of 0.11 to 2.6 s. That limits y₀ to 0.31 at best (compact source at 5 GM/c²; corrected 2026-10-12 from 0.16, see the note); otherwise the limit is weaker. | A ripple in X-ray binary power spectra with period 1/delay; faint repeats of Sgr A\* flares; the depth of the shadow |
| 2.5b | **Echoes from a stack whose strength follows the cells** (proposal, 2026-10-11; carried by the author as a second candidate) | Film at height 2ʲ Planck lengths has strength 4⁻ʲ of the floor's, so the stack is strongest at the bottom. No free number: reflectivity 0.08 to 0.14, echo 292.6 ms after the ringdown begins for GW250114 (869.3 GM/c³), light returned 1.14% (`analysis/MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §5.4). | It replaces the author's halving rule and awaits the author's decision. Echo size still rests on the wave entering the horizon. | **Light: partly tested.** The Cyg X-1 scan covered its delay; the 0.72% limit excludes it if the X-ray source is compact and inside the capture cone and allows it if the source is spread. **Gravitational waves: searched** (`analysis/ECHO_SEARCH_V3.md`, contract frozen first): no echo in seven mergers, combined p = 0.996; the prediction is excluded for three of the four choices of the wave entering the horizon (90% limits on its amplitude scale 0.46, 0.64, 0.74, with 1 the prediction) and not for the fourth (1.30). |
| 2.6 | **Three-mode ringdown relation** (horizon Rev3 §30–33) | If shifts exist and follow the one-pole model, the 440 shift is fixed by the 220 and 330 shifts (α = 1.9288 + 0.0089i) | Any nonzero shift in the first place. Under the thin-film choice of 2.5 the ringdown poles do not shift, so the relation has nothing to act on. | Multi-mode ringdown (next-generation detectors) |

Item 2.2 was the only mechanism in the corpus that could bear on the Hubble tension. The calculation is now done (`analysis/README.md` §6): the response peaks near z = 1.1–1.5 and is nearly absent today, so fitting it lowers H₀. In its present form it does not help.

## 3. Not differences

- **Hubble constant.** H₀ is an input everywhere (68.45, then 67.78, then 67.81 km/s/Mpc), on the CMB/BAO side of the tension. "Hubble tension" appears once (Rev 15.3 §4), as a sensitivity problem. No revision claims to resolve it.
- **Dark matter.** Standard cold dark matter is carried throughout (ω_c = 0.120; Ω_c ≈ 0.26; baryon fraction 0.158). Rev 15: "IHD is not, at this stage, a theory of dark-matter microphysics", and if evidence requires a material non-baryonic component "IHD must accommodate that evidence rather than rename it". No rotation-curve, cluster or halo prediction exists.
- **CMB acoustic angle.** The baseline is 0.32% low; agreement is reached by shifting ω_b, ω_c, N_eff and z*. Rev 8.3 calls this a "target-informed consistency check". No power spectrum is computed. Pre-recombination physics is standard.
- **Twenty-object and strong-lens residuals (about 1%).** These compare IHD at H₀ = 68.45 with a reference ΛCDM at 67.8. About 97% is the parameter offset; after recalibration the residuals are 0.01–0.03%.
- **Tensor speed.** c_T = 1, as in GR. "Consistency, not discrimination."
- **Entropy logarithm −2/3.** Horizon Rev3: "topological/geometric scaffolding, not IHD evidence".
- **Roman mass-layer test (CS-ROMAN-MASS).** A classification procedure with no predicted value, sign or scale. Under the active branch (Φ = Ψ) lensing and dynamical masses agree, as in ΛCDM.

## 4. What can be done now

| Step | What it produces | Needs |
|---|---|---|
| A. Fit IHD, ΛCDM and w₀w_a to DESI BAO + CMB distance priors + supernovae | How strongly the combination that shows the evolving-dark-energy hint disfavours IHD, and whether it differs from ΛCDM at all | Public likelihoods; laptop, days |
| B. Fit the response sector (2.2) with one free amplitude and its fixed sign | An upper bound or detection of the amplitude, and a direct answer on the Hubble tension | Implementing the Rev 10.1 / 14.11 response equations; laptop, about a week |
| C. Convert published ringdown tests of GR into a bound on (R₀, τ) | First observational limit on the horizon sector | Published LIGO–Virgo–KAGRA posteriors; a Kerr version of the Rev 14.7 solver for a rigorous bound |
| D. Specify the microscopic spectrum for ε_I (2.1) | The one result that would separate IHD from ΛCDM by construction | Theory input; cannot be done by computation alone |
| E. Derive the conserved P-B1 response (2.3) | Predictions for Euclid / Roman | Theory work (gate G3) |

**Status (2026-10-10):** A, B and C are done; results are in `analysis/README.md` sections 4 to 6.

- **A, result.** The evolving-dark-energy preference applies to IHD exactly as to ΛCDM: 2.3σ to 3.8σ depending on the supernova sample. IHD and ΛCDM differ by at most 0.45 in χ².
- **B, result.** The response sector (item 2.2) was implemented, checked against Rev 14.11 to 8 digits, and fitted under a contract frozen beforehand. The data show no preference for it and limit a mode at rest at z = 3 to φ_i below 0.53–0.79 (a rise in H(z) of at most 0.5–1.1%). It lowers H₀, so it does not help the Hubble tension. Two structural points were found before any data: the linear domain caps the response at 0.2% in H(z), below current sensitivity, and under the running-scale law of Rev 14.11 no frozen early-time mode exists, so the result depends on the starting epoch.
- **C, result.** The Rev 14.7 response coefficient was reproduced independently and extended to spinning black holes. GW250114 limits the horizon reflectivity to below 0.39 for any phase, and to 0.21–0.30 for the Rev 14.7 kernel with memory times up to 4 GM/c³ (Sasaki–Nakamura convention). With spin near 0.7 a positive reflectivity shortens the ringing, the reverse of the non-spinning case.
- **Horizon definition (follow-up to C).** `analysis/HORIZON_DEFINITION.md` shows that the reflectivity of Rev 14.7 is tied to a reference depth, that a response on the leaf itself is invisible, that memory time and depth profile are equivalent from outside, and that the two parity sectors shift differently. It proposes a Kerr channel map and lists four decisions that need the author.
- **E, partial result.** `analysis/PB1_CLOSURE.md` gives a conserved closure fixed by the background under one stated assumption. It predicts no measurable departure from the smooth branch, and bounds the whole class of slip-free closures at 0.13% in μ. Gate G3 is met for this closure; the derivation from the in-in action is still open.

Steps B and A use the fitted amplitude or no new parameter, so by the corpus's own rules (Rev 14.9) they are consistency or "fitted shape" tests, not falsifiers of IHD. D and E are what would turn them into falsifiers.

## 5. Gaps noticed while reading

- *Update 24 Oct: Revisions 10.2, 12, 13 (Unified Framework), 13.3, 14.3, 15.1, 15.5 and 15.6 are now in the corpus, and 9.3 is the file labelled 9.4; see `analysis/framework/corpus_notes/K5a`–`K5d`.* Earlier text: revisions 9.3, 10.2, 12, 13.0, 13.3, 14.3 and 15.1 are cited but not in the corpus. Rev 12 holds the CMB-geometry scan behind L_log; Rev 13.3 is cited for the no-slip constraint.
- L_log uses today's CMB temperature but is held constant in time, and the √(2π) factor is unexplained (Rev 9 lists deriving the mapping as open).
- F_I(Δ) and ζ_I = 1 are carried from Rev 7 without derivation in the later documents; the threshold A_c = 1/Δ is chosen to reproduce the earlier accessible fraction.
- Three calibrations coexist (68.45 / 0.2975; 67.777941 / 0.307511; 67.8134755 / 0.307546), with some quantities not re-propagated.
- Rev 14.7 Fig. 1 prints 0.0372 where the text has 0.0371; the pole-shift table corresponds to R₀ = 0.01 although the caption says 10⁻³.
