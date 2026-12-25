# IHD-CAL: calibration series

Names follow `IHD-SSS-NNN`: IHD, a three-letter series, and a permanent number. The same number is used for a document, its scripts, figures and results. Only Revisions are named "Revision". Numbers are never reused. IHD-CAL-032 is held back for a notebook that still has to be renumbered. IHD-CAL-001 to 015 belong to the author's earlier calibration notebooks, which are not in this folder.

| ID | Document | Script | Status |
|---|---|---|---|
| IHD-CAL-016 | [Band migration and ΛCDM precision](../../framework/calibration/IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf) | `IHD-CAL-016_Background.py` | Amends the background values of Revision 17.3. First issued as "Addendum A" |
| IHD-CAL-017 | [SDSS and DESI consistency check](../../framework/calibration/IHD-CAL-017_SDSS_and_DESI_Consistency_Check.pdf) | `IHD-CAL-017_BAO.py`, `IHD-CAL-017_CMB_Prior.py` | Comparison. Frozen values kept |
| IHD-CAL-018 | [Odd-integer series](../../framework/calibration/IHD-CAL-018_Odd_Integer_Series_Registered_Prediction.pdf) | `IHD-CAL-018_Series.py` | **Registered prediction**: complete series, H₀ = 67.85 ± 0.03, Ω_m0 = 0.3066 |
| IHD-CAL-019 | [Growth and σ₈](../../framework/calibration/IHD-CAL-019_Growth_and_sigma8.pdf) | `IHD-CAL-019_Growth.py` | Calibration: σ₈ = 0.851 (+0.035, −0.032) |
| IHD-CAL-020 | [Convergence on the theory branch](../../framework/calibration/IHD-CAL-020_Convergence_on_the_Theory_Branch.pdf) | `IHD-CAL-020_Convergence.py` | Comparison: all 15 data combinations within 1.9σ of π²/4, not yet converged |
| IHD-CAL-021 | [Full Planck CMB test](../../framework/calibration/IHD-CAL-021_Full_Planck_CMB_Test.pdf) | `IHD-CAL-021_Fit.py`, `IHD-CAL-021_Convergence.py`, `IHD-CAL-021_Model.py`, `IHD-CAL-021_Likelihood.py`, `IHD-CAL-021_Expansion_History.py` | Comparison: theory branch fits Planck 2018 at Δχ² = 1.5 with one parameter fewer. CMB alone gives c = 2.390 ± 0.064. Closes the open checks of CMB-005. The Planck-only curve predicts SDSS (χ² = 12.0 for 14 values) and DESI DR2 (17.3 for 13): [figure 3](../../framework/calibration/IHD-CAL-021_fig3.png) |
| IHD-CAL-022 | [Supernova distances](../../framework/calibration/IHD-CAL-022_Supernova_Distances.pdf) | `IHD-CAL-022_Supernovae.py` | Comparison: the Planck-only curve against four supernova sets. Pantheon+ χ² = 1404.5 for 1590 values. Gaps of 1.3σ to 2.6σ, largest for the original DES analysis. ΛCDM does about as well |
| IHD-CAL-023 | [ACT DR6](../../framework/calibration/IHD-CAL-023_ACT_DR6.pdf) | `IHD-CAL-023_ACT_DR6.py` | Comparison: the Planck-only curve gives χ² = 161.9 for 135 ACT values (ΛCDM 162.6). With the floor free, ACT alone gives c = 2.23 ± 0.10, 2.4σ below π²/4; ACT + Planck gives 2.40 ± 0.06, 1.1σ below |
| IHD-CAL-024 | [Nucleosynthesis](../../framework/calibration/IHD-CAL-024_Nucleosynthesis_Helium_and_Deuterium.pdf) | `IHD-CAL-024_Nucleosynthesis.py` | Comparison: helium agrees at 1.0σ. Deuterium is off by −2.0σ or +1.5σ, depending on the nuclear rates |
| IHD-CAL-025 | [Lensing and growth](../../framework/calibration/IHD-CAL-025_Lensing_and_Growth.pdf) | `IHD-CAL-025_Lensing_Growth.py` | Comparison: Planck lensing χ² = 8.8 for 9 bands, SDSS growth 6.5 for 6 values, both DESI DR1 values within 0.4σ |
| IHD-CAL-026 | [Matter power spectrum](../../framework/calibration/IHD-CAL-026_Matter_Power_Spectrum.pdf) | `IHD-CAL-026_Matter_Power.py` | Comparison: DES Y1 (χ² = 5.6 for 5 points) and the eBOSS Lyman-α forest (10.0 for 19) follow the Planck-only curve |
| IHD-CAL-027 | [Hubble constant](../../framework/calibration/IHD-CAL-027_Hubble_Constant.pdf) | `IHD-CAL-027_Hubble_Constant.py` | **Registered prediction**: H₀ = 67.89 ± 0.03, so the nearby distance scale is off by 0.172 ± 0.024 mag. Nearby measurements now give 73.50 ± 0.81, a 6.9σ gap that ΛCDM shares. The cause has not been shown |
| IHD-CAL-028 | [Accessibility depth of supernova light](../../framework/calibration/IHD-CAL-028_Accessibility_Depth.pdf) | `IHD-CAL-028_Accessibility_Depth.py` | Comparison: a steady differential accessibility (Revisions 11 and 13) is −0.04 to −0.08 in four supernova sets. Explaining the nearby H₀ would need −3.6 ± 0.5, so it cannot be the cause if accessibility acts as the received share of light |
| IHD-CAL-029 | [Clock galaxies](../../framework/calibration/IHD-CAL-029_Clock_Galaxies.pdf) | `IHD-CAL-029_Clock_Galaxies.py` | Comparison: ages of old galaxies give H₀ = 68.1 ± 2.3, 0.1σ from IHD and 2.2σ below the nearby value. χ² = 8.4 for 32 values, the same as ΛCDM |
| IHD-CAL-030 | [Temperature history](../../framework/calibration/IHD-CAL-030_Temperature_History.pdf) | `IHD-CAL-030_Temperature_History.py` | Comparison: 46 temperatures out to z = 6.34 follow T₀(1+z), with β = 0.006 ± 0.011. ΛCDM uses the same law |
| IHD-CAL-031 | [The rate set by the floor](../../framework/calibration/IHD-CAL-031_Floor_Rate.pdf) | `IHD-CAL-031_Floor_Rate.py` | Comparison: the floor and the shape of the expansion give H₀ = 67.4 ± 0.4 (DESI DR2), with no distance ladder, sound horizon or CMB fit. The nearby value would need Ω_m = 0.41, 6.6σ from DESI. With the floor free, DESI and clock galaxies give c = 2.55 ± 0.18 |
| IHD-CAL-033 | [Where the gap can live](../../framework/calibration/IHD-CAL-033_Where_the_Gap_Can_Live.pdf) | `IHD-CAL-033_Where_the_Gap_Can_Live.py` | **Candidate**: the effects already in IHD are too small to explain the nearby H₀. A depth of 0.159 ± 0.022 in nearby light (Revision 13) would close the gap, but IHD-CAL-034 leaves it open only for the stars that set the scale. Methods that use no brightness average 69.9 ± 1.4, which does not decide it |
| IHD-CAL-034 | [Is nearby light dimmer?](../../framework/calibration/IHD-CAL-034_Is_Nearby_Light_Dimmer.pdf) | `IHD-CAL-034_Is_Nearby_Light_Dimmer.py` | **Ruled out**: a depth in all nearby light as the cause of the H₀ gap. Nearby supernovae are 0.015 ± 0.016 mag from the IHD curve, where 0.172 was expected (5.5σ). The offset appears only against Cepheid distances |
| IHD-CAL-035 | [Matched source test](../../framework/calibration/IHD-CAL-035_Matched_Source_Test.pdf) | `IHD-CAL-035_Light_Curves.py`, `IHD-CAL-035_Matched_Source_Test.py` | Comparison: calibrator supernovae match distant ones in light-curve shape, colour, and peak against summed light. The H₀ gap stays at 0.14 to 0.17 mag after matching. Delayed light and dust are ruled out as its cause in the supernovae (9.8σ in shape, 3.4σ in colour) |
| IHD-CAL-036 | [The information fraction, measured](../../framework/calibration/IHD-CAL-036_Information_Fraction.pdf) | `IHD-CAL-036_Information_Fraction.py` | Comparison: Ω_I(Δ) = κ_I F_I and its complement Ω_m + Ω_r (Revision 17.3) follow DESI DR2, SDSS and clock galaxies. The Gamma Energy Floor measures 1.016 ± 0.014 of its predicted height. Freed in four redshift ranges, it reads 1.16 ± 0.05 at 0.4 < z < 0.8, and four levels fit better by 1.9σ to 2.8σ. Plot: [does the floor hold at every epoch?](../../framework/calibration/IHD-CAL-036_fig2.png) Its numbers: [`IHD-CAL-036_floor_by_epoch.csv`](IHD-CAL-036_floor_by_epoch.csv) |
| IHD-CAL-037 | [The age of the universe](../../framework/calibration/IHD-CAL-037_Age_of_the_Universe.pdf) | `IHD-CAL-037_Age_of_the_Universe.py` | Comparison: IHD gives 13.78 billion years, within 0.8σ of the oldest star clusters. The nearby rate gives 12.73, 2.8σ to 2.9σ too young |
| IHD-CAL-038 | [The clumpiness of matter](../../framework/calibration/IHD-CAL-038_Clumpiness_Map.pdf) | `IHD-CAL-038_Clumpiness_Map.py` | Comparison: IHD expects S₈ = 0.818 ± 0.006. KiDS-Legacy and CMB lensing agree, DES Y6 is 2.2σ lower and eRASS1 clusters are 3.6σ higher |
| IHD-CAL-039 | [The master coordinate](../../framework/calibration/IHD-CAL-039_Master_Coordinate.pdf) | `IHD-CAL-039_Master_Coordinate.py` | Comparison: Δ (Revision 17.3) read directly from each measured expansion rate and the energy floor. DESI DR2, SDSS and clock galaxies follow the Planck curve (χ² = 7.3 / 6, 7.8 / 5, 1.3 / 5) |
| IHD-CAL-040 | [Geometry without a ruler](../../framework/calibration/IHD-CAL-040_Geometry_Without_a_Ruler.pdf) | `IHD-CAL-040_Geometry_Without_a_Ruler.py` | Comparison: shape alone gives today's information fraction, 0.702 ± 0.018 (DESI DR2) and 0.716 ± 0.037 (SDSS), against 0.692 from Planck. Matter alone is ruled out at 23σ and 11σ |
| IHD-CAL-041 | [One curve in every direction](../../framework/calibration/IHD-CAL-041_Every_Direction.pdf) | `IHD-CAL-041_Every_Direction.py` | Comparison: 1,303 supernovae across the sky show no preferred direction. The dipole is 0.019 mag (p = 0.51). The largest patch is 3.5σ, which 15% of simulated skies match |
| IHD-CAL-042 | [One ruler across the sky](../../framework/calibration/IHD-CAL-042_One_Ruler.pdf) | `IHD-CAL-042_One_Ruler.py` | Comparison: the sound horizon as an angle, from the oldest light to nearby galaxies. DESI DR2 is 1.0075 ± 0.0046 of the Planck curve, SDSS 0.9997 ± 0.0086, DES Y6 1.044 ± 0.021 |
| IHD-CAL-043 | [The information ledger](../../framework/calibration/IHD-CAL-043_Information_Ledger.pdf) | `IHD-CAL-043_Information_Ledger.py` | Comparison: the horizon ledger of Revision 16 for 257 black-hole mergers. They wrote 4.4 × 10⁸² bits. For GW250114 the two halves of the signal, measured apart, give 1.73 (+0.23, −0.19) times the bits after as before, 3.8σ above 1. Table: [`IHD-CAL-043_ledger.csv`](IHD-CAL-043_ledger.csv) |
| IHD-CAL-044 | [Do waves fade like light?](../../framework/calibration/IHD-CAL-044_Do_Waves_Fade_Like_Light.pdf) | `IHD-CAL-044_Do_Waves_Fade_Like_Light.py` | Comparison: Revision 16 (D16-14) has no friction on gravitational waves. On the IHD curve, 302 mergers give a distance ratio of 0.99 (+0.14, −0.10) at z = 0.5, where 1 is predicted. General relativity predicts the same |
| IHD-CAL-045 | [How a new black hole rings](../../framework/calibration/IHD-CAL-045_How_Black_Holes_Ring.pdf) | `IHD-CAL-045_How_Black_Holes_Ring.py` | Comparison: Revision 16 (D16-10) predicts no shift. In 31 mergers the frequency is off by +1.3 ± 1.0%. The damping time runs +7.0 ± 3.6% long (2.1σ), down from +17 ± 7% one catalogue earlier. GW250114 alone shows no excess |
| IHD-CAL-046 | [Hearing space stretch](../../framework/calibration/IHD-CAL-046_Hearing_Space_Stretch.pdf) | `IHD-CAL-046_Hearing_Space_Stretch.py` | Comparison: 55 mergers of light black holes sound heavier from farther away, by 1.02 ± 0.25 of the stretch the IHD curve predicts. All masses together give H = 84 (+15, −14) at z = 0.31, where the curve gives 80 |
| IHD-CAL-047 | [Supernovae as clocks](../../framework/calibration/IHD-CAL-047_Supernova_Clocks.pdf) | `IHD-CAL-047_Supernova_Clocks.py` | Comparison: 1,500 supernovae run slow by (1 + z) to the power 1.10 ± 0.02, and 1.01 ± 0.01 once each supernova's own pace is removed. Stretching space gives 1. Gravitational-wave mergers lie on the same line |
| IHD-CAL-048 | [Weighing ordinary matter](../../framework/calibration/IHD-CAL-048_Weighing_Ordinary_Matter.pdf) | `IHD-CAL-048_Weighing_Ordinary_Matter.py` | Comparison: 94 fast radio bursts find 107% (+12, −13) of the ordinary matter that Planck counts on the IHD curve |
| IHD-CAL-049 | [Clusters and the information fraction](../../framework/calibration/IHD-CAL-049_Clusters_and_the_Fraction.pdf) | `IHD-CAL-049_Clusters_and_the_Fraction.py` | Comparison: the hot gas of 44 galaxy clusters gives an information fraction today of 0.80 (+0.04, −0.05), 2.3σ above the IHD value of 0.692. A universe without it is ruled out at 7.0σ |
| IHD-CAL-050 | [Pulsars and the hum of space](../../framework/calibration/IHD-CAL-050_Pulsars_and_the_Hum.pdf) | `IHD-CAL-050_Pulsars_and_the_Hum.py` | Comparison: NANOGrav's 67 pulsars follow the angle curve of Revision 16 and general relativity, χ² = 5.4 for 7 angles. Chance alone gives so strong a signal in 19 of 400,000 trials |
| IHD-CAL-051 | [Distances without brightness](../../framework/calibration/IHD-CAL-051_Distances_Without_Brightness.pdf) | `IHD-CAL-051_Distances_Without_Brightness.py` | Comparison: six water masers, GW170817 and eight lensed quasars, object by object. Together 0.93 ± 0.03 of the IHD distance, 2.4σ from IHD and 0.2σ from the nearby rate |
| IHD-CAL-052 | [Voids and the information fraction](../../framework/calibration/IHD-CAL-052_Voids_and_the_Fraction.pdf) | `IHD-CAL-052_Voids_and_the_Fraction.py` | Comparison: the shape of voids gives an information fraction today of 0.63 ± 0.03, hydrogen clouds 0.67 ± 0.02, against 0.692 from Planck. χ² = 6.1 for 6 groups of voids |
| IHD-CAL-053 | [One horizon law](../../framework/calibration/IHD-CAL-053_One_Horizon_Law.pdf) | `IHD-CAL-053_One_Horizon_Law.py` | Comparison: the horizon law of Revision 16 from 12 to 6 billion solar masses. Size over expected size: 0.984 ± 0.013 (GW250114), 0.92 ± 0.09 (Sgr A*), 0.99 ± 0.17 (M87*, mass from stars) |
| IHD-CAL-054 | [What Euclid should see](../../framework/calibration/IHD-CAL-054_What_Euclid_Should_See.pdf) | `IHD-CAL-054_What_Euclid_Should_See.py` | Prediction, written on 25 December 2026: twelve numbers for Euclid between redshift 0.9 and 1.8, with the errors expected from the first release and the full survey |
| IHD-CAL-055 | [The whole ladder](../../framework/calibration/IHD-CAL-055_The_Whole_Ladder.pdf) | `IHD-CAL-055_The_Whole_Ladder.py` | Comparison: geometry, Cepheids and supernovae on one plot with the IHD curve. The first two rungs hold together, the third is off by 0.160 ± 0.030 mag |
| IHD-CAL-056 | [One Cepheid law](../../framework/calibration/IHD-CAL-056_One_Cepheid_Law.pdf) | `IHD-CAL-056_One_Cepheid_Law.py` | Comparison: 3,130 Cepheids in 41 galaxies follow one slope, −3.30 ± 0.01. Far galaxies lean shallower at 2.6σ, and allowing for it widens the gap |
| IHD-CAL-057 | [Can any choice close the gap?](../../framework/calibration/IHD-CAL-057_Can_Any_Choice_Close_It.pdf) | `IHD-CAL-057_Can_Any_Choice_Close_It.py` | Comparison: 36 of 42 supernovae are fainter than the IHD curve needs. Ten other ways to build the ladder leave a gap of 0.09 to 0.24 mag |
| IHD-CAL-058 | [Same galaxies, other stars](../../framework/calibration/IHD-CAL-058_Same_Galaxies_Other_Stars.pdf) | `IHD-CAL-058_Same_Galaxies_Other_Stars.py` | Comparison: red giants, JAGB stars and Miras in the same galaxies differ from Hubble Cepheids by 0.005 ± 0.047 mag, where the gap needs 0.159 |

## Posters

Print files, 24 × 36 in: [the oldest light](../../figures/posters/IHD-CAL-021_Poster_1_Oldest_Light.pdf), [galaxies](../../figures/posters/IHD-CAL-021_Poster_2_Galaxies.pdf), [polarized light](../../figures/posters/IHD-CAL-021_Poster_3_Polarized_Light.pdf), [supernovae](../../figures/posters/IHD-CAL-022_Poster_Supernovae.pdf), [the first three minutes](../../figures/posters/IHD-CAL-024_Poster_First_Three_Minutes.pdf), [lensing and growth](../../figures/posters/IHD-CAL-025_Poster_Matter_Bends_Light.pdf), [a second telescope](../../figures/posters/IHD-CAL-023_Poster_Second_Telescope.pdf), [every scale](../../figures/posters/IHD-CAL-026_Poster_Every_Scale.pdf), [why the probes differ](../../figures/posters/IHD-CAL-027_Poster_Why_Probes_Differ.pdf), [supernova light](../../figures/posters/IHD-CAL-028_Poster_Light_Lost.pdf), [clock galaxies](../../figures/posters/IHD-CAL-029_Poster_Clock_Galaxies.pdf), [the temperature history](../../figures/posters/IHD-CAL-030_Poster_Hotter_Universe.pdf), [the floor sets the rate](../../figures/posters/IHD-CAL-031_Poster_Floor_Rate.pdf), [does the gap follow the light](../../figures/posters/IHD-CAL-033_Poster_Follow_the_Light.pdf), [is nearby light dimmer](../../figures/posters/IHD-CAL-034_Poster_Nearby_Light.pdf), [supernovae near and far](../../figures/posters/IHD-CAL-035_Poster_Fade_Alike.pdf), [the information fraction](../../figures/posters/IHD-CAL-036_Poster_Information_Fraction.pdf), [the oldest stars](../../figures/posters/IHD-CAL-037_Poster_Oldest_Stars.pdf), [how clumpy is matter](../../figures/posters/IHD-CAL-038_Poster_Clumpiness.pdf), [one coordinate](../../figures/posters/IHD-CAL-039_Poster_One_Coordinate.pdf), [shape alone](../../figures/posters/IHD-CAL-040_Poster_Shape_Alone.pdf), [every direction](../../figures/posters/IHD-CAL-041_Poster_Every_Direction.pdf), [one ruler](../../figures/posters/IHD-CAL-042_Poster_One_Ruler.pdf), [the information ledger](../../figures/posters/IHD-CAL-043_Poster_Information_Ledger.pdf), [waves fade like light](../../figures/posters/IHD-CAL-044_Poster_Waves_Fade.pdf), [black holes ring](../../figures/posters/IHD-CAL-045_Poster_Black_Holes_Ring.pdf), [hearing space stretch](../../figures/posters/IHD-CAL-046_Poster_Space_Stretch.pdf), [slow motion](../../figures/posters/IHD-CAL-047_Poster_Slow_Motion.pdf), [hidden matter](../../figures/posters/IHD-CAL-048_Poster_Hidden_Matter.pdf), [galaxy clusters](../../figures/posters/IHD-CAL-049_Poster_Clusters.pdf), [pulsars](../../figures/posters/IHD-CAL-050_Poster_Hum_of_Space.pdf), [distances without brightness](../../figures/posters/IHD-CAL-051_Poster_No_Brightness.pdf), [empty space](../../figures/posters/IHD-CAL-052_Poster_Empty_Space.pdf), [one horizon law](../../figures/posters/IHD-CAL-053_Poster_Horizon_Law.pdf), [what Euclid should see](../../figures/posters/IHD-CAL-054_Poster_Euclid.pdf), [the whole ladder](../../figures/posters/IHD-CAL-055_Poster_Whole_Ladder.pdf), [the Cepheid law](../../figures/posters/IHD-CAL-056_Poster_Cepheid_Law.pdf), [can any choice close the gap](../../figures/posters/IHD-CAL-057_Poster_Any_Choice.pdf), [other stars](../../figures/posters/IHD-CAL-058_Poster_Other_Stars.pdf).

## Frozen background

`L = 73.028468`, `alpha_I = 0.7058279389`, `H_0 = 67.777941`, `Omega_r0 = 9e-5`, which give `Omega_m0 = 0.307680442`.

## Branches

| Branch | Floor | Set by |
|---|---|---|
| Theory | `eps_I = (pi^2/4) L^2 u_gamma = 5.4935e-10 J/m^3` | IHD: the complete odd-integer series (IHD-CAL-018) |
| Frozen | `eps_I = 5.474e-10 J/m^3` | D17.3A-6 |
| Series approximation | `c_N = 2 sum_{n<N} 1/(2n+1)^2` | A stated number of terms, `N` |

## Decisions

| ID | Decision (author, 25 December 2026) |
|---|---|
| D17.3A-1 to 5 | See IHD-CAL-016, section A8 |
| D17.3A-6 | Keep the frozen `alpha_I` and `H_0`. DESI DR2 is for comparison and a consistency check |
| D17.3A-7 | The complete odd-integer series is the IHD theory branch and a registered prediction, kept separate from the frozen branch. Partial sums are a separate approximation. Surveys are comparison data for IHD and ΛCDM. The number of terms is part of the registration. The series is a working approximation and needs no derivation for that use |

## Running the scripts

The scripts need `numpy`, `scipy` and, for the CMB, series and growth fits, `camb`. They read [CobayaSampler/bao_data](https://github.com/CobayaSampler/bao_data) at commit `bb0c1c9`:

```bash
git clone https://github.com/CobayaSampler/bao_data
export BAO_DATA=$PWD/bao_data
python IHD-CAL-017_BAO.py
```

`IHD-CAL-018_Series.py` and `IHD-CAL-022_Supernovae.py` also need the supernova files, fetched by `data/fetch_sn.sh` in [`../revision-analysis/desi`](../revision-analysis/desi/), where `de_fit.py` is kept.

IHD-CAL-021 also needs `cobaya` and the Planck 2018 likelihood data. Run it in the folder that holds the four scripts and `IHD-CAL-017_BAO.py`, with `bao_data` in `.cache/`:

```bash
cobaya-install planck_2018_lowl.TT planck_2018_lowl.EE planck_2018_highl_plik.TTTEEE_lite_native planck_2018_lensing.native -p .cache/packages
python IHD-CAL-021_Convergence.py
python IHD-CAL-021_Fit.py train && python IHD-CAL-021_Fit.py fit 30000 && python IHD-CAL-021_Fit.py check
python IHD-CAL-021_Expansion_History.py
```

IHD-CAL-022, 024, 025, 028, 029, 031, 033 to 042, 044, 046, 048, 049, 051, 052, 054 and 055 read `IHD-CAL-021_results.json` and run in the same folder. IHD-CAL-024 needs only `camb`. IHD-CAL-025 also needs the Planck lensing data.

IHD-CAL-023 reads ACT DR6 from [candl_data](https://github.com/Lbalkenhol/candl_data) and IHD-CAL-026 reads [mpk_compilation](https://github.com/marius311/mpk_compilation):

```bash
git clone https://github.com/Lbalkenhol/candl_data && export CANDL_DATA=$PWD/candl_data/candl_data
git clone https://github.com/marius311/mpk_compilation && export MPK=$PWD/mpk_compilation
python IHD-CAL-023_ACT_DR6.py && python IHD-CAL-026_Matter_Power.py
```

IHD-CAL-029 reads one covariance file from [SimpleMC](https://github.com/ja-vazquez/SimpleMC). Run it before IHD-CAL-027, and run IHD-CAL-027 before IHD-CAL-028 and IHD-CAL-031, which also need the supernova files. IHD-CAL-030 needs no other files:

```bash
git clone https://github.com/ja-vazquez/SimpleMC && export CC_COV=$PWD/SimpleMC/simplemc/data/cov_cc_MM_BC03.txt
python IHD-CAL-029_Clock_Galaxies.py && python IHD-CAL-027_Hubble_Constant.py
python IHD-CAL-028_Accessibility_Depth.py && python IHD-CAL-030_Temperature_History.py
python IHD-CAL-031_Floor_Rate.py && python IHD-CAL-033_Where_the_Gap_Can_Live.py
export PANTHEON=$PWD/SimpleMC/simplemc/data && python IHD-CAL-034_Is_Nearby_Light_Dimmer.py
```

IHD-CAL-035 also needs `sncosmo` and the [Pantheon+ release](https://github.com/PantheonPlusSH0ES/DataRelease) (commit `82af144`) for its light curves, filters and SALT2 model. IHD-CAL-036 also reads `de_results.json`, which `run_de_fit.py` writes; copy it into the same folder:

```bash
git clone https://github.com/PantheonPlusSH0ES/DataRelease && export PANTHEON_RELEASE="$PWD/DataRelease/Pantheon+_Data"
python IHD-CAL-035_Light_Curves.py && python IHD-CAL-035_Matched_Source_Test.py
python IHD-CAL-036_Information_Fraction.py && python IHD-CAL-037_Age_of_the_Universe.py && python IHD-CAL-038_Clumpiness_Map.py
python IHD-CAL-039_Master_Coordinate.py && python IHD-CAL-040_Geometry_Without_a_Ruler.py && python IHD-CAL-041_Every_Direction.py && python IHD-CAL-042_One_Ruler.py
```

IHD-CAL-043 to 046 also need `h5py` and `pandas`, and read LIGO, Virgo and KAGRA open data from Zenodo (about 1.3 GB). Run 043 before 046:

```bash
mkdir -p gw/cosmo gw/disc gw/tgr && export GW_DATA=$PWD/gw && Z=https://zenodo.org/api/records
curl -L -o gw/gwtc41_pesum.hdf5 $Z/20275769/files/IGWN-GWTC4p1-18965dda8_5-PESummaryTable.hdf5/content
curl -L -o gw/gwtc5_pesum.hdf5 $Z/20348005/files/IGWN-GWTC5p0-29ebe06b7_25-PESummaryTable.hdf5/content
curl -L -o gw/gwtc6_pesum.hdf5 $Z/24406113/files/IGWN-GWTC6p0-31a88669f_20-PESummaryTable.hdf5/content
curl -L -o gw/event_stats_gwtc6.csv $Z/24369472/files/event_stats_gwtc6.csv/content
curl -L $Z/24369472/files/results.tar.gz/content | tar xz -C gw/cosmo
curl -L $Z/16877102/files/GW250114_data_release.tar.gz/content | tar xz -C gw/disc
curl -L $Z/21454847/files/pSEOB.tar.gz/content | tar xz -C gw/tgr
python IHD-CAL-043_Information_Ledger.py && python IHD-CAL-044_Do_Waves_Fade_Like_Light.py
python IHD-CAL-045_How_Black_Holes_Ring.py && python IHD-CAL-046_Hearing_Space_Stretch.py
```

IHD-CAL-047 also needs `sncosmo` and `astropy`, the files of IHD-CAL-035 and the results of IHD-CAL-046. IHD-CAL-047 to 050 read four public repositories:

```
git clone https://github.com/des-science/DES-SN5YR
git clone https://github.com/FRBs/FRB && git -C FRB checkout 95501a2
git clone https://github.com/abmantz/fgas-cosmo && git -C fgas-cosmo checkout 759723f
git clone https://github.com/nanograv/15yr_stochastic_analysis && git -C 15yr_stochastic_analysis checkout 48abe0c
export DES5=DES-SN5YR FRB_DATA=FRB/frb/data FGAS=fgas-cosmo/data NG15=15yr_stochastic_analysis
python IHD-CAL-047_Supernova_Clocks.py && python IHD-CAL-048_Weighing_Ordinary_Matter.py
python IHD-CAL-049_Clusters_and_the_Fraction.py && python IHD-CAL-050_Pulsars_and_the_Hum.py
```

IHD-CAL-051 reads the public release of TDCOSMO (about 700 MB). IHD-CAL-052 to 054 need only results of earlier documents: 040 and 049 for 052, 043 and 045 for 053, 025 and 036 for 054.

```
git clone --depth 1 https://github.com/TDCOSMO/TDCOSMO2025_public
export TDCOSMO=TDCOSMO2025_public
python IHD-CAL-051_Distances_Without_Brightness.py && python IHD-CAL-052_Voids_and_the_Fraction.py
python IHD-CAL-053_One_Horizon_Law.py && python IHD-CAL-054_What_Euclid_Should_See.py
```

IHD-CAL-055 to 057 read the SH0ES 2022 ladder in the text copy of Högås and Mörtsell. IHD-CAL-058 reads the table of host distances in the Pantheon+SH0ES release, and the result of 055. Run 055 first:

```
git clone --depth 1 https://github.com/marcushogas/Cepheid-Distance-Ladder-Data
git clone --depth 1 https://github.com/PantheonPlusSH0ES/DataRelease
export LADDER=$PWD/Cepheid-Distance-Ladder-Data/SH0ES2022 HOSTS=$PWD/DataRelease/SH0ES_Data
python IHD-CAL-055_The_Whole_Ladder.py && python IHD-CAL-056_One_Cepheid_Law.py
python IHD-CAL-057_Can_Any_Choice_Close_It.py && python IHD-CAL-058_Same_Galaxies_Other_Stars.py
```
