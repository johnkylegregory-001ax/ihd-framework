# IHD-CAL: calibration series

Names follow `IHD-SSS-NNN`: IHD, a three-letter series, and a permanent number. The same number is used for a document, its scripts, figures and results. Only Revisions are named "Revision". Numbers are never reused. IHD-CAL-032 is held back for a notebook that still has to be renumbered. IHD-CAL-001 to 015 belong to the author's earlier calibration notebooks, which are not in this folder.

| ID | Document | Script | Status |
|---|---|---|---|
| IHD-CAL-016 | [Band migration and ΛCDM precision](IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf) | [`IHD-CAL-016_Background.py`](../../notebooks/calibration/IHD-CAL-016_Background.py) | Amends the background values of Revision 17.3. First issued as "Addendum A" |
| IHD-CAL-017 | [SDSS and DESI consistency check](IHD-CAL-017_SDSS_and_DESI_Consistency_Check.pdf) | [`IHD-CAL-017_BAO.py`](../../notebooks/calibration/IHD-CAL-017_BAO.py), [`IHD-CAL-017_CMB_Prior.py`](../../notebooks/calibration/IHD-CAL-017_CMB_Prior.py) | Comparison. Frozen values kept |
| IHD-CAL-018 | [Odd-integer series](IHD-CAL-018_Odd_Integer_Series_Registered_Prediction.pdf) | [`IHD-CAL-018_Series.py`](../../notebooks/calibration/IHD-CAL-018_Series.py) | **Registered prediction**: complete series, H₀ = 67.85 ± 0.03, Ω_m0 = 0.3066 |
| IHD-CAL-019 | [Growth and σ₈](IHD-CAL-019_Growth_and_sigma8.pdf) | [`IHD-CAL-019_Growth.py`](../../notebooks/calibration/IHD-CAL-019_Growth.py) | Calibration: σ₈ = 0.851 (+0.035, −0.032) |
| IHD-CAL-020 | [Convergence on the theory branch](IHD-CAL-020_Convergence_on_the_Theory_Branch.pdf) | [`IHD-CAL-020_Convergence.py`](../../notebooks/calibration/IHD-CAL-020_Convergence.py) | Comparison: all 15 data combinations within 1.9σ of π²/4, not yet converged |
| IHD-CAL-021 | [Full Planck CMB test](IHD-CAL-021_Full_Planck_CMB_Test.pdf) | [`IHD-CAL-021_Fit.py`](../../notebooks/calibration/IHD-CAL-021_Fit.py), [`IHD-CAL-021_Convergence.py`](../../notebooks/calibration/IHD-CAL-021_Convergence.py), [`IHD-CAL-021_Model.py`](../../notebooks/calibration/IHD-CAL-021_Model.py), [`IHD-CAL-021_Likelihood.py`](../../notebooks/calibration/IHD-CAL-021_Likelihood.py), [`IHD-CAL-021_Expansion_History.py`](../../notebooks/calibration/IHD-CAL-021_Expansion_History.py) | Comparison: theory branch fits Planck 2018 at Δχ² = 1.5 with one parameter fewer. CMB alone gives c = 2.390 ± 0.064. Closes the open checks of CMB-005. The Planck-only curve predicts SDSS (χ² = 12.0 for 14 values) and DESI DR2 (17.3 for 13): [figure 3](IHD-CAL-021_fig3.png) |
| IHD-CAL-022 | [Supernova distances](IHD-CAL-022_Supernova_Distances.pdf) | [`IHD-CAL-022_Supernovae.py`](../../notebooks/calibration/IHD-CAL-022_Supernovae.py) | Comparison: the Planck-only curve against four supernova sets. Pantheon+ χ² = 1404.5 for 1590 values. Gaps of 1.3σ to 2.6σ, largest for the original DES analysis. ΛCDM does about as well |
| IHD-CAL-023 | [ACT DR6](IHD-CAL-023_ACT_DR6.pdf) | [`IHD-CAL-023_ACT_DR6.py`](../../notebooks/calibration/IHD-CAL-023_ACT_DR6.py) | Comparison: the Planck-only curve gives χ² = 161.9 for 135 ACT values (ΛCDM 162.6). With the floor free, ACT alone gives c = 2.23 ± 0.10, 2.4σ below π²/4; ACT + Planck gives 2.40 ± 0.06, 1.1σ below |
| IHD-CAL-024 | [Nucleosynthesis](IHD-CAL-024_Nucleosynthesis_Helium_and_Deuterium.pdf) | [`IHD-CAL-024_Nucleosynthesis.py`](../../notebooks/calibration/IHD-CAL-024_Nucleosynthesis.py) | Comparison: helium agrees at 1.0σ. Deuterium is off by −2.0σ or +1.5σ, depending on the nuclear rates |
| IHD-CAL-025 | [Lensing and growth](IHD-CAL-025_Lensing_and_Growth.pdf) | [`IHD-CAL-025_Lensing_Growth.py`](../../notebooks/calibration/IHD-CAL-025_Lensing_Growth.py) | Comparison: Planck lensing χ² = 8.8 for 9 bands, SDSS growth 6.5 for 6 values, both DESI DR1 values within 0.4σ |
| IHD-CAL-026 | [Matter power spectrum](IHD-CAL-026_Matter_Power_Spectrum.pdf) | [`IHD-CAL-026_Matter_Power.py`](../../notebooks/calibration/IHD-CAL-026_Matter_Power.py) | Comparison: DES Y1 (χ² = 5.6 for 5 points) and the eBOSS Lyman-α forest (10.0 for 19) follow the Planck-only curve |
| IHD-CAL-027 | [Hubble constant](IHD-CAL-027_Hubble_Constant.pdf) | [`IHD-CAL-027_Hubble_Constant.py`](../../notebooks/calibration/IHD-CAL-027_Hubble_Constant.py) | **Registered prediction**: H₀ = 67.89 ± 0.03, so the nearby distance scale is off by 0.172 ± 0.024 mag. Nearby measurements now give 73.50 ± 0.81, a 6.9σ gap that ΛCDM shares. The cause has not been shown |
| IHD-CAL-028 | [Accessibility depth of supernova light](IHD-CAL-028_Accessibility_Depth.pdf) | [`IHD-CAL-028_Accessibility_Depth.py`](../../notebooks/calibration/IHD-CAL-028_Accessibility_Depth.py) | Comparison: a steady differential accessibility (Revisions 11 and 13) is −0.04 to −0.08 in four supernova sets. Explaining the nearby H₀ would need −3.6 ± 0.5, so it cannot be the cause if accessibility acts as the received share of light |
| IHD-CAL-029 | [Clock galaxies](IHD-CAL-029_Clock_Galaxies.pdf) | [`IHD-CAL-029_Clock_Galaxies.py`](../../notebooks/calibration/IHD-CAL-029_Clock_Galaxies.py) | Comparison: ages of old galaxies give H₀ = 68.1 ± 2.3, 0.1σ from IHD and 2.2σ below the nearby value. χ² = 8.4 for 32 values, the same as ΛCDM |
| IHD-CAL-030 | [Temperature history](IHD-CAL-030_Temperature_History.pdf) | [`IHD-CAL-030_Temperature_History.py`](../../notebooks/calibration/IHD-CAL-030_Temperature_History.py) | Comparison: 46 temperatures out to z = 6.34 follow T₀(1+z), with β = 0.006 ± 0.011. ΛCDM uses the same law |
| IHD-CAL-031 | [The rate set by the floor](IHD-CAL-031_Floor_Rate.pdf) | [`IHD-CAL-031_Floor_Rate.py`](../../notebooks/calibration/IHD-CAL-031_Floor_Rate.py) | Comparison: the floor and the shape of the expansion give H₀ = 67.4 ± 0.4 (DESI DR2), with no distance ladder, sound horizon or CMB fit. The nearby value would need Ω_m = 0.41, 6.6σ from DESI. With the floor free, DESI and clock galaxies give c = 2.55 ± 0.18 |
| IHD-CAL-033 | [Where the gap can live](IHD-CAL-033_Where_the_Gap_Can_Live.pdf) | [`IHD-CAL-033_Where_the_Gap_Can_Live.py`](../../notebooks/calibration/IHD-CAL-033_Where_the_Gap_Can_Live.py) | **Candidate**: the effects already in IHD are too small to explain the nearby H₀. A depth of 0.159 ± 0.022 in nearby light (Revision 13) would close the gap, but IHD-CAL-034 leaves it open only for the stars that set the scale. Methods that use no brightness average 69.9 ± 1.4, which does not decide it |
| IHD-CAL-034 | [Is nearby light dimmer?](IHD-CAL-034_Is_Nearby_Light_Dimmer.pdf) | [`IHD-CAL-034_Is_Nearby_Light_Dimmer.py`](../../notebooks/calibration/IHD-CAL-034_Is_Nearby_Light_Dimmer.py) | **Ruled out**: a depth in all nearby light as the cause of the H₀ gap. Nearby supernovae are 0.015 ± 0.016 mag from the IHD curve, where 0.172 was expected (5.5σ). The offset appears only against Cepheid distances |

## Posters

Print files, 24 × 36 in: [the oldest light](../../figures/posters/IHD-CAL-021_Poster_1_Oldest_Light.pdf), [galaxies](../../figures/posters/IHD-CAL-021_Poster_2_Galaxies.pdf), [polarized light](../../figures/posters/IHD-CAL-021_Poster_3_Polarized_Light.pdf), [supernovae](../../figures/posters/IHD-CAL-022_Poster_Supernovae.pdf), [the first three minutes](../../figures/posters/IHD-CAL-024_Poster_First_Three_Minutes.pdf), [lensing and growth](../../figures/posters/IHD-CAL-025_Poster_Matter_Bends_Light.pdf), [a second telescope](../../figures/posters/IHD-CAL-023_Poster_Second_Telescope.pdf), [every scale](../../figures/posters/IHD-CAL-026_Poster_Every_Scale.pdf), [why the probes differ](../../figures/posters/IHD-CAL-027_Poster_Why_Probes_Differ.pdf), [supernova light](../../figures/posters/IHD-CAL-028_Poster_Light_Lost.pdf), [clock galaxies](../../figures/posters/IHD-CAL-029_Poster_Clock_Galaxies.pdf), [the temperature history](../../figures/posters/IHD-CAL-030_Poster_Hotter_Universe.pdf), [the floor sets the rate](../../figures/posters/IHD-CAL-031_Poster_Floor_Rate.pdf), [does the gap follow the light](../../figures/posters/IHD-CAL-033_Poster_Follow_the_Light.pdf), [is nearby light dimmer](../../figures/posters/IHD-CAL-034_Poster_Nearby_Light.pdf).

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
