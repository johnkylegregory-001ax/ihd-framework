# Information Horizon Dynamics (IHD)

Research framework by John Kyle Gregory. Independent checks, corrections and new ideas are welcome.

> **New to IHD or interested in collaborating?** Start with [**An Introduction to IHD for Researchers**](docs/INTRODUCTION_TO_IHD_FOR_RESEARCHERS.md) (mathematical core, internal theorems, retired claims, and open scientific gates), the [**Collaboration & Database Guide**](docs/COLLABORATION_AND_DATABASE_GUIDE.md), and [**Contributing**](CONTRIBUTING.md).

| I want to | Go to |
|---|---|
| Compute with IHD myself | [`ihd-cosmo`](https://github.com/johnkylegregory-001ax/ihd-cosmo): Python package, command line and local workbench. Fits DESI DR2 or your own data next to ΛCDM |
| See how it compares with surveys | [Calibration series](framework/calibration/README.md) |
| Read about galaxy rotation | [The Vera Rubin Problem](framework/vera-rubin/README.md): working papers, in progress |
| Browse the research literature | [Daily literature notes](docs/literature/README.md): original summaries and source references |
| Pick an open question | [Priority open gates](docs/INTRODUCTION_TO_IHD_FOR_RESEARCHERS.md#4-priority-open-scientific-gates) |
| Fetch one sector or start a study | [`tools/ihd_fetch.py`](tools/ihd_fetch.py) (`--list`) and [`tools/new_study.py`](tools/new_study.py) (`--verify`) |
| Onboard an AI research assistant | [`llms.txt`](llms.txt) and curated [`repomix.config.json`](repomix.config.json) (`npx repomix`) |
| Open a ready-to-run cloud workspace | [Launch GitHub Codespaces](https://codespaces.new/johnkylegregory-001ax/ihd-framework) ([`.devcontainer`](.devcontainer/devcontainer.json)) |
| Report a replication or an error | [Open an issue](https://github.com/johnkylegregory-001ax/ihd-framework/issues/new/choose) |

### Reproduce the public Python background benchmarks

The toolkit's package manifest describes its Rev. 16.1/16.3 background engine; the included core suite checks ten named calibration and analytic benchmarks using bundled fixtures. Run in a clean Python 3.12+ environment (activation below is for Linux/macOS):

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install "ihd-cosmo @ git+https://github.com/johnkylegregory-001ax/ihd-cosmo.git@ff0bcacca25feabfe4dbfcc26ad0e0f4935b9fb8"
ihd-cosmo verify --suite core --out runs/verify-core
```

A clean installation of this exact package commit on December 28, 2026 passed **10/10 core checks** (Python 3.12.16, NumPy 2.6.0, SciPy 1.18.1). The resulting [verification report](docs/verification/2026-12-28-core/verification_report.json), [report SHA-256](docs/verification/2026-12-28-core/SHA256SUMS.txt) and [installed package versions](docs/verification/2026-12-28-core/environment.txt) record that run. This source pin does not pin all dependencies; compare the measured values, tolerances, input hashes and environment in your own report. Your `runs/verify-core/` directory contains a shareable JSON report and checksum.

This is a bounded replication of the named Python benchmarks and fixtures, including the bundled BAO benchmark and analytic controls. It is **not** a full fit to every survey, a rerun of the moved notebooks or Mathematica/Wolfram companions, validation of the complete Rev. 17.3 framework, or evidence that IHD is preferred to ΛCDM. See [Known issues](KNOWN_ISSUES.md) for archive-specific limits.

This repository is in four parts:

| Part | What it holds |
|---|---|
| [`framework/`](framework/README.md) | The framework itself: every revision, as issued, with companion documents |
| [`notebooks/`](notebooks/README.md) | The calculations: Python, Wolfram and R notebooks with their code |
| [`figures/`](figures/README.md) | Plots and figures, in galleries by topic |
| [`animations/`](animations/README.md) | Films and stills. Start with the [reel](animations/reel/ihd_reel.mp4) |

## New in pictures

<!-- feed -->
<p>
<a href="figures/posters/feed/2027-01/IHD-OBS-0041_Braked_Then_Sped_Up.png"><img src="figures/posters/feed/2027-01/IHD-OBS-0041_Braked_Then_Sped_Up.png" width="270" alt="Speed of expansion against time. A blue curve falls from the left to a lowest point 6.2 billion years ago and a gold curve climbs from there to today; six white points lie along the falling part and just past the turn."></a>
<a href="figures/posters/feed/2027-01/IHD-OBS-0040_Take_Turns.png"><img src="figures/posters/feed/2027-01/IHD-OBS-0040_Take_Turns.png" width="270" alt="Two wavy lines against the size of spots on the sky, each about its own trend. Where the gold line for temperature peaks, the blue line for polarization dips, and the other way round."></a>
<a href="figures/posters/feed/2027-01/IHD-OBS-0042_Two_Heaps.png"><img src="figures/posters/feed/2027-01/IHD-OBS-0042_Two_Heaps.png" width="270" alt="514 dots stacked by mass from 5 to 128 Suns. One heap stands between 7 and 14 Suns, a larger one between 25 and 45, with a dip near 15."></a>
</p>

<!-- /feed -->

[More cards, new every day](figures/posters/README.md)

[![Two black holes merging, from the IHD films](animations/merger/merger_poster.png)](animations/README.md)

The latest revision is [17.3](framework/cosmology/rev17/IHD_Revision_17.3.pdf). Read it with [IHD-CAL-016](framework/calibration/IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf), which updates its background values and gives the comparison with ΛCDM. The [calibration series](framework/calibration/README.md) then compares that background with SDSS, DESI and growth data, and holds the registered prediction of the theory branch.

[![Expansion history fixed by Planck alone, with SDSS and DESI on the IHD curve](figures/calibration/IHD-CAL-021_fig3.png)](framework/calibration/README.md)

*The orange curve is fitted to Planck 2018 alone, with the energy floor held at π²/4, then carried forward to the SDSS and DESI measurements. The value π²/4 is a working approximation, chosen after earlier Planck and DESI results were known. ΛCDM also fits these data: Planck alone leaves it the shaded range, and adding the galaxies narrows that range. Details are in [IHD-CAL-021](framework/calibration/IHD-CAL-021_Full_Planck_CMB_Test.pdf).*

The same curve is compared with supernovae, helium and deuterium, lensing, ACT DR6 and the matter power spectrum in the [posters](figures/posters/PRINT.md) and the [calibration series](framework/calibration/README.md). One gap stands out: distances measured nearby give a faster expansion today than IHD, by 6.9σ, and ΛCDM shows the same gap. IHD makes a registered prediction for nearby distances, that their scale is off by 0.172 ± 0.024 mag ([IHD-CAL-027](framework/calibration/IHD-CAL-027_Hubble_Constant.pdf)). This has not been shown. The energy floor gives a close value without Planck: held at π²/4 and combined with the shape of the expansion from DESI DR2, it gives H₀ = 67.4 ± 0.4 ([IHD-CAL-031](framework/calibration/IHD-CAL-031_Floor_Rate.pdf)).

[![Rotation curves of 153 galaxies, each with the speed its stars and gas allow](figures/galaxy-rotation/IHD-VRP-001_fig7.png)](figures/galaxy-rotation/README.md)

*The [Vera Rubin Problem](figures/galaxy-rotation/README.md): 153 galaxies, each turning faster at its edge (orange) than its stars and gas allow (blue). IHD keeps Newton's gravity in galaxies, so it needs unseen matter there too. The study is in progress.*

Only Revisions are named "Revision". Other numbered documents and notebooks are named `IHD-SSS-NNN`: a three-letter series and a permanent number.

The documents are theory-development work. Revisions state their own status, open items and corrections, and later revisions amend earlier ones, so read an early result together with what follows it. See [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) before using numerical results from the notebooks.

## Use of AI

AI is used to drive the creation of the notebooks, to compute, and to guide refinements of the theory based on contact with data.

## Citing this work

Use the "Cite this repository" button on GitHub, or [`CITATION.cff`](CITATION.cff).

## Licences

| Material | Licence |
|---|---|
| Code and notebooks | [MIT](LICENSE) |
| Framework documents, reports, specifications, figures and animations | [CC BY 4.0](LICENSE-docs) |
| Third-party data and results derived from it, including DESI, Euclid, SPT-3G, gravitational-wave and quasinormal-mode data | The terms of their original sources |
