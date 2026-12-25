# HD-SNI-003 - Supernova distances and the inverse distance ladder (Mathematica supplement)

Papers: SNI-001 (Najera et al., inverse distance ladder with DES-Dovekie + DESI, arXiv:2610.23657) and SNI-002 (Choudhury et al., corrected Pantheon+/DES-Dovekie H0, arXiv:2607.24443).
Paired Python notebooks: IHD-SNI-001, IHD-SNI-002; likelihood reference analysis/desi/de_fit.py (Supernovae.chi2) through python_reference.py.
Data: DES-Dovekie Hubble diagram (CobayaSampler/sn_data, analysis/desi/data/sn/DES-Dovekie) with its total inverse covariance (float32, packed upper triangle).
Sample configurations: "full" = DES (IDSURVEY 10, 1623 SNe) plus low-z legacy samples (197 SNe); "DES only" = the DES block, obtained by marginalising the legacy SNe out of the covariance (never by combining the two configurations).

## Pairing

```text
Paper ID: SNI-001; SNI-002
Python notebook: IHD-SNI-001; IHD-SNI-002 (paired); reference analysis/desi/de_fit.py via python_reference.py
Mathematica notebook: IHD-SNI-003
IHD revision: 15.4 bridge-corrected law; L_log = 73.94740646
Dataset version: DES-Dovekie_HD.csv (sha256 c614821f2108f97279b753d1376b4200006ab0e95ab218d081db733fe7afd372)
Covariance product: covtot_inv_000.npz (sha256 ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b), inverse covariance, float32 packed
Analysis status: EXECUTED
```

Validation status: **PASS** (PASS 12, UNRESOLVED 1; Python cross-checks PASS 12).

## Scientific purpose and findings

**A. Mathematical findings.** The analytic absolute-magnitude marginalisation was verified symbolically to equal the minimum over a free offset; H0 enters SN distances only through that offset. The inverse covariance was rebuilt from its packed float32 form, checked symmetric and positive definite, and the DES-only likelihood was derived by marginalising the legacy SNe (Schur complement verified). The machine-precision IHD distance agrees with the 34-digit core to 1e-10.

**B. Observational comparison.** Under the IHD expansion law the DES-Dovekie supernovae give Om = NumberForm[0.32909089785322454, 5] (NumberForm[0.3140140305916635, 4]-NumberForm[0.34452654624688167, 4]) with the legacy low-z sample and NumberForm[0.30452464932452855, 5] (NumberForm[0.2848603909101011, 4]-NumberForm[0.3247758085390479, 4]) from DES alone. Matched LCDM on the full sample gives NumberForm[0.3300816093269873, 5].

**C. IHD implications.** SNe constrain the IHD-conditioned Om; the choice of sample moves it by NumberForm[1.2309152697367978, 2] DES-only standard deviations, so sample choice matters at the level of the BAO-SN comparison. SNe say nothing about H0 or r_d in IHD without an external calibration.

**D. Open questions.** An IHD inverse-ladder H0 requires an IHD sound horizon. The paper's DES-only/DES+legacy H0 values are LCDM-conditioned and were not imported. A joint SN + BAO IHD fit must use one SN configuration only.

**E. Validation status.** PASS: data, covariance, symbolic, precision and cross-validation checks pass; the inverse-ladder H0 is UNRESOLVED.

## Checks not passing

| check | status | detail |
|---|---|---|
| IHD inverse-ladder H0 | UNRESOLVED | requires an IHD r_d; paper values (DES only 76.25 +- 2.87, DES + legacy 67.98 +- 0.69) are LCDM-conditioned and are not imported |

## Files

- `IHD-SNI-003.wl` - headless script, the executed source of truth
- `IHD-SNI-003.nb` - editable notebook generated from the script (`tools/build_notebooks.py`)
- `results.json` - machine-readable results
- `verification_report.md` - full check list and Python-Mathematica table
- `figures/sn_profiles.png`

Run: `../run_all.sh IHD-SNI-003` (or `wolframscript -file IHD-SNI-003.wl`).
