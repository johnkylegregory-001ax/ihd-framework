# Data Provenance

The locked notebook and data boundary is recorded in
`data/metadata/JWL_SEQUENCE_LOCK.json`. Dataset provenance below is source
provenance only; it does not authorize later notebooks to bypass their gates.

Two-stage program:

```text
Wei et al. -> thermodynamic Jewel test:
f(E), E/N, P, C, alpha(T)

Start Wei contact with:
Fig2b_epsilon-Ntotal.xlsx -> E/N            (experimental)
Fig2d_slope_experiment.txt -> slope check   (experimental)
Fig1a1_f(epsilon)-epsilon.xlsx -> solver fixture only (theory curves)

Zeng et al. -> microscopic/distribution Jewel test:
n(k), G1(x), fractional occupancy, Friedel oscillations
```

## Dataset 001: Wei et al. 2026

- Role: thermodynamic Jewel test.
- Local raw directory: `data/raw/wei_2026/`.
- Local processed directory: `data/processed/wei_2026/`.
- Zenodo record: <https://zenodo.org/records/20482260>
- DOI: `10.5281/zenodo.20482260`
- Title: "Observation of anyonic thermodynamics and generalized Pauli principle"
- Published: 2026-06-01
- Downloaded archive: `origin_data.zip`
- Zenodo checksum: `md5:606ea23fc3141d1fa7a0a7b2f2dbbb49`

Dataset 001 experimental contact (amended 2026-09-04):

| File | First-contact role | Status |
| --- | --- | --- |
| `Fig2b_epsilon-Ntotal.xlsx` | Equation of state `E/N`, Gate 4 primary target | experimental, error bars on both axes |
| `Fig2d_slope_experiment.txt` | Independent Gate 4 slope check | experimental |
| `Fig1a1_f(epsilon)-epsilon.xlsx` | `JWL_03` solver fixture at known `g` | **theory curves only** |

Primary Jewel files tracked in `src/dataset_001.py` and
`data/metadata/DATASET_001_PRIMARY_FILES.json`:

| File | Why it matters for Jewel |
| --- | --- |
| `Fig1a1_f(epsilon)-epsilon.xlsx` | **Not experimental.** Four generated curves: BE (alpha=0), Anyon (alpha=0.2), Anyon (alpha=0.5), FD (alpha=1), no error bars. Haldane-Wu fits them to log-RMS ~2e-13 at the alpha in the label. Solver fixture at known `g`. |
| `Fig2b_epsilon-Ntotal.xlsx` | Experimental equation of state |
| `Fig2d_slope_experiment.txt` | Experimental statistic-sensitive slope |
| `Fig2d_slope_theory.txt` | Their comparison model |
| `Fig2e_tilde{epsilon}-N1D.xlsx` | Detailed energy/particle curves through the crossover |
| `Fig3a_XiT-Xigamma.xlsx` | Statistical phase space: temperature x interaction |
| `Fig3b1_alpha-T.txt` | Extracted exclusion parameter versus temperature |
| `Fig3b2_alpha-T.txt` | Independent second experimental trajectory |
| `Fig4a_P-T.xlsx` | Pressure; independent thermodynamic validation |
| `Fig4b_C-T.txt` | Tan contact; another independent validation |
| `FigS2b_nk.txt` | Dataset 001 momentum distribution `n(k)` |

## Dataset 002: Zeng et al. 2026

- Role: held-out microscopic/distribution Jewel test.
- Local raw directory: `data/raw/zeng_2026/`.
- Local processed directory: `data/processed/zeng_2026/`.
- Zenodo record: <https://zenodo.org/records/18697242>
- DOI: `10.5281/zenodo.18697242`
- Title: "Realization of fractional Fermi seas"
- Published: 2026-02-19

Files tracked in `src/dataset_002.py` and
`data/metadata/DATASET_002_PRIMARY_FILES.json`:

| File | Why it matters for Jewel | Zenodo MD5 |
| --- | --- | --- |
| `figure3A_data.csv` | Fractional-Fermi-sea momentum-distribution comparison data | `068240a2069550d96d0d302c40cab666` |
| `figure3B_data.csv` | Independent fractional-Fermi-sea distribution panel | `2319b4d9cf9114466addc103525cd92d` |
| `figure3C_data.csv` | Independent fractional-Fermi-sea distribution panel | `b98af0284338f88a4fb39e8ea82972b4` |
| `figure4A_data.csv` | Auxiliary atom-number trajectory data | `7b94f56a3a670d5fad18d60e83d5266c` |
| `figure4B_data.csv` | Auxiliary scaled-energy comparison data | `89a4102951de4454e4842853dca2eba3` |
| `lifetime_point_C_data.csv` | Lifetime validation points | `ad21dc0bf4a68771ec5fed01f3082d2d` |

Dataset 002 is the second dataset used by this program. It remains held out
until `JWL_12`, where the Dataset 001 model is scored before any Dataset 002
recalibration.

## Claim Boundary

`JWL_01` is ingestion only, and does not display `fig3b1`/`fig3b2`; it writes
them and stops there. The authors' alpha(T) is first shown at `JWL_05`. The
pre-amendment quick-look figure is quarantined in
`outputs/_blinded_until_JWL05/`. `JWL_02` and `JWL_03` are endpoint/recovery
validation. `JWL_04` must fit occupations blind to the authors' published
exclusion parameter. `JWL_05` may compare to the authors' generalized-exclusion
values only after blind fitting. `JWL_10` may introduce a dynamic Jewel
accessibility law only after `JWL_09` reports residual structure. `JWL_12` must
score transfer to Dataset 002 before any Dataset 002 recalibration. `JWL_13`
must state explicit falsifiers.
