# DESI and SDSS fits

| File | What it does |
|---|---|
| `fit_bao.py`, `de_fit.py`, `run_de_fit.py` | IHD and ΛCDM fits to DESI DR2, the compressed CMB prior and supernovae, at the earlier band length 73.9474 |
| `ihd_17_3_addendum_A.py` | Background values and ΛCDM comparison of [Revision 17.3, Addendum A](../../../framework/cosmology/rev17/IHD_Revision_17.3_Addendum_A.pdf), at 73.028468 |
| `ihd_sdss_desi_calib.py` | SDSS and DESI DR2 fits for the [companion note](../../../framework/companion-notes/IHD_SDSS_DESI_Calibration.pdf) |
| `ihd_sdss_desi_cmb.py` | The same with the CMB prior added. Needs `camb` |
| `sdss_desi_calibration_results.json` | Results of the two SDSS and DESI scripts |

The two SDSS and DESI scripts read the public likelihood files from [CobayaSampler/bao_data](https://github.com/CobayaSampler/bao_data):

```bash
git clone https://github.com/CobayaSampler/bao_data
BAO_DATA=$PWD/bao_data python ihd_sdss_desi_calib.py
BAO_DATA=$PWD/bao_data python ihd_sdss_desi_cmb.py
```

The framework keeps its frozen background values. The fitted values are for comparison.
