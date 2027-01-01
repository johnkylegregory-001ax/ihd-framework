# Computational notebooks

> **New collaborator?** Start with [`00_collaborator_quickstart.ipynb`](00_collaborator_quickstart.ipynb) for a 2-minute interactive tour of the repository catalogs, `tools/ihd_fetch.py`, and querying public Lakehouse Parquet/CSV bundles with DuckDB.

[`NOTEBOOKS.csv`](NOTEBOOKS.csv) lists every archival research notebook with its language and SHA-256.

| Folder | Contents | Goes with |
|---|---|---|
| [`black-hole-clocks/`](black-hole-clocks/) | BHC-001–023 in Python; Wolfram files listed for BHC-001–014 and 016–023; BHC-001 and early ARC-001–006 are empty archival placeholders, not implemented companions | Horizon sector; 018 to 023 with Jewel statistics |
| [`ringdown/`](ringdown/) | RDN-001–016 and the plot atlas (17 Python files; no Wolfram RDN file listed) | Horizon sector |
| [`jewel-statistics/`](jewel-statistics/) | JWL notebooks in Python and Wolfram, source, tests, specifications, pre-registrations, reviews | Jewel statistics |
| [`jewel-literature/`](jewel-literature/) | Calculations tied to published papers on exclusion statistics and helium | Jewel statistics |
| [`microscopic-spectrum/`](microscopic-spectrum/) | MS01 to MS04 with source | Cosmology 16 |
| [`cosmic-web/`](cosmic-web/) | WEB-001 to 039: reports, notebooks, inputs, results | Cosmology 17 |
| [`revision-analysis/`](revision-analysis/) | Scripts and notes behind the later revisions, and independent R reproductions | Cosmology 14 to 17 |
| [`calibration/`](calibration/README.md) | Scripts and results for the IHD-CAL series | Cosmology 17.3 |
| [`observational-data/`](observational-data/) | DESI, Euclid and SPT-3G notebooks | Cosmology 15 to 17 |

The table records files, not verified implementations. The BHC-001 and ARC-001–006 notebook cell lists are empty; their original archival bytes and checksums are retained. The other listed Wolfram files have not been individually revalidated in this inventory check. BHC-015 has no Wolfram file listed.

Large inputs are not stored here. The ringdown notebooks read published quasinormal-mode tables by Emanuele Berti and collaborators, which must be downloaded from their source. Some paths inside notebooks and scripts still point to the folders they were first run in.
