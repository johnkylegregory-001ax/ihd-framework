# WEB-035 — Logarithmic spectral measure and energy per decade

The author's proposed logarithmic energy intervals are implemented with their exact measure. Canonical continuum weight transforms with the Jacobian, while isolated modes retain their discrete weights. A separately specified uniform-coupling allocation distributes the inherited ground-energy shift across real bath-frequency bins; the bins sum to the full determinant shift.

The accepted width spans 31.7158606742 decades. A high-band control gives approximately equal shift per decade, while a band near the retained mode has a nonuniform contribution. The same total shift admits different interacting-band allocations when a different coupling path is used, so the allocation is stated explicitly.

- [Full derivation](IHD-WEB-035_Logarithmic_Spectral_Measure.md)
- [Executed notebook](IHD-WEB-035_Logarithmic_Spectral_Measure.ipynb)
- [Analysis code](log_spectral_measure.py) and [notebook builder](build_notebook.py)
- [Canonical spectrum per decade](01_canonical_weight_per_decade.png)
- [Ground-shift allocation per decade](02_ground_shift_per_decade.png)
- [Results](results.json), [canonical bins](canonical_log_bins.csv), [grid checks](canonical_convergence.csv), [energy bins](ground_shift_log_bins.csv)
- [Environment](environment.json), [provenance](provenance.json), [continuation record](Continuation_Record.md), [checksums](manifest.json)

Run `python analysis/web/studies/IHD-WEB-035/log_spectral_measure.py` from the repository root. WEB-034 is a read-only dependency. The notebook builder executes three cells in one local CPython namespace and embeds the figures.

Sixteen canonical binning cases and six ground-energy allocations preserve their respective integrals. Five symbolic identities, twelve reference changes and three allocation paths are checked. Adaptive quadrature within each logarithmic bin avoids relying on midpoint samples near hard spectral edges. The canonical sum residual is at most $1.37\times10^{-14}$; this is numerical consistency, not a physical normalization claim.

Physical state, mode measure, band strength, metric coupling, compression and full continuum PSD-8 remain open. No cosmological fraction is fitted. Accepted revisions, WEB-034 and the frozen WEB-001–030 archive are preserved. AI assistance was used for derivation, code, checks and documentation.
