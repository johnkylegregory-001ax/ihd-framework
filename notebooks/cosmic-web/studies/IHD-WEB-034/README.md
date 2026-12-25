# WEB-034 — Gapped bath spectrum, bound modes and metric vertices

Revision 16.1's finite Ohmic band shifts ground energy and inertia without providing on-shell dissipation below its lower cutoff. The canonical response includes isolated poles as well as the continuum. A complete normalization retains both; the occupation of an undamped pole still needs a state prescription.

The study then differentiates the inherited kernel with respect to lapse and spectral parameters. An explicit coupling family gives the same background spectrum and first derivative but different compression contributions. Physical metric coupling, mode measure and the contact-complete response remain necessary.

- [Full derivation](IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.md)
- [Executed notebook](IHD-WEB-034_Gapped_Bath_and_Metric_Coupling.ipynb)
- [Analysis code](gapped_bath_metric.py) and [notebook builder](build_notebook.py)
- [Canonical spectral weights](01_bound_mode_spectral_weight.png)
- [Energy shift and inertia](02_shift_and_inertia.png)
- [Numerical results](results.json), [spectral table](spectral_weights.csv) and [environment](environment.json)
- [Source provenance](provenance.json), [continuation record](Continuation_Record.md) and [file checksums](manifest.json)

Run `python analysis/web/studies/IHD-WEB-034/gapped_bath_metric.py` from the repository root. The notebook builder executes its three code cells sequentially in local CPython and embeds the generated figures; it does not claim execution through a Jupyter kernel.

The three inherited energy controls are reproduced. Four complete spectral sums agree with unity to at most $8.08\times10^{-13}$. The percentages in the scaled spectral controls are canonical weights, not cosmological fractions. No physical normalization, cosmological parameter, state, or compression coefficient is fitted or selected. The finite frequency integral does not close continuum PSD-8.

This continues [WEB-033](../IHD-WEB-033/README.md). Accepted revisions and the frozen WEB-001–030 archive remain intact. AI assistance was used for derivation, implementation, checks and documentation.
