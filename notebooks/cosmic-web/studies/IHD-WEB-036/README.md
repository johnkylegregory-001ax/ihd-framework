# WEB-036 — Metric completion, source contacts and compression

A declared proper-volume, single-clock completion of the inherited bath energy gives the metric source and compression coefficient. With P = -U(tau,X), the density is U - 2X U_X, pressure is -U, and C2 = -U_XX at X = 1. This completion states its mode-measure assumption; it does not derive which measure or coupling applies to IHD.

The full Gaussian source calculation includes counterterms, reference terms, contacts and state response. A common physical spectral rescaling gives e(X) = s(X)e0. Its squared first-derivative term cancels between contact and susceptibility, leaving the second derivative of s to determine static compression. A retarded control retains the low-mode pair pole and shows why the high bath cutoff is not sufficient to justify an instantaneous response.

- [Full derivation](IHD-WEB-036_Metric_Completion_and_Compression.md)
- [Executed notebook](IHD-WEB-036_Metric_Completion_and_Compression.ipynb)
- [Implementation](metric_completion.py) and [notebook builder](build_notebook.py)
- [Coupling curvature and compression](01_metric_curvature_and_compression.png)
- [Frequency-dependent metric source](02_metric_source_frequency_response.png)
- [Results and full covariance example](results.json)
- [Gaussian controls](gaussian_metric_controls.csv), [coupling candidates](coupling_candidates.csv), [frequency response](metric_frequency_response.csv)
- [Environment](environment.json), [provenance](provenance.json), [continuation record](Continuation_Record.md), [checksums](manifest.json)

Run `python analysis/web/studies/IHD-WEB-036/metric_completion.py` from the repository root. WEB-033 and WEB-034 are read-only dependencies. The notebook builder executes three actual code cells in local CPython and embeds the figures; it does not claim execution through a Jupyter kernel.

Twelve symbolic identities, 24 full-matrix source controls, five finite spectral rescalings and five wide-band rescalings pass. Independent finite differences agree with the assembled contact-minus-susceptibility ground-energy Hessian to within 2.09e-9 in scaled units. The covariance is retained before any subsystem reduction.

The physical mode measure, coupling law, cosmological state, amplitude and finite-k causal completion remain open. No mass fraction, cluster source or lensing prediction is fitted. Earlier studies, accepted revisions and the frozen archive are preserved. AI assistance was used for derivation, code, checks and documentation.
