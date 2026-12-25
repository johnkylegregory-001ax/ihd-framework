# WEB-031 — Spectral normalization

Read [the derivation](IHD-WEB-031_Spectral_Normalization.md), then the [executed notebook](IHD-WEB-031_Executed.ipynb). [The figure](01_static_spectral_weight.png) shows the exact spectral-area accounting.

This finite task gives the covariance-spectrum normalization map, distinguishes information action from source noise, and retains stationary spectral weight in the fluctuation–dissipation accounting. The physical IHD state/measure and continuum ultraviolet completion remain open. No cosmological calibration is changed.

Run `python spectral_normalization.py` to regenerate results and the figure. Run `python build_notebook.py` to execute the three notebook code cells and capture their outputs. Dependencies are NumPy, SciPy, SymPy and Matplotlib; versions are recorded in `environment.json`.

The WEB-001–030 archive remains a frozen earlier collection. This is its next study, with its own manifest and input provenance.
