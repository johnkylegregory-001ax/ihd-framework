# IHD-WEB-026

This finite study constructs a maximum-entropy initial Gaussian state and evolves it with the conditional IHD canonical action. The report distinguishes state admissibility from identification of the actual cosmological state and source. No density fraction is fitted.

Read the companion derivation first. Extract the complete package before opening the notebook. With the packages in `requirements.txt`, run `python physical_state.py` for the numerical study or `python build_package.py` to execute the notebook and rebuild the package. The environment used is recorded in `environment.json`.

`ancestor/` contains unchanged WEB-025 code and its dependencies. `provenance.json` records hashes and original paths. `inputs/` contains immediate derivation ancestry. The numerical energy, initial hypersurface, finite mode list and volume are diagnostic inputs, not independently established physical IHD parameters.

Plots are separate PNG files for phone viewing. The notebook includes actual captured numerical and image outputs. The two-third abundance and native finite-k source remain unclosed.

The matrix correction retains full normal and pair covariances, distinguishes the coordinate, state and partition function, and gives the separately conserved background pressure with its negative sign. Run `python matrix_form_check.py` for the independent matrix propagation and stress-basis checks. The failed unsqueezed source result is retained as a failed conditional test, not replaced by the desired background value.
