# IHD-WEB-023

Read IHD-WEB-023_Mode_Measure_and_Interaction_Stress.md first.

This package derives and checks a physical spatial measure, expansion-dependent
canonical transformation and full homogeneous interaction stress for the recovered
SPR003 local two-field diagnostic. Its finite evolving state conserves total
stress but does not match the adopted IHD background pressure or stationary floor.
The pressure selection rule is conditional on constant positive local coefficients.

Run `python mode_measure_and_stress.py` for the calculations, CSVs and individual
plots. Run `python build_package.py` to execute the notebook cells and refresh the
archive and file manifest. Extract the full ZIP before rerunning the notebook;
it requires the accompanying script and vendor directory. The builder's source
inputs are already included, so the extracted package does not need the earlier
workspace to run.

The two vendor files are unchanged copies from the recovered IHD tools. Their
original hashes are recorded in vendor_provenance.json. No cosmological parameter,
mass normalization, decoherence rate or energy pump is fitted. The state uses a
finite physical mode count, not a renormalized continuum vacuum. Dependency
versions are in environment.json.

All new numerical and symbolic checks run in the study script and in the executed
notebook. The 212 historical package checks are not rerun or counted as new tests.
Rev16.3 is pending upload; reconcile it before adopting a superseding native model.
