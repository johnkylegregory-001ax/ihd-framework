# IHD-WEB-028

Finite target: test whether the existing weighted covariance response can match the coarse compression coefficient from WEB-027. The joint metric calculation shows that the tested response instead occupies a lapse–expansion block, requiring an expansion-trace operator and its memory kernel.

Read `IHD-WEB-028_Joint_Metric_Response_Matching.md`. Run `python response_matching.py` for all symbolic identities, matrix and Wick checks, independent action variations, the actual evolving-state pulse, CSV data and three plots. Run `python build_package.py` to execute the notebook and rebuild the complete package.

Extract the full ZIP before rerunning. The finite reference retains WEB-026's original mode labels and weights. The stationary reference and actual evolving preparation are tested separately; no thermal reset is made. Numerical coefficients are not normalized to the physical IHD floor.

The three figures are separate PNGs for phone viewing. The notebook contains actual outputs. `inputs/` preserves prior reports and results; their hashes are recorded. No shear extension, matter replacement, physical clustering amplitude or observational fit is claimed.
