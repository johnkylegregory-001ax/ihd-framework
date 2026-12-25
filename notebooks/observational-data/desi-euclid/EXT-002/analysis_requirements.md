# Analysis requirements: EXT-002

- Scientific question: Can Hierarchical Gaussian-process reconstruction of late-time expansion with DESI BAO and compressed Planck priors independently constrain the IHD expansion or growth law?
- Observable: Model-agnostic expansion inference is a comparison or potential likelihood input, subject to covariance review.
- Public data requirements: Obtain the published measurement vector, full covariance, redshift definitions, selection function, and likelihood configuration where applicable.
- Likelihood/covariance availability: See `../../00_MANIFEST/LIKELIHOODS.csv`; verify paper-specific releases before fitting.
- Potential IHD parameters: observational matter fraction, expansion normalization, distance-scale nuisance parameters, and growth parameters where identified.
- Fiducial cosmology: Extract exact fiducial model and reconstruction/template conventions from the paper and data release before numerical use.
- Observation reuse: Check DESI DR1/DR2, SN, CMB, Euclid, and lensing sample overlap against the current IHD likelihood before combination.
- Numerical verification test: Reproduce the published compressed observable and covariance chi-square in its stated fiducial model, then replace only the background with the IHD law and refit.
- Matter-fraction closure: keep Omega_m0^theory distinct from Omega_m0^(obs|IHD); no published Lambda-CDM matter fraction is an IHD result.

## Acquisition status (2026-10-24)

- Paper-specific likelihood: **PARTIAL**. DESI BAO and SN inputs are local; the paper-specific compressed Planck prior and GP likelihood are not independently verified.
- Local product groups: PantheonPlus.
- Pinned code repositories: none verified.
