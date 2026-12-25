# Analysis requirements: LNS-001

- Scientific question: Can TDCOSMO 2026: A 3% measurement of the Hubble constant from strong lensing and stellar kinematics independently constrain the IHD expansion or growth law?
- Observable: Time-delay strong lensing constrains distance combinations and H0 under lens-model assumptions.
- Public data requirements: Obtain the published measurement vector, full covariance, redshift definitions, selection function, and likelihood configuration where applicable.
- Likelihood/covariance availability: See `../../00_MANIFEST/LIKELIHOODS.csv`; verify paper-specific releases before fitting.
- Potential IHD parameters: observational matter fraction, expansion normalization, distance-scale nuisance parameters, and growth parameters where identified.
- Fiducial cosmology: Extract exact fiducial model and reconstruction/template conventions from the paper and data release before numerical use.
- Observation reuse: Check DESI DR1/DR2, SN, CMB, Euclid, and lensing sample overlap against the current IHD likelihood before combination.
- Numerical verification test: Reproduce the published compressed observable and covariance chi-square in its stated fiducial model, then replace only the background with the IHD law and refit.
- Matter-fraction closure: keep Omega_m0^theory distinct from Omega_m0^(obs|IHD); no published Lambda-CDM matter fraction is an IHD result.

## Acquisition status (2026-10-24)

- Paper-specific likelihood: **UNAVAILABLE**. No public TDCOSMO-2026 lens distance likelihood or covariance was verified; older TDCOSMO data are not substituted.
- Local product groups: DES_Dovekie.
- Pinned code repositories: none verified.
