# Analysis requirements: SNI-001

- Scientific question: Can Does the inverse distance ladder rule out late-time solutions to the Hubble tension? A model-independent test using DES-Dovekie supernovae and DESI DR2 BAO independently constrain the IHD expansion or growth law?
- Observable: Supernova distances constrain the IHD expansion history jointly with BAO and calibration priors.
- Public data requirements: Obtain the published measurement vector, full covariance, redshift definitions, selection function, and likelihood configuration where applicable.
- Likelihood/covariance availability: See `../../00_MANIFEST/LIKELIHOODS.csv`; verify paper-specific releases before fitting.
- Potential IHD parameters: observational matter fraction, expansion normalization, distance-scale nuisance parameters, and growth parameters where identified.
- Fiducial cosmology: Extract exact fiducial model and reconstruction/template conventions from the paper and data release before numerical use.
- Observation reuse: Check DESI DR1/DR2, SN, CMB, Euclid, and lensing sample overlap against the current IHD likelihood before combination.
- Numerical verification test: Reproduce the published compressed observable and covariance chi-square in its stated fiducial model, then replace only the background with the IHD law and refit.
- Matter-fraction closure: keep Omega_m0^theory distinct from Omega_m0^(obs|IHD); no published Lambda-CDM matter fraction is an IHD result.

## Acquisition status (2026-10-24)

- Paper-specific likelihood: **AVAILABLE**. Authors' code and chains, DES-Dovekie covariance, and DESI DR2 BAO covariance are local.
- Local product groups: DES_Dovekie, DES_Y5_SN, Inverse_Ladder_Chains, PantheonPlus, Union3.
- Pinned code repositories: inverse_distance_ladder_DES_DESI_Hubble, sn_data.
