# Analysis requirements: EXT-005

- Scientific question: Can `The scale of homogeneity in DESI Data Release 1` independently constrain IHD?
- Observable: Model-agnostic expansion inference is a comparison or potential likelihood input, subject to covariance review.
- Public data requirements: verified measurement vector, full covariance, masks, selection, and fiducial definitions.
- Likelihood/covariance availability: UNVERIFIED; inspect the paper's data and code statements.
- IHD parameters: observational matter fraction and relevant ruler/nuisance parameters only after a valid likelihood is implemented.
- Fiducial cosmology: extract and validate the paper's exact conventions before fitting.
- Observation reuse: compare sky sample, release, tracer and covariance with the existing IHD likelihood.
- Numerical verification: reproduce the published observable and chi-square in its fiducial model before an IHD refit.
- Closure: keep Omega_m0^theory distinct from Omega_m0^(obs|IHD); epsilon_I normalization remains unresolved.
