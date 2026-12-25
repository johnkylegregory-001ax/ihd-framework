# Analysis requirements: DESI-BAO-004

- Scientific question: Can `Diffusive dark fluids with Planck-2018 and DESI BAO DR2 Measurements` independently constrain IHD?
- Observable: D_M/r_d, D_H/r_d, D_V/r_d constrain IHD H(z), distances and the fitted observational matter branch.
- Public data requirements: verified measurement vector, full covariance, masks, selection, and fiducial definitions.
- Likelihood/covariance availability: UNVERIFIED; inspect the paper's data and code statements.
- IHD parameters: observational matter fraction and relevant ruler/nuisance parameters only after a valid likelihood is implemented.
- Fiducial cosmology: extract and validate the paper's exact conventions before fitting.
- Observation reuse: compare sky sample, release, tracer and covariance with the existing IHD likelihood.
- Numerical verification: reproduce the published observable and chi-square in its fiducial model before an IHD refit.
- Closure: keep Omega_m0^theory distinct from Omega_m0^(obs|IHD); epsilon_I normalization remains unresolved.
