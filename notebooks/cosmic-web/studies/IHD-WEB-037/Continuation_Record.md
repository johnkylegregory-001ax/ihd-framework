# WEB-037 continuation record

Date: 17 December 2026, Pacific

## Authorized target

The author approved investigating the state dependence of WEB-036's metric energy and response. The continuation follows the existing IHD repository workflow and keeps the work at the coarse, macroscopic level.

## Decisions and results

1. Retain the complete counterterm-corrected Gaussian model and common physical scaling. The fixed proper-volume multiplicity is a conditional assumption.
2. Distinguish fixed adiabatic populations, proper isothermal derivatives and stationary metric equilibrium. The last requires local temperature T_local = T_ref / lapse.
3. Use free energy in the thermal hydrostatic generator. Its derivatives include entropy and population terms; a temperature-dependent mean energy is not substituted for it.
4. Derive the lapse-response difference as the stationary source covariance beta C0. This realizes WEB-031's missing stationary term in a specified metric experiment.
5. Evolve complete covariance matrices for thermal, non-KMS and squeezed controls. Do not replace the historical WEB-028 state or diagonalize away pair covariance.
6. Separate pure energy-basis dephasing from redistribution. A single-rate population model is a conditional illustration; no physical rate is assigned.
7. Treat coupling-induced excess quantities as signed reference differences. Their heat capacity sign does not establish a dynamical ghost or a separately positive physical fluid.

## Boundaries retained

- Hydrostatic Hessians do not automatically define the real-time compression or spatial response.
- The high bath cutoff alone does not remove the low-mode pair poles.
- The gapped linear bath does not supply bound-sector thermalization.
- Geometric 3H and bath strength gamma_B are not identified with a population-relaxation rate.
- No cosmological temperature, mass fraction, coupling derivative or independent mode count is fitted.
- Accepted revisions, the frozen WEB-001–030 archive and earlier study files remain unchanged.
- The accepted expansion-only perturbation closure and retired shear/curvature signatures are not revised.

## Next focused target

Use the inherited coarse information/energy exchange law to specify or constrain a population-redistribution kernel and its conserved component. Test that kernel with the full covariance, an explicit exchange partner and source noise. It should recover the isolated limit when exchange is absent and should not silently thermalize the inherited non-KMS reference.

The state dynamics can then determine which portion of the covariance enters a source at the probing rate of interest. Metric coupling, physical measure, continuum convergence and independent amplitude still require their own inputs.

## Delivery and attribution

The derivation, scripts, actual sequential-CPython notebook execution, data, individual figure files, provenance and manifest are kept together in this study directory. Root README, Updates README and the PSD normalization qualification are the only intended changes to existing files.

Developed with OpenAI Codex assistance. Numerical agreement establishes finite mathematical consistency under the declared assumptions, not observational validation of IHD.
