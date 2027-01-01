# Information Horizon Dynamics (IHD): At a Glance

*Status: early-stage proposal. Model: Rev 16.1/16.3 background cosmology. Code: Apache-2.0 (`ihd-cosmo`).*

## The idea in one line
IHD proposes that dark energy is a slowly evolving **information floor** tied to the cosmic horizon, and it makes specific numbers that observations can confirm or rule out.

## In plain language
- The universe's expansion is speeding up, and the cause is unknown.
- IHD models the cause as a minimum energy density set by information at the cosmic horizon.
- The floor is suppressed by about 2% today, so the expansion history differs very slightly from standard LCDM.
- The differences are small, specific and measurable with surveys such as DESI.

## Core mathematics (Rev 16.1/16.3)
- Horizon coordinate: Delta(z) = [1 + E^2(z)/alpha_I]^(-1/2)
- Saturation: g(Delta) = artanh(Delta) + Delta
- Floor suppression: F_I = 1 - g(Delta)/L_hbar, in [0.978, 1.0]
- Expansion: E^2 = Omega_m0 (1+z)^3 + Omega_r0 (1+z)^4 + alpha_I F_I(Delta)
- Band constant: L_hbar = ln(T_Planck/T_CMB) ~ 73.028
- Closure constant: c = pi^2/4, giving H_eps ~ 57.04 km/s/Mpc
- Perturbations follow the smooth P-B1 closure: mu = Sigma = gamma_slip = c_T = 1 (GR-identical growth, lensing and GW speed). Equation of state is mildly thawing, w_I0 ~ -0.9978.

## Branches
| Branch | Free background params | Note |
|---|---|---|
| frozen | 0 | Frozen alpha_I, H0 ~ 67.78 |
| theory-planck | 0 | c = pi^2/4, H0 ~ 67.89 |
| theory-registered | 0 | Registered prediction, H0 = 67.85 |
| theory-closure | 1 (H0) | c = pi^2/4 fixed |
| free | 1 | Omega_m0 or (omega_b, omega_c, h) |

All are compared like-for-like with flat LCDM and CPL w0wa.

## What is still open
- **PSD-3:** first-principles derivation of the spectral/horizon floor band.
- **PSD-8:** perturbation bounds beyond the smooth background.
- **CL-eps:** derivation of the closure scale c = pi^2/4 and H_eps.
- Retired and audited: old band constant L_old = 73.947, Rev 7.1 curvature/shear couplings, running tensor mass.

## How it can be falsified
- F_I must stay in [0.978, 1.0] across epochs.
- Zero-free-parameter theory branches are fitted to DESI DR2 BAO, supernovae, CMB distance priors and growth, and compared with LCDM.
- Perturbation-level deviations from GR would contradict P-B1.

## Collaborate
Everything is open and reproducible. Try `ihd-cosmo explain Delta --branch theory-planck --z 0.51` or `ihd-cosmo verify --suite core`. Critique, independent checks and collaboration are welcome. See the repository for the bibliography, notebooks, figures, animations and revisions, and CONTRIBUTING.md for credit terms.
