# Discrepancies: steering vs PDF, awaiting the author

Recorded while building the R notebooks. Per `ihd-conventions.md`, the PDF (and,
where a revision was drafted in this repository, its `.tex`) is the source of
record; steering files and this repository's code must defer to it. A notebook
check is never loosened to make a number agree: a genuine disagreement is logged
here with its source, the two values, and the tolerance it broke, for the author
to resolve.

## Convention threads (not numerical disagreements)

These are places where a value looked discrepant but resolved to a convention
difference once traced. Recorded so they are not re-stumbled on, and so the
author can standardise if desired.

- **2026-10-18 — `u_gamma` prefactor in Rev 16.1 eq. 8.** The document writes the
  H0-free floor form as `eps_I = C L_log^2 u_gamma` with `C(p=2) = 1.62`
  (`C = 118, 1.62, 0.022` for `p = 1, 2, 3`). The repository constant
  `cosmology/normalisation.json -> ratios.active.eps_over_L2u_hbar = 2.4610`
  is the same quantity in a different convention: the code's `u_gamma` omits the
  Stefan-Boltzmann prefactor (`u_gamma_code = (kT_gamma)^4/(hbar c)^3`), whereas
  the document's `u_gamma` is the full photon energy density
  `u_gamma = (pi^2/15)(kT_gamma)^4/(hbar c)^3` (normalisation.py line 30, the FULL
  photon energy density). So `eps_over_L2u_hbar = 2.4610` IS the document's eq.8
  coefficient `c = sqrt(c)^2`. The triplet `C = 118, 1.62, 0.022` is defined
  through `eps_I = C L^p (kT_gamma)^4/(hbar c)^3`, i.e. with the pi^2/15 stripped
  back out: `C = c * (pi^2/15)`, so `C(2) = 2.4610 * 0.65797 = 1.6193`.
  Consequence (a tied loose end, not a conflict): the triplet is **one** number,
  `C(p) = C(2) * L_log^(2-p)` with `C(2) = 1.62` — C(1) = 1.62*73.03 = 118.3,
  C(3) = 1.62/73.03 = 0.0222. The notebook `rev-cosmo-16.1.Rmd` carries the
  `pi^2/15` conversion explicitly and checks all three C's against the single
  C(2). No disagreement with the PDF; a convention the author may wish to make
  uniform between the .tex and the code's `normalisation.py`.

- **2026-10-24 — band convention between Rev 16 and Rev 16.1.** Revision 16 is
  written in the original band `L_log = ln(sqrt(2pi) T_P/T_gamma) = 73.94740646`
  (the `sqrt(2pi)` top energy, Planck's `h`); Revision 16.1 §3 amends it to
  `hbar`, `L_log = ln(T_P/T_gamma) = 73.028468` (D16.1-1), which moves the
  GW250114 remnant from 28 to 30 films and the echo onset 4.4 ms earlier. The
  tied JSON for the Rev 16 numbers (`ringdown/film_depth.json` carries
  `L_log = 73.94740646`; `ringdown/log_space.json` has `films = 28`) was produced
  for Revision 16, so the notebook `rev-cosmo-16.Rmd` reproduces the `sqrt(2pi)`
  numbers (28 films, depth 349.43, delay 698.86 GM/c^3, 235 ms) as the correct
  targets, and carries the amendment as the `sensitivity.without_sqrt_2pi =
  -4.344` row rather than substituting. Not a conflict: the author made the
  amendment explicitly in 16.1 and both revisions state that every scanned window
  covers both counts. Recorded so a Rev 16 number is never quoted with the 16.1
  band or vice versa.

- **2026-11-26 — frozen script hash in Rev 15.4 §10.** The document freezes the
  reproducer's SHA-256 as `24910be5beafa63dec146767512ffb3a30ed78a2920006d80916ebadd8758050`.
  The repository's `analysis/desi/fit_bao.py` hashes to
  `984578ddfa7d9db07f94e413a43f7599a7ce43ab30dedb0663f65097b78c5202`. The two data
  blob SHAs in §10 do match. So the script that produced the frozen hash is not the
  file in this repository (`fit_bao.py` was imported later, commit `6caa2bb`, and
  also runs flat LCDM). This is a provenance gap, not a numerical one: the R
  notebook recomputes every number from the data files and agrees with the printed
  values, which verifies the result without the original script. Author to decide
  whether the original script should be archived next to `fit_bao.py`.

## Genuine steering-vs-PDF disagreements

Nothing recorded yet.
