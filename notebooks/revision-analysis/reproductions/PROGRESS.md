# Notebook progress

One line per revision processed, in task order (most recent first). Each entry
records the stem, whether the rendered R notebook passed all its checks, and the
cross-check against the tied `analysis/` JSON. See `DISCREPANCIES.md` for any
steering-vs-PDF disagreements surfaced while building a notebook.

| Revision | Notebook | Checks | Tied JSON cross-check | Date |
|---|---|---|---|---|
| staged-collapse | rev-staged-collapse.html | all pass | horizon_tree, scrambling, open_items, floor_dynamics, candidate_tests JSON | 2026-10-18 |
| cosmo-16 | rev-cosmo-16.html | all pass (71 checks) | layer_results, film_depth, log_space, results, pb1_results, g_variation JSON | 2026-10-24 |

Notes:
- `rev-staged-collapse` audits `analysis/STAGED_COLLAPSE.md` (gravitational
  collapse in stages, read as information density). Two checks halted on genuine
  distinctions before passing: (1) the floor-cell count N must use the Kerr
  horizon area, not Schwarzschild (gives M = 62.7 M_sun exactly, matching
  horizon_tree.json log2_cells = 267.59); (2) horizon_tree n_planck = 133.31 is
  the depth to the I_H-cell film (2 l_P), while the floor is one step deeper at
  1 l_P (depth 134.31) and sits at T_P/2pi — the I_H-cell film is half as hot.
- `rev-cosmo-16.1.Rmd` authored; render pending (pandoc installed into
  ~/sim-envs/stats; rmarkdown finds it when the env bin is on PATH).

| cosmo-16.1 | rev-cosmo-16.1.html | all pass | open_items, normalisation, closure_proof, candidate_tests, floor_dynamics, floor_bandwidth, echo_search_v3_summary JSON | 2026-10-18 |
| jewel-psd-bridge | jewel-psd-bridge.html | all pass (exploratory) | jewel/results, psd_gate_audit, microscopic_spectrum JSON | 2026-10-18 |

Notes (2026-10-18 session):
- `rev-cosmo-16.1` (Task 1): reproduces eqs. 1-17. Two tied loose ends surfaced
  by the audit and resolved (not loosened): (i) the `u_gamma` convention — the
  C=118/1.62/0.022 triplet is one relation C(p)=C(2)*L^(2-p) with C(2)=c*pi^2/15
  = 1.62 (DISCREPANCIES convention note); (ii) the eq.9 pi^2/4 "sum over odd
  integers" rep is a finite truncation (~2.5e-6), checked at its own precision
  while the closed-form reps hold to ~1e-13.
- `jewel-psd-bridge` (exploratory PROPOSAL, author's hypothesis that the PSD gate
  belongs with the Jewel sector): the PSD-4 shape obstruction and the PSD-6
  coherence obstruction (audit §2-3) both dissolve using corpus statements — the
  Jewel occupation is concentrated (M_Z-compatible), and Rev9 §11.4's
  leading-order channel decoupling pins coherence c=0 so S_Phi=2F is definite.
  PSD-3 (independent normalization) remains the one open derivation.

Open threads for the author:
- PSD-3 normalization bridge: derive J_I for the cosmological c_cos state (not a
  toy system) and check eps_I = Tr(E_A N_I) to 0.33%. This is the calculation
  that turns the Jewel/PSD bridge from supported to derived.
- Incoming PDF (gravitational collapse / horizon-layer thickness /
  information-pressure relation, discussed with Codex): thickness thread is
  already in the repo (floor at 1 l_P, films at 2^j l_P, quad-tree). A full
  information-pressure equation of state p(rho_I) across the layers is NOT yet a
  standalone relation — the repo has the floor endpoint (quarter, eq.4) only.
  When the PDF arrives: pdftotext -> read -> check its p(rho_I) against the
  Euler-relation quarter at the floor -> fold into STAGED_COLLAPSE.md with a
  matching notebook check.

| collapse-derivations | collapse-derivations.html | all pass | derived from constants + first law; cross-checked vs review PDF (18 Oct 2026) | 2026-10-18 |
| spacelike-timelike-swap | spacelike-timelike-swap.html | all pass | Schwarzschild metric, Killing-horizon norm, hbar ladder | 2026-10-18 |

Notes (2026-10-18, collapse element):
- Collapse review PDF (on author's HD; extracted into COLLAPSE_DERIVATIONS.md
  with citations) makes TWO corrections to the earlier working notes, both
  confirmed numerically and deferred to:
  (1) the outermost film is the first IHD RESPONSE level, not the causal
      no-return boundary; the event horizon is the no-return boundary (review §5).
  (2) `1/(4 l_P^2)` is nats/m^2; the bit density is `1/(4 l_P^2 ln2) = 1.3807e69
      bits/m^2` (review §9). STAGED_COLLAPSE.md to be amended on both points.
- `collapse-derivations`: information-mass dimensional closure (no universal
  bit-mass since N_BH proportional M^2; first-law exchange dE/dN_BH = kB T_H ln2),
  near-horizon sheet-pressure quarter (p_s/T_loc = kB/(4 l_P^2), height-indep),
  log-space binary ladder + 30-level count + M_band.
- `spacelike-timelike-swap`: space-like/time-like equivalence point = null
  horizon f(r_s)=0; g_tt,g_rr swap sign; Killing vector turns null; r time-like
  inside => no invariant volume, only area elements; hbar-spaced layer ladder
  piles up at the swap. Answers "at which point are space-like and time-like
  events equivalent" (GR locates it; hbar sets the outside layer spacing).

Still open (the next derivation, review §12/§14): covariant stellar information
stress p_bulk,I from a metric-variation IHD action -> decides halt/bounce. The
review correctly marks it OPEN; nothing above supplies an outward halting force.

| bulk-information-pressure | bulk-information-pressure.html | all pass | generalized TOV structure; dimensional obstruction; illustrative toy flagged | 2026-10-18 |

=== RUNG CLOSED: cosmo-16.1 (Task 1) + collapse element, 2026-10-18 ===
STAGED_COLLAPSE.md corrected on both review points (first-film vs no-return
boundary; nats-vs-bits). p_bulk,I derivation done: halt/bounce gap localized to
ONE open constitutive map g (IHD EOS eps_I -> p_r,I, p_t,I); everything else in
the generalized TOV is standard GR.

Next rung (new chat): Task 2 = cosmo-16 notebook. Also queued for the descent:
the IHD-vs-LambdaCDM DISTINGUISHABILITY work (TESTABLE_DIFFERENCES.md + the DESI
notebooks) — the author's point that the two agree on H0 within errors, so the
live question is the measurable where they diverge (no dark energy / no dark
matter invoked). That belongs with the cosmology-chain notebooks descending from
cosmo-16 / 15.4 / 15.

| psd-normalization | psd-normalization.html | all pass | FDT/Lorentzian identities; Branch A vs registry; 0.166% budget | 2026-10-18 |

Notes (2026-10-18, PSD-3 normalization element):
- Implements the PSD Gate Normalization Derivation Note (IHD Rev 15.5, Step 5) and
  confirms its matched cross-check addendum. Both PDFs are in ~/IHD-for-Kiro.
- Honest result: the FDT fixes the CANONICAL spectrum amplitude (BKM metric G_I),
  the Branch A fixed point and registry numbers check (X=1.40707e42, eps_I,
  E*0, r=0.84011 to ~1e-9), and the 0.166% precision budget CORRECTS Rev 15.3's
  0.33% (since eps_I proportional X^2). BUT: (i) BKM normalizes G_I, not the
  symmetrized trace used in n_I (object-swap, x coth x >= 1); (ii) the symmetrized
  trace is UV-divergent under a q-only gate ( (hbar chi0 gamma/pi) ln(Omega/gamma),
  grows without bound). So PSD-3 is ADVANCED, the PSD gate stays OPEN.
- Missing element to close it: one declared physics input chi''_I(omega,q) from a
  microscopic Hamiltonian + accessibility operator in a specified state (Lehmann
  form for a discrete candidate), plus a frequency tail faster than 1/|omega| or a
  stated renormalization. This is the same gap the jewel-psd-bridge left at PSD-3.
- Auditor method note: the UV divergence must be checked analytically (closed-form
  log); numerical quadrature over ~12 decades underflows and falsely looks finite.
  Caught and corrected in the notebook.

Notes (2026-10-24, cosmo-16 = Task 2):
- `rev-cosmo-16` reproduces Revision 16 (Horizon Film Stack) as written, in the
  ORIGINAL sqrt(2pi) band (L_log = 73.94740646), because the tied JSON
  (film_depth.json, log_space.json) was produced for Rev 16. All 71 checks pass:
  depth map (layer_vs_asymptotic 7%/0.3%/0.01% at d=20/30/40), stack-rule
  response coefficients + Darboux/Chandrasekhar parity factor to 8 digits,
  memory-profile duality (single-pole kernel = exponential depth profile),
  echo delay 698.86 GM/c^3 / 28 films / floor 134.31 bits / 235 ms onset,
  erasure 1/24 bit/step (int x/(e^{2pi x}-1) = 1/24) and 265 steps/bit, Kerr heat
  fraction 0.162, floor temperature T_P/2pi and the quarter-nat ledger, the (N,j)
  mass ledger -> 62.70 Msun and the 1.38e69 bits/m^2 info density, the conserved
  P-B1 closure (w_I0=-0.99783, eps_H0=0.46376, B_I0=0.0070329; mu=Sigma=gamma=1),
  and the retired Rev 7.1 curvature coupling (slip 194.28 = tau; Gdot/G 2.56e-13,
  6.4x the Mercury limit).
- CONVENTION thread (logged in DISCREPANCIES.md): Rev 16 is sqrt(2pi)-band, Rev
  16.1 amends to hbar (30 films, 4.4 ms earlier). This notebook keeps the Rev 16
  band and carries the amendment as the `without_sqrt_2pi = -4.344` sensitivity
  row, NOT substituted. No tolerance loosened.
- Two metric-reading halts, fixed by reading the correct JSON column (not loosened):
  (1) the "7%/0.3%/0.01%" depth-map ladder is `layer_vs_asymptotic`, not
      `first_order_vs_asymptotic` (the first-order error GROWS with depth).
  (2) two backtick-`r ` prose traps (heading "`r`" and inline "`r = 3.77e-3`")
      were parsed as inline R; reworded to plain text.
- RESURRECTION_WATCH: the scrambling law returns here as round-trip-to-floor
  (875.8 vs t_scr 876.9, order 1/kappa) — RESURRECTED, checked. CS-11/11a/11b and
  the three-mode relation quoted only in their retired role (D16-12), DORMANT.

=== RUNG CLOSED: cosmo-16 (Task 2), 2026-10-24 ===
Next rung (new chat): descend to 15.4, then 15.3/15 along the cosmology chain.
Also queued: the IHD-vs-LambdaCDM distinguishability work (TESTABLE_DIFFERENCES.md
+ DESI notebooks) — the measurable where the two diverge, since they agree on H0.

| cosmo-15.4 | rev-cosmo-15.4.html | all pass (59 checks) | desi/results.json, cosmology/candidate_tests.json desi_refit; DESI mean/cov data files | 2026-11-26 |

Notes (2026-11-26, cosmo-15.4 = Task 3):
- `rev-cosmo-15.4` recomputes the bridge-corrected DESI profile in R from the
  data files (not read from the Python output) and agrees with the printed values:
  Om = 0.30138452 (err 2e-9), interval [0.29379376, 0.30920739], alpha_I =
  0.7121181707, Delta_0 = 0.6449249305, A = 29.64738721, chi2 = 12.65699332.
  Python `results.json` is a second, independent cross-check (agrees to <=1e-7).
- Rank accounting reproduced: r_C = 13, r_J = 2, nu = 11; whitened Jacobian
  singular values (313.9471, 5.10592) and log-scaled (375.6565, 38.1282) to 1e-4
  relative, step 1e-5; r_J = 2 across the 0.1..1e6 tau_num sweep; p = 0.3163
  (printed 0.316). Closure-vector separation 0.016467 / 0.94348 deg.
- Pass 2 with Rev 16.1's hbar band: Om = 0.30138483 (as 16.1 reports);
  chi2 12.65699 -> 12.65666, so the "0.001" in 16.1 is the largest of its three fits.
- Rev 16 record reproduced: chi2(IHD) - chi2(LCDM) = -0.0279; H(z) differs by at most
  0.0828% (at z = 0.8).
- eq. 45 tabulated (auditor, not printed): at fixed H0 a 0.33% error in eps_I moves
  Omega_blind by 0.0023, about 30% of the DESI half-width (0.0077).
- NOT reproduced, and said so in the notebook: eq. 30 (earlier fixed-Delta0
  reconstruction is unspecified), r_R = 13 (construction undefined), and the vectors
  v_A, v_N themselves (Rev 14.11 inputs; only their arithmetic is checked).
- PSD gate stays OPEN; Rev 15.4 has no PSD model and none was invented.

=== RUNG CLOSED: cosmo-15.4 (Task 3), 2026-11-26 ===
Next rung (new chat): cosmo-15.3 (Fork Resolution).
