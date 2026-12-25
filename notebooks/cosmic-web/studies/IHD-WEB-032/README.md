# IHD-WEB-032 — Horizon information and spectral normalization

13 December 2026 (Pacific). Continuation of WEB-031; analytic and synthetic controls only.

[Read the derivation](IHD-WEB-032_Horizon_Normalization.md) · [Executed notebook](IHD-WEB-032_Executed.ipynb) · [Results](results.json) · [Source provenance](provenance.json)

The inherited horizon relation fixes the energy-weighted count X = n_I M_(1/2), conditional on H_epsilon. It does not select the literal mode density or supply an independent Branch-A closure.

A conditional entropy–energy test rules out identifying the same native-gapped, positive canonical oscillators with both the full horizon entropy and the assigned floor energy. Retaining their half-quantum energies gives S <= 0.96242365 U/E_gap. In the bare floor-reference case, carrying the full horizon entropy requires at least 13.057 times the available floor energy. The all-state inequality includes correlations, squeezing and non-Gaussian states of the specified Hamiltonian.

The physical entropy/energy dictionary remains open. No replacement state, new cosmological fraction, observational fit or continuum gate closure is claimed.

![Conditional entropy–energy bound](01_horizon_entropy_energy_bound.png)

Reproduce from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python analysis/web/studies/IHD-WEB-032/build_notebook.py
```

The notebook contains code cells executed sequentially in CPython, captured stdout and the generated figure as a Markdown attachment. Seven symbolic identities, four Fock controls, thirty-two finite density-matrix controls and four multiplicity controls pass. The finite Fock cutoff checks do not regularize the continuum IHD spectrum. Full assumptions, conventions and numerical tolerances are in the report and results.

The original WEB-001–030 archive and its manifest are unchanged. This later study has its own file manifest.
