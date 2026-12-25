# IHD-WEB-033 — Coarse state, bath normalization and metric energy

13 December 2026 (Pacific). Continuation of WEB-032; one finite equilibrium/source-normalization study.

[Full derivation](IHD-WEB-033_Coarse_State_and_Metric_Energy.md) · [Executed notebook](IHD-WEB-033_Executed.ipynb) · [Results](results.json) · [Source provenance](provenance.json)

The inherited Revision 16.1 bath-induced ground shift is recovered from one Gaussian determinant. Its partition ratio supplies the scalar normalization absent from a normalized reduced state. The calculation distinguishes retained-state entropy, excess thermodynamic entropy and metric energy, preserving the full covariance and reference contribution.

The finite coupled control has bare oscillator energy 0.61491869, interaction energy −0.16770510 and bath energy change +0.22983739, summing to excess energy 0.67705098. At zero temperature its reduced-state entropy is 0.31464620 nats while its excess thermodynamic entropy is zero. These are scaled controls, not cosmological predictions.

The metric audit retains counterterms and contacts. A constant-coefficient action term proportional to expansion is a boundary term with no bulk stress; a constant volume term gives vacuum-form stress but does not determine its amplitude or the missing compression coefficient.

Physical IHD bath/metric coupling, mode measure, friction normalization, causal response and continuum convergence remain open. The WEB-032 bound is preserved for its stated positive bare Hamiltonian.

![Energy accounting](01_energy_dictionary.png)

![Entropy accounting](02_entropy_dictionary.png)

Reproduce from the repository root:

```bash
OPENBLAS_NUM_THREADS=1 python analysis/web/studies/IHD-WEB-033/build_notebook.py
```

Nine symbolic identities, 25 thermal-state controls, 24 finite baths, six determinant sums and 12 source-variation cases pass. The notebook contains cells actually executed sequentially in CPython, captured output and embedded figures. The original revisions and frozen WEB-001–030 archive are unchanged.
