# WEB-038 — Coarse energy exchange and coupling

17 December 2026, Pacific · Continuation of WEB-037

The coupling force and compensating driver energy close the coarse exchange budget. Internal redistribution is then constrained by conservation: only the part of the metric vertex outside the conserved total-energy direction can obtain the added population response.

For two declared positive thermal sectors,

$$
\Delta\chi_{NN}(\omega)=
T\frac{C_RC_U}{C_R+C_U}(d_R-d_U)^2
\frac{\Gamma_{\rm ex}}{\Gamma_{\rm ex}-i\omega}.
$$

Identical lapse couplings give zero in this homogeneous population channel. Other metric contacts, coherent response and spatial transport are separate contributions.

| File | Contents |
|---|---|
| [IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.md](IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.md) | Derivation, source accounting, conserved projection and limitations |
| [IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.ipynb](IHD-WEB-038_Coarse_Energy_Exchange_and_Coupling.ipynb) | Executed notebook and embedded figures |
| [coarse_exchange_coupling.py](coarse_exchange_coupling.py) | Scientific implementation and checks |
| [build_notebook.py](build_notebook.py) | Sequential CPython execution and notebook/manifest generation |
| [results.json](results.json) | Results, full covariance snapshots and open inputs |
| [fixed_volume_energy_budget.csv](fixed_volume_energy_budget.csv) | Complete conservative energy budget |
| [expanding_energy_budget.csv](expanding_energy_budget.csv) | Metric stress and exchange on a prescribed expanding geometry |
| [continuity_controls.csv](continuity_controls.csv) | Independent time-derivative checks |
| [coupling_force_controls.csv](coupling_force_controls.csv) | Full force versus finite coupling variations |
| [conserved_population_controls.csv](conserved_population_controls.csv) | Constant-entropy state checks |
| [metric_exchange_response.csv](metric_exchange_response.csv) | Frequency response with and without coupling differences |
| [01_coarse_energy_budget.png](01_coarse_energy_budget.png) | Individual energy-budget figure |
| [02_conserved_metric_response.png](02_conserved_metric_response.png) | Individual response figure |
| [Continuation_Record.md](Continuation_Record.md) | Scope and next physical target |
| [provenance.json](provenance.json) | Repository base, input hashes and sources |
| [environment.json](environment.json) | Execution environment |
| [manifest.json](manifest.json) | SHA-256 and byte sizes of study files |

From the repository root:

~~~bash
python analysis/web/studies/IHD-WEB-038/build_notebook.py
~~~

Dependencies are Python, NumPy, SciPy, SymPy and Matplotlib. The notebook's displayed cells are executed in order in local CPython; no Jupyter kernel is used.

Seven symbolic identities, 24 force checks, 122 independent continuity checks, 24 constant-entropy susceptibility controls and the forced exchange response pass. The controls neither fit a cosmological abundance nor determine IHD's native coupling or irreversible rate.
