# WEB-037 — State dependence and metric response

17 December 2026, Pacific · Finite continuation of WEB-036

The state protocol changes the metric response. Under the declared common spectral scaling, a re-equilibrated stationary Gibbs state adds the conserved covariance term

$$
R_{NN}^{\rm eq}-R_{NN}^{\rm iso}
=\mathfrak n_*TC_V[1-2s_X(1)]^2.
$$

The study derives the thermal free-energy source with the lapse-dependent local temperature, checks exact full covariance dynamics without a thermal reset, and separates pure dephasing from population relaxation. A signed excess heat capacity is not treated as a separate positive fluid or as proof of a dynamical ghost.

| File | Purpose |
|---|---|
| [IHD-WEB-037_State_Dependence_and_Metric_Response.md](IHD-WEB-037_State_Dependence_and_Metric_Response.md) | Full derivation, physical interpretation and open inputs |
| [IHD-WEB-037_State_Dependence_and_Metric_Response.ipynb](IHD-WEB-037_State_Dependence_and_Metric_Response.ipynb) | Executed notebook with actual CPython outputs and embedded figures |
| [state_metric_response.py](state_metric_response.py) | Scientific implementation and assertions |
| [build_notebook.py](build_notebook.py) | Execute the notebook's code cells in order and capture outputs |
| [results.json](results.json) | Detailed checks, full covariance snapshots and scope |
| [thermal_metric_controls.csv](thermal_metric_controls.csv) | 108 thermal source controls |
| [covariance_transport.csv](covariance_transport.csv) | Three state preparations, 161 times each |
| [temperature_sweep.csv](temperature_sweep.csv) | Complete versus reference-subtracted thermal response |
| [01_state_protocol_and_lapse_response.png](01_state_protocol_and_lapse_response.png) | State-protocol comparison |
| [02_full_covariance_response.png](02_full_covariance_response.png) | Covariance evolution versus independent finite steps |
| [Continuation_Record.md](Continuation_Record.md) | Decisions, inherited constraints and next target |
| [provenance.json](provenance.json) | Base commit and input identities |
| [environment.json](environment.json) | Actual execution versions |
| [manifest.json](manifest.json) | Byte sizes and SHA-256 hashes, excluding the manifest itself |

Nine symbolic identities, 108 finite-difference cases, 18 independent variance checks, 54 exact clock-locked checks and three full covariance trajectories pass. The maximum source-derivative residual is below 2.85e-9 in scaled units; the covariance transport comparison is below 2.02e-9.

From the repository root:

~~~bash
python analysis/web/studies/IHD-WEB-037/build_notebook.py
~~~

This executes the analysis and creates the notebook, tables, figures and manifest. It needs Python, NumPy, SciPy, SymPy and Matplotlib, plus WEB-033's adjacent source module. The recorded environment is in the linked JSON. Code cells run in a shared local CPython namespace, not a Jupyter kernel.

IHD's physical state, exchange kernel, metric law, mode density, independent amplitude and continuum PSD-8 remain open. No inherited state is recalibrated and no observed fraction is fitted.
