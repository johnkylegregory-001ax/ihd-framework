# WEB-039 — Coupling selection rules

Continuation of [WEB-038](../IHD-WEB-038/README.md), 17 December 2026, Pacific.

The inherited homogeneous spectrum has equal-energy mirror branches with different lapse couplings. An internally relaxing population response requires the coupling contrast to lie within an actual exchange component after all conserved directions are projected out. The frozen free quadratic action does not supply that exchange.

A declared positive quartic opposite-momentum pair interaction passes the frozen resonance and conditional momentum checks. Its current requires a fourth-order correlation. It is a candidate to develop, not a derived IHD coupling, thermalization rate or gravitational normalization.

| File | Purpose |
|---|---|
| [IHD-WEB-039_Coupling_Selection_Rules.md](IHD-WEB-039_Coupling_Selection_Rules.md) | Derivation, assumptions, executed results and next dynamical step |
| [IHD-WEB-039_Coupling_Selection_Rules.ipynb](IHD-WEB-039_Coupling_Selection_Rules.ipynb) | Actual sequential CPython cell outputs and individually embedded plots |
| [coupling_selection.py](coupling_selection.py) | Symbolic, derivative, graph, thermal and finite Fock checks |
| [build_notebook.py](build_notebook.py) | Executes the cells and rebuilds outputs, notebook and manifest |
| [results.json](results.json) | All verification summaries and open inputs |
| [native_vertex_controls.csv](native_vertex_controls.csv) | Fixed-label and moving-label lapse derivatives |
| [exchange_graph_controls.csv](exchange_graph_controls.csv) | Conserved directions and available response |
| [mirror_thermal_sweep.csv](mirror_thermal_sweep.csv) | Conditional per-pair thermal weight |
| [quartic_selection_controls.csv](quartic_selection_controls.csv) | Exact invariant-sector operator checks |
| [quartic_state_controls.csv](quartic_state_controls.csv) | Free-state silence and conditional interacting Gibbs response |
| [environment.json](environment.json) | Executed package versions |
| [provenance.json](provenance.json) | Input paths, immutable baseline and blob hashes |
| [Continuation_Record.md](Continuation_Record.md) | Decisions carried forward and next target |
| [manifest.json](manifest.json) | SHA-256 checksums of study files, excluding the manifest itself |

Individual figures for mobile viewing:

- [01_native_lapse_selection.png](01_native_lapse_selection.png)
- [02_mirror_population_weight.png](02_mirror_population_weight.png)

From this directory, run:

~~~bash
python build_notebook.py
~~~

Dependencies are NumPy, SciPy, SymPy and Matplotlib. The notebook builder uses local CPython to execute its real code cells; no Jupyter-kernel execution is claimed. Numerical values are scaled controls. Earlier studies and the accepted calibration are unchanged.

Prepared with OpenAI Codex assistance.
