"""Execute WEB-032 cells in CPython and save their actual outputs and manifest."""
from pathlib import Path
import base64
import contextlib
import hashlib
import io
import json
import os
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.chdir(HERE)


def markdown(text, cell_id, attachments=None):
    cell = {"cell_type": "markdown", "id": cell_id, "metadata": {}, "source": text.splitlines(keepends=True)}
    if attachments is not None:
        cell["attachments"] = attachments
    return cell


cells = [markdown(r'''# IHD-WEB-032: horizon information and spectral normalization

The inherited horizon count fixes $X=n_I M_{1/2}$ conditional on the floor scale. Substitution into Branch A is an identity, not a new normalization.

We then test an additional hypothesis: the same positive canonical oscillators carry both the full horizon entropy and the floor energy. For a finite fixed set of normal modes with energies $E_j\ge E_{\rm gap}>0$ and retained $+1/2$ reference energies,

$$S(\rho)\le\frac{2\operatorname{asinh}(1/2)}{E_{\rm gap}}U.$$

This excludes the joint identification for the native-gapped floor-reference spectrum. It does not exclude IHD or determine a replacement state. Physical mode density, metric energy and continuum convergence remain open.

The displayed code cells are executed sequentially in CPython by `build_notebook.py`; stdout is captured from that execution. This is not a claim of execution by a Jupyter kernel. See `IHD-WEB-032_Horizon_Normalization.md` for the complete proof and the inherited conventions.
''', "intro")]
sources = [
'''from horizon_normalization import main
results = main()
''',
'''import json
checks = results["density_matrix_controls"]
summary = {
    "symbolic_residuals": results["symbolic_residuals"],
    "all_state_bound_certificate_controls": {
        key: value for key, value in checks.items() if key != "rows"
    },
    "multiplicity_controls": results["multiplicity_controls"],
    "normalization_status": results["normalization_status"]
}
print(json.dumps(summary, indent=2))
''',
'''print("Necessary condition for the joint entropy/energy dictionary:")
print(f"E_gap/E0 <= {results['critical_values']['necessary_gap_over_E0_max']:.12f}")
for row in results["floor_reference_gap_controls"]:
    print(row["branch"])
    print(f"  maximum horizon entropy fraction: {row['max_horizon_entropy_fraction_at_floor_energy']:.12f}")
    print(f"  minimum energy / floor energy: {row['minimum_energy_over_floor_energy']:.12f}")
print("These are conditional bounds, not observed cosmological fractions.")
''',
]
namespace = {"__name__": "__main__"}
for number, source in enumerate(sources, 1):
    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        exec(compile(source, f"WEB032-cell-{number}", "exec"), namespace)
    cells.append({"cell_type": "code", "id": f"compute-{number}", "metadata": {},
                  "source": source.splitlines(keepends=True), "execution_count": number,
                  "outputs": [{"output_type": "stream", "name": "stdout", "text": stream.getvalue().splitlines(keepends=True)}]})
png = base64.b64encode((HERE / "01_horizon_entropy_energy_bound.png").read_bytes()).decode()
cells.append(markdown('''## Conditional comparison

![Horizon entropy and energy compatibility](attachment:horizon-entropy-energy-bound.png)

The colored bars are lower bounds on oscillator energy needed to carry the full inherited horizon entropy, with the half-quantum reference retained. The gray bar is the available floor energy under the tested dictionary. The comparison is at the floor's own reference, H = H_epsilon; it is not a fit to today's total H.

The next physical input is the map between boundary information, coarse-state entropy and metric energy. Adjusting occupation or mode count alone cannot evade the proved bound for the stated Hamiltonian.
''', "figure", {"horizon-entropy-energy-bound.png": {"image/png": png}}))
notebook = {"cells": cells, "metadata": {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": sys.version.split()[0]},
    "execution_method": "Sequential CPython cells; real stdout; Markdown figure attachment"},
    "nbformat": 4, "nbformat_minor": 5}
(HERE / "IHD-WEB-032_Executed.ipynb").write_text(json.dumps(notebook, indent=1, ensure_ascii=False) + "\n")
files = [p for p in sorted(HERE.rglob("*")) if p.is_file() and p.name != "manifest.json" and "__pycache__" not in p.parts]
manifest = {"study": "IHD-WEB-032", "date": "2026-12-13", "files": [
    {"path": str(p.relative_to(HERE)), "bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
    for p in files]}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(json.dumps({"executed_cells": len(sources), "files_in_manifest": len(files),
                  "notebook": "IHD-WEB-032_Executed.ipynb", "figure_embedded_as_markdown_attachment": True}))
