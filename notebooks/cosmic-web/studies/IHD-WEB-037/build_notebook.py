"""Run WEB-037 cells in a local CPython namespace and capture actual outputs.

This is an explicit sequential-Python executor, not a Jupyter kernel. It stops
on any failed assertion. Figure attachments are created after the analysis run.
"""
from pathlib import Path
import base64
import contextlib
import hashlib
import io
import json
import platform

HERE = Path(__file__).resolve().parent
STEM = "IHD-WEB-037_State_Dependence_and_Metric_Response"


def markdown(source, attachments=None):
    cell = {"cell_type": "markdown", "metadata": {}, "source": source.splitlines(True)}
    if attachments:
        cell["attachments"] = attachments
    return cell


def execute(source, count, namespace):
    output = io.StringIO()
    with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
        exec(compile(source, f"WEB-037-cell-{count}", "exec"), namespace)
    return {
        "cell_type": "code", "metadata": {}, "source": source.splitlines(True),
        "execution_count": count,
        "outputs": [{"output_type": "stream", "name": "stdout",
                     "text": output.getvalue().splitlines(True)}]
    }


def main():
    cells = [markdown(
        "# WEB-037 executed calculation\n\n"
        "State dependence of the metric response, 17 December 2026 (Pacific).\n\n"
        "The following three code cells were actually executed in order in a "
        "shared local CPython namespace. No Jupyter kernel was used. The full "
        "derivation and embedded figures follow the captured outputs. "
        "Thermal equilibrium is a declared comparison, not a reset of the "
        "inherited IHD state.\n"
    )]
    sources = [
        """from pathlib import Path
import importlib.util
import json

candidates = [Path.cwd(), Path.cwd() / "analysis/web/studies/IHD-WEB-037"]
study = next((p for p in candidates if (p / "state_metric_response.py").is_file()), None)
if study is None:
    raise RuntimeError("Run from the repository root or WEB-037 directory")
spec = importlib.util.spec_from_file_location("web037", study / "state_metric_response.py")
web037 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(web037)
print("Loaded WEB-037 and its adjacent WEB-033 dependency.")
""",
        """results = web037.main()
""",
        """print("Full-matrix stationary variance check:")
print(max(row["error"] for row in results["stationary_variance_controls"]))
print()
print("Baseline lapse responses, a=-0.1, b=-0.02:")
for row in results["thermal_controls"]:
    if row["model"] == 0 and row["a"] == -0.1 and row["b"] == -0.02:
        keys = ("sector", "T", "E", "C", "R_lapse_isolated_static", "R_lapse_equilibrium")
        print(json.dumps({key: row[key] for key in keys}))
print()
print("Unresolved physical inputs:")
for item in results["open_inputs"]:
    print("- " + item)
"""
    ]
    namespace = {"__name__": "__notebook__"}
    # A temporary working-directory change makes the same cells reproducible
    # whether this builder was launched from the repository root or elsewhere.
    import os
    previous = Path.cwd()
    try:
        os.chdir(HERE)
        for number, source in enumerate(sources, start=1):
            cells.append(execute(source, number, namespace))
    finally:
        os.chdir(previous)
    report = (HERE / f"{STEM}.md").read_text()
    attachments = {}
    for filename in ("01_state_protocol_and_lapse_response.png",
                     "02_full_covariance_response.png"):
        attachments[filename] = {
            "image/png": base64.b64encode((HERE / filename).read_bytes()).decode("ascii")
        }
        report = report.replace(f"]({filename})", f"](attachment:{filename})")
    cells.append(markdown(report, attachments))
    notebook = {
        "nbformat": 4, "nbformat_minor": 5, "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": platform.python_version()},
            "execution_provenance": {
                "method": "Sequential local CPython exec of the displayed code cells",
                "jupyter_kernel_used": False,
                "date_pacific": "2026-12-17",
                "cell_count": len(sources),
                "outputs": "Captured from actual execution; failures propagate",
                "dependencies": "environment.json"
            }
        }
    }
    for number, cell in enumerate(cells, start=1):
        cell["id"] = f"web037-{number:02d}"
    destination = HERE / f"{STEM}.ipynb"
    destination.write_text(json.dumps(notebook, indent=2, ensure_ascii=False) + "\n")
    entries = []
    for path in sorted(HERE.iterdir()):
        if path.is_file() and path.name != "manifest.json":
            data = path.read_bytes()
            entries.append({"path": path.name, "bytes": len(data),
                            "sha256": hashlib.sha256(data).hexdigest()})
    (HERE / "manifest.json").write_text(json.dumps({
        "study": "IHD-WEB-037", "date_pacific": "2026-12-17",
        "excludes": ["manifest.json", "__pycache__/"],
        "files": entries
    }, indent=2) + "\n")
    print(json.dumps({"notebook": destination.name, "executed_code_cells": len(sources),
                      "embedded_figures": len(attachments), "manifest_files": len(entries)}))


if __name__ == "__main__":
    main()
