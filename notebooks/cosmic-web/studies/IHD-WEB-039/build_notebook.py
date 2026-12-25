"""Execute WEB-039 notebook cells in local CPython and rebuild its manifest."""
from pathlib import Path
import base64
from contextlib import redirect_stdout, redirect_stderr
import hashlib
import io
import json
import os
import platform
import time

HERE = Path(__file__).resolve().parent
TITLE = "IHD-WEB-039_Coupling_Selection_Rules"


def markdown(text, attachments=None):
    cell = {"cell_type": "markdown", "metadata": {}, "source": text.splitlines(True)}
    if attachments:
        cell["attachments"] = attachments
    return cell


def main():
    os.chdir(HERE)
    cells = [markdown(
        "# WEB-039 — Coupling selection rules\n\n"
        "Executed 17 December 2026, Pacific. These cells were actually evaluated "
        "sequentially in local CPython with a shared namespace. A Jupyter kernel "
        "was not used. The source tests declared finite/scaled controls; it does "
        "not establish a native interaction strength or relaxation rate.\n"
    )]
    sources = [
        "from pathlib import Path\n"
        "import importlib.util, json, platform\n"
        "study = Path.cwd()\n"
        "spec = importlib.util.spec_from_file_location('web039', study / 'coupling_selection.py')\n"
        "module = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(module)\n"
        "print('Execution: sequential local CPython', platform.python_version())\n"
        "print('Jupyter kernel used: False')\n",
        "results = module.main()\n",
        "assert len(results['graph_summary']['native_d']) == 4\n"
        "assert all(row['fourth_moment_current_identity_error'] < 1e-12\n"
        "           for row in results['quartic_controls'])\n"
        "print('Native mirror coefficients:', results['graph_summary']['native_d'])\n"
        "print('Quartic fourth-moment current identity: passed in all three sectors')\n"
        "print('Open inputs:')\n"
        "for item in results['open_inputs']:\n"
        "    print('-', item)\n",
    ]
    namespace = {"__name__": "__web039_cells__"}
    durations = []
    for index, source in enumerate(sources, 1):
        buffer = io.StringIO()
        start = time.perf_counter()
        with redirect_stdout(buffer), redirect_stderr(buffer):
            exec(compile(source, f"<WEB-039 cell {index}>", "exec"), namespace)
        durations.append(time.perf_counter() - start)
        output = buffer.getvalue()
        cells.append({
            "cell_type": "code", "execution_count": index,
            "metadata": {"execution_engine": "local CPython"},
            "source": source.splitlines(True),
            "outputs": [{"output_type": "stream", "name": "stdout",
                         "text": output.splitlines(True)}] if output else [],
        })
    report = (HERE / (TITLE + ".md")).read_text()
    attachments = {}
    for name in ("01_native_lapse_selection.png", "02_mirror_population_weight.png"):
        report = report.replace("(" + name + ")", "(attachment:" + name + ")")
        attachments[name] = {"image/png": base64.b64encode((HERE / name).read_bytes()).decode()}
    cells.append(markdown(report, attachments))
    notebook = {
        "nbformat": 4, "nbformat_minor": 5, "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": platform.python_version()},
            "execution_record": {
                "engine": "local CPython exec(compile(...)) with shared namespace",
                "jupyter_kernel_used": False, "date_pacific": "2026-12-17",
                "executed_code_cells": len(sources), "errors": 0,
                "cell_wall_seconds": durations,
            },
        },
    }
    for index, cell in enumerate(cells):
        cell["id"] = f"web039-{index:02d}"
    (HERE / (TITLE + ".ipynb")).write_text(json.dumps(notebook, indent=1, ensure_ascii=False) + "\n")
    files = []
    for path in sorted(HERE.iterdir()):
        if path.is_file() and path.name != "manifest.json":
            data = path.read_bytes()
            files.append({"path": path.name, "bytes": len(data),
                          "sha256": hashlib.sha256(data).hexdigest()})
    (HERE / "manifest.json").write_text(json.dumps({
        "study": "IHD-WEB-039", "date_pacific": "2026-12-17",
        "excludes": ["manifest.json", "__pycache__/"], "files": files,
    }, indent=2) + "\n")
    print(json.dumps({
        "executed_code_cells": len(sources), "attachments": list(attachments),
        "manifest_files": len(files), "jupyter_kernel_used": False,
        "checks": {
            "symbolic": len(namespace["results"]["symbolic_residuals"]),
            "max_native_vertex_error": namespace["results"]["max_native_vertex_error"],
            "max_current_identity_error": max(
                r["fourth_moment_current_identity_error"]
                for r in namespace["results"]["quartic_controls"]),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
