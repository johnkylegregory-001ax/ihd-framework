"""Execute and validate all DESI–Euclid paper notebooks without network access.

Source: Literature/DESI_Euclid_2026/10_NOTEBOOK_ATTACHMENTS, IHD Rev 15.4.
Run with a Python environment containing nbformat, nbclient, ipykernel, numpy,
scipy, pandas, matplotlib: python analysis/desi/run_literature_notebooks.py.
The common Jupyter kernel is reused to avoid repeated scientific-library loads.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import nbformat
from jupyter_client import AsyncKernelManager
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "Literature/DESI_Euclid_2026"
FOLDERS = ARCHIVE / "10_NOTEBOOK_ATTACHMENTS"
KERNEL = "ihd-rdn-psd"  # Installed local Python kernel with the stated dependencies.


def main() -> None:
    paths = sorted(FOLDERS.glob("*/*.ipynb"))
    km = AsyncKernelManager(kernel_name=KERNEL)
    outcomes = []
    try:
        for path in paths:
            start = time.monotonic()
            notebook = nbformat.read(path, as_version=4)
            nbformat.validate(notebook)
            try:
                client = NotebookClient(notebook, timeout=240, kernel_name=KERNEL,
                                        km=km, resources={"metadata": {"path": str(path.parent)}})
                client.execute()
                nbformat.validate(notebook)
                nbformat.write(notebook, path)
                result_path = path.with_name(path.stem + "_results.json")
                result = json.loads(result_path.read_text())
                if result["source"]["status"] != "PASS":
                    raise RuntimeError("Source checksum gate did not pass")
                outcome = {"notebook": str(path.relative_to(ROOT)), "status": "PASS",
                           "seconds": round(time.monotonic() - start, 2),
                           "result": str(result_path.relative_to(ROOT)), "gates": result["gates"]}
            except Exception as exc:
                outcome = {"notebook": str(path.relative_to(ROOT)), "status": "FAIL",
                           "seconds": round(time.monotonic() - start, 2),
                           "error": f"{type(exc).__name__}: {exc}"}
            outcomes.append(outcome)
            print(outcome["status"], path.name, outcome.get("error", ""), flush=True)
    finally:
        import asyncio
        if km.has_kernel:
            asyncio.run(km.shutdown_kernel(now=True))
    report = {"notebooks": len(paths), "executed_pass": sum(x["status"] == "PASS" for x in outcomes),
              "executed_fail": sum(x["status"] == "FAIL" for x in outcomes), "outcomes": outcomes}
    (ARCHIVE / "00_MANIFEST/NOTEBOOK_VALIDATION.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Validated", report["executed_pass"], "of", len(paths), flush=True)
    if report["executed_fail"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
