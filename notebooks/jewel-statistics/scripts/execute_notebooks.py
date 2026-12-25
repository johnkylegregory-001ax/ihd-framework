#!/usr/bin/env python3
"""Execute Jewel notebooks in place so the .ipynb carries its own outputs.

Running cells in an editor proves things on screen; it does not necessarily
write the executed document back. This does, and reports which interpreter did
it, so a stored notebook can never be mistaken for a run it did not have.

Usage:
    python scripts/execute_notebooks.py                 # JWL_01..JWL_03
    python scripts/execute_notebooks.py JWL_04          # a specific one
    python scripts/execute_notebooks.py --check         # report only, no run
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK_DIR = ROOT / "notebooks"
DEFAULT = ["JWL_01", "JWL_02", "JWL_03"]


def resolve(prefixes: list[str]) -> list[Path]:
    out = []
    for prefix in prefixes:
        matches = sorted(NOTEBOOK_DIR.glob(f"{prefix}*.ipynb"))
        if not matches:
            sys.exit(f"no notebook matching {prefix}*.ipynb in {NOTEBOOK_DIR}")
        out.extend(matches)
    return out


def describe(path: Path) -> dict:
    nb = json.loads(path.read_text())
    code = [c for c in nb["cells"] if c["cell_type"] == "code"]
    errors = [o for c in code for o in c.get("outputs", []) if o.get("output_type") == "error"]
    return {
        "cells": len(code),
        # executed, not merely "has outputs": a cell whose last statement is an
        # assignment or an import legitimately produces no output, so counting
        # outputs understates the run. execution_count is the honest measure.
        "executed": sum(1 for c in code if c.get("execution_count") is not None),
        "errors": len(errors),
        "python": nb["metadata"].get("language_info", {}).get("version", "never executed"),
    }


def report(paths: list[Path], header: str) -> None:
    print(f"\n{header}")
    print(f"  {'notebook':<46} {'executed':>9}  {'errors':>6}  interpreter")
    print("  " + "-" * 84)
    for p in paths:
        d = describe(p)
        print(f"  {p.name:<46} {d['executed']:>4}/{d['cells']:<4} {d['errors']:>6}  {d['python']}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("notebooks", nargs="*", default=DEFAULT)
    ap.add_argument("--check", action="store_true", help="report state without executing")
    ap.add_argument("--timeout", type=int, default=1800)
    args = ap.parse_args()

    paths = resolve(args.notebooks or DEFAULT)
    report(paths, "Before:")
    if args.check:
        return 0

    try:
        import nbformat
        from nbclient import NotebookClient
    except ImportError:
        sys.exit(
            "nbformat/nbclient missing. Install the notebook extra:\n"
            '    python -m pip install -e ".[dev,notebooks]"'
        )

    print(f"\nExecuting with {platform.python_implementation()} {platform.python_version()}"
          f"\n  ({sys.executable})\n")

    failed = []
    for path in paths:
        started = time.time()
        print(f"  running {path.name}")
        try:
            nb = nbformat.read(path, as_version=4)
            NotebookClient(
                nb,
                timeout=args.timeout,
                kernel_name="python3",
                resources={"metadata": {"path": str(NOTEBOOK_DIR)}},
            ).execute()
            nbformat.write(nb, path)
            print(f"    ok  ({time.time() - started:5.1f} s)")
        except Exception as exc:  # noqa: BLE001 - report and continue
            failed.append(path.name)
            print(f"    FAILED ({time.time() - started:5.1f} s)\n      {type(exc).__name__}: {exc}")

    report(paths, "After:")

    log_dir = ROOT / "outputs" / "logs"
    if log_dir.is_dir():
        print("\nValidation logs:")
        for log in sorted(log_dir.glob("*.json")):
            data = json.loads(log.read_text())
            # some emitters write a LIST of rows rather than a record object;
            # .get on those raised AttributeError and killed the runner after a
            # successful execution, which made a clean run look like a failure.
            status = data.get("validation_passed") if isinstance(data, dict) else "n/a (list)"
            print(f"  {log.name:<44} validation_passed = {status}")

    if failed:
        print(f"\nFAILED: {', '.join(failed)}")
        return 1
    print("\nAll requested notebooks executed and written back in place.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
