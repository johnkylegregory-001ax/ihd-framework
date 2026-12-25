#!/usr/bin/env bash
# Run the Jewel Python track: notebooks JWL_01..JWL_03, then the test suite.
#
#   ./scripts/run_python_track.sh            # notebooks 01-03 then pytest
#   ./scripts/run_python_track.sh --check    # report state, execute nothing
#
# Uses the project venv if it exists, so the stored notebooks carry the
# interpreter the project actually targets.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

if [ -x ".venv/bin/python" ]; then
  PY=".venv/bin/python"
else
  PY="$(command -v python3)"
  echo "note: .venv/bin/python not found, falling back to $PY"
  echo "      create it with:  python3 -m venv .venv && .venv/bin/python -m pip install -e \".[dev,notebooks]\""
fi

echo "=== Jewel Python track ==="
echo "interpreter: $("$PY" -c 'import sys,platform; print(platform.python_version(), sys.executable)')"

"$PY" scripts/execute_notebooks.py "$@"

if [ "${1:-}" != "--check" ]; then
  echo
  echo "=== test suite ==="
  "$PY" -m pytest -q --deselect tests/test_wolfram_kernel_smoke.py
fi
