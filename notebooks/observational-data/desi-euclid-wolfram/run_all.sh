#!/usr/bin/env bash
# Headless runner for the IHD Mathematica supplements (no notebook front end needed).
#
#   ./run_all.sh                 refresh the Python reference, run every supplement, rebuild notebooks
#   ./run_all.sh IHD-LYA-008 ... run only the named supplements
#   SKIP_PYTHON=1 ./run_all.sh   reuse the existing python_reference/python_reference.json
#
# Each supplement writes results.json, verification_report.md and figures/ into its own folder.
# Exit status is nonzero if any script fails to run or reports FAIL; UNRESOLVED is not a failure.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
command -v wolframscript >/dev/null || { echo "wolframscript not found" >&2; exit 2; }

if [[ "${SKIP_PYTHON:-0}" != 1 ]]; then
  echo "== Python reference"
  (cd "$ROOT" && uv run python "$HERE/python_reference/python_reference.py") || { echo "Python reference failed" >&2; exit 2; }
fi

if (($#)); then ids=("$@"); else ids=($(cd "$HERE" && ls -d IHD-*/ | tr -d /)); fi
fail=0
for id in "${ids[@]}"; do
  script="$HERE/$id/$id.wl"
  [[ -f "$script" ]] || { echo "$id: no script" >&2; fail=1; continue; }
  start=$SECONDS
  out=$(wolframscript -file "$script" 2>&1); rc=$?
  status=$(grep -o "Overall validation status: \*\*[A-Z]*\*\*" "$HERE/$id/verification_report.md" 2>/dev/null | tr -d '*' | awk '{print $NF}')
  printf "%-12s %-11s %4ds  %s\n" "$id" "${status:-NO_REPORT}" $((SECONDS - start)) "$(echo "$out" | grep -- "->" | tail -1)"
  if ((rc != 0)) || [[ "$status" == FAIL || -z "$status" ]]; then fail=1; echo "$out" | tail -20 >&2; fi
done

echo "== Notebooks"
python3 "$HERE/tools/build_notebooks.py" >/dev/null && wolframscript -file "$HERE/tools/check_notebooks.wl" | tail -1 || fail=1
python3 "$HERE/tools/build_reports.py" || fail=1
exit $fail
