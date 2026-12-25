#!/usr/bin/env bash
# Headless runner for the Jewel Mathematica supplements (no notebook front end needed).
#
#   ./run_all.sh                 run every supplement, rebuild notebooks and reports
#   ./run_all.sh JWL-REF-000 ... run only the named supplements
#
# Every wolframscript run goes through common.wolfram(): its own session, killed with all its
# children past the memory cap in jewel_config.json (a runaway kernel cannot take the machine down).
# Exit status is nonzero if any script fails to run or reports FAIL; UNRESOLVED is not a failure.
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY=/path/to/ihd-wrk/.cache/ihd-rdn-venv/bin/python
LOGS="$HERE/../12_WEEKLY_UPDATES/supplement_logs"; mkdir -p "$LOGS"

if (($#)); then ids=("$@"); else ids=($(cd "$HERE" && ls -d JWL-*/ | tr -d /)); fi
fail=0
for id in "${ids[@]}"; do
  script="$HERE/$id/$id.wl"
  [[ -f "$script" ]] || { echo "$id: no script" >&2; fail=1; continue; }
  rm -f "$HERE/$id/results.json" "$HERE/$id/verification_report.md"   # a stale report can never pass
  run=$("$PY" -c "import sys, json; sys.path.insert(0, '$HERE/..'); import common; from pathlib import Path; \
print(json.dumps(common.wolfram(Path('$script'), Path('$LOGS/$id.log'))))")
  status=$(grep -o "Overall validation status: \*\*[A-Z]*\*\*" "$HERE/$id/verification_report.md" 2>/dev/null | tr -d '*' | awk '{print $NF}')
  printf "%-28s %-11s %s\n" "$id" "${status:-NO_REPORT}" "$run"
  if [[ "$status" == FAIL || -z "$status" ]] || ! grep -q '"status": "PASS"' <<<"$run"; then fail=1; tail -20 "$LOGS/$id.log" >&2; fi
done

echo "== Notebooks"
"$PY" "$HERE/tools/build_notebooks.py" >/dev/null && wolframscript -file "$HERE/tools/check_notebooks.wl" | tail -1 || fail=1
"$PY" "$HERE/tools/build_reports.py" || fail=1
exit $fail
