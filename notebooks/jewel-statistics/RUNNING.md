# Running the Jewel notebooks from a terminal

Two tracks, one command each. Both write their results to disk, so a run always
leaves evidence it happened.

Open a terminal and go to this folder in your copy of the repository:

```bash
cd ihd-framework/notebooks/jewel-statistics
```

---

## Python track — `JWL_01` … `JWL_04`

```bash
./scripts/run_python_track.sh
```

That executes the first three notebooks **in place** (so the `.ipynb` on disk
carries its own outputs), prints the validation logs, and runs the test suite.
`JWL_04` is a separate blind Gate 4 crossing and should be run explicitly.

Useful variants:

```bash
./scripts/run_python_track.sh --check      # report state, execute nothing
.venv/bin/python scripts/execute_notebooks.py JWL_03      # one notebook
.venv/bin/python scripts/execute_notebooks.py JWL_04      # blind Gate 4 fit
.venv/bin/python scripts/execute_notebooks.py JWL_01 JWL_02 JWL_03 JWL_04
```

The report tells you which interpreter last executed each notebook:

```
  notebook                                        executed  errors  interpreter
  ------------------------------------------------------------------------------
  JWL_01_Data_Ingest_and_Audit.ipynb                7/7         0  3.14.6
  JWL_02_BE_FD_Endpoint_Reproduction.ipynb          5/5         0  3.14.6
  JWL_03_Haldane_Wu_Recovery.ipynb                  5/5         0  3.14.6
```

If a row shows a version other than your venv's, that notebook was not run by
this project's interpreter — which is exactly how the earlier confusion showed
up. `executed` counts cells with an execution count, not cells with visible
output, because an import cell legitimately prints nothing.

**First time, or if the venv is missing:**

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -e ".[dev,notebooks]"
```

The runner falls back to the system `python3` and says so if `.venv` is absent.
Don't leave it there — the stored notebooks should carry the interpreter the
project targets.

---

## JWL_04A — dressed accessibility action

Python first, Mathematica second: `M04A` reads the Python record and stops if it
is absent.

```bash
.venv/bin/python scripts/execute_notebooks.py JWL_04A_Dressed_Accessibility_Action
wolframscript -file mathematica/scripts/JWL_M04A_emit_record.wl
```

Python writes `outputs/tables/JWL_04A_*.csv` and
`outputs/logs/JWL_04A_validation_ledger.json`; Mathematica writes
`outputs/mathematica/JWL_M04A/`. Both are stamped **blind status OPEN** —
authored after exposure E4, so no result off them is blind. `Fig3b2` stays sealed.

From the Wolfram front end instead: open
`mathematica/notebooks/JWL_M04A_Dressed_Accessibility_Action.nb` and evaluate all
cells; the last section calls the same emitter.

---

## Mathematica track — `JWL_M01` … `JWL_M04`

```bash
wolframscript -file mathematica/scripts/run_M01_to_M03.wl
```

Expect a numbered stage line per notebook and, at the end, the files written
under `outputs/mathematica/`. One at a time:

```bash
wolframscript -file mathematica/scripts/JWL_M01_emit_record.wl
wolframscript -file mathematica/scripts/JWL_M02_emit_record.wl
wolframscript -file mathematica/scripts/JWL_M03_emit_record.wl
wolframscript -file mathematica/scripts/JWL_M04_emit_record.wl
```

`JWL_M04` depends on the hashed Python `JWL_04` result, so run it only after
`outputs/fits/JWL_04_blind_fit.json` and `.sha256` exist.

If `wolframscript` isn't on your PATH:

```bash
/Applications/Mathematica.app/Contents/MacOS/wolframscript -file mathematica/scripts/run_M01_to_M03.wl
```

**From the Wolfram front end instead** — the notebooks now emit on their own.
Open `JWL_M01_Definitions_and_Endpoint_Proofs.nb` and evaluate all cells; the
new final section calls the emitter and writes the same files a headless run
would. Or from any notebook:

```wolfram
SetDirectory["ihd-framework/notebooks/jewel-statistics"];   (* the full path of this folder in your copy *)
Get["mathematica/scripts/run_M01_to_M03.wl"]
```

---

## Confirming a run actually happened

```bash
ls -la outputs/mathematica/*/          # M01, M02, M03 records
ls -la outputs/logs/                   # JWL_02, JWL_03 validation
.venv/bin/python -m pytest -q --deselect tests/test_wolfram_kernel_smoke.py
```

The suite validates whatever is present and skips what has not been run, so the
skip lines tell you what is still outstanding:

```
SKIPPED  JWL_M01 has not been run. wolframscript -file mathematica/scripts/run_M01_to_M03.wl
```

If an emitter aborts it writes `outputs/mathematica/<id>/<id>_STATUS.txt` naming
the failing stage, and `test_no_emitter_left_a_failure_status` fails until that
file is gone. A silent no-output run is no longer possible on either track.

---

## What was wrong before

| | |
|---|---|
| The `M01`–`M03` notebooks resolved the project root with `NotebookDirectory[]` | Empty outside the front end, so they could not run headless at all |
| None of `M01`–`M03` contained an `Export` | Running them proved results on screen and wrote nothing. `M02`/`M03` records on disk came from somewhere else, not from the notebooks |
| A failed run left nothing behind | No way to tell "never ran" from "ran and failed" |
| Executing cells in an editor need not write the `.ipynb` back | A notebook could look re-run while the stored document was untouched |

All four are addressed: robust root resolution shared through
`mathematica/scripts/JewelRunner.wl`, an emitter per notebook that both the
front end and `wolframscript` invoke, a `_STATUS.txt` on abort, and an in-place
executor for the Python side.
