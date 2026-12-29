# Known issues

- **BHC-013 to 017:** line frequencies treat c³/GM as Hz and are too high, by 16.8 times at j = 0 and 11.8 times at j = 0.7. Details: [notebook review](framework/companion-notes/IHD_Notebook_Review_Key_Findings.pdf).
- **BHC-019:** the occupation law is not monotone for λ > 0. Same review.
- **RDN-006 to 008:** these set out designs. They do not contain results.
- **Layout:** notebooks and scripts were moved into this repository, and not all of them were run again here. Where `/path/to/ihd-workspace` or `/path/to/ihd-wrk` appears in the saved output of a notebook, it stands for the folder of the original run; no code reads it.
- **Jewel literature, Wolfram:** `run_all.sh` needs `common.py` and `jewel_config.json`, which are not included. The `.wl` files are complete as a record.
- **Jewel statistics tests:** without the project's `outputs/` and `data/` folders, which are not included, 155 tests pass, 24 are skipped and 19 fail.
- **Blinded Jewel results** are not included.
