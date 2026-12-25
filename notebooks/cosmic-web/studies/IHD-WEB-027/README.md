# IHD-WEB-027

One finite target: construct a coarse, covariant scalar-clock action reproducing the retained IHD cosmological stress, then derive its linear scalar metric source and identify the response coefficient left open by the background.

Read `IHD-WEB-027_Coarse_Action_and_Metric_Response.md`. It distinguishes reconstruction from prediction and gives the exact matching prescription. The scalar clock is a continuum variable; it is not identified with an internal information mode or a particle field. Shear is deferred.

With the packages in `requirements.txt`, run `python coarse_action.py` to reproduce the checks, background table, response-family table and figures. Run `python build_package.py` to execute the notebook, record the environment and rebuild the complete ZIP. Extract the full package before rerunning the notebook.

`ancestor/` contains the unchanged inherited active-theory background adapter. `inputs/` contains corrected WEB-026 and the earlier spatial-coupling analysis. `provenance.json` records their exact hashes. No frozen SOP calibration is changed.

The two PNGs are separate for phone viewing. The notebook includes actual executed outputs. No Mathematica execution, cluster amplitude, dark-matter replacement or lensing fit is claimed.
