(* JWL_M02 emitter -- interior corridor proofs plus the smoke grid. *)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M02";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

ClearAll[x, w, g, residual];
residual = g*Log[w] + (1 - g)*Log[1 + w] - x;
monotoneCheck = FullSimplify[D[residual, w] > 0,
   Assumptions -> {w > 0, 0 < g < 1, Element[x, Reals]}];
boundCheck = FullSimplify[0 < HaldaneWuOccupationFromW[w, g] < 1/g,
   Assumptions -> {w > 0, 0 < g < 1}];
If[! (TrueQ[monotoneCheck] && TrueQ[boundCheck]),
  JewelRunner`JewelFail[id, 2, "corridor proof failed: monotone -> " <> ToString[monotoneCheck] <>
    ", bound -> " <> ToString[boundCheck]]];
JewelRunner`JewelStage[2, "monotone = ", TrueQ[monotoneCheck], ", bound = ", TrueQ[boundCheck]];

xs = {0.25, 1, 2, 5};
gs = {0, 0.25, 0.5, 0.75, 1};
grid = Flatten[Table[{xx, gg, HaldaneWuNumericOccupation[xx, gg]}, {xx, xs}, {gg, gs}], 1];
If[! AllTrue[grid[[All, 3]], NumericQ],
  JewelRunner`JewelFail[id, 3, "smoke grid produced nonnumeric values"]];
JewelRunner`JewelStage[3, "smoke grid: ", Length[grid], " rows, all numeric"];

outDir = JewelRunner`JewelOutDir[id];
Export[FileNameJoin[{outDir, "JWL_M02_corridor_smoke_grid.csv"}],
  Prepend[grid, {"x", "g", "n"}], "CSV"];
JewelRunner`JewelStage[4, "wrote JWL_M02_corridor_smoke_grid.csv"];

record = <|
  "record_stem" -> "corridor_validation",
  "notebook" -> "JWL_M02_Haldane_Wu_Corridor_Proofs.nb",
  "stage" -> "mathematica_corridor_proof",
  "emitter" -> "mathematica/scripts/JWL_M02_emit_record.wl",
  "monotone_proof" -> TrueQ[monotoneCheck],
  "occupation_bound_proof" -> TrueQ[boundCheck],
  "grid_rows" -> Length[grid],
  "grid_x_values" -> xs,
  "grid_g_values" -> gs,
  "cross_check" -> "Compare JWL_M02_corridor_smoke_grid.csv against src/haldane_wu.py; \
review/s4_crosscheck.py does this and expects agreement at the Python solver \
tolerance of 1e-12.",
  "validation_passed" -> (TrueQ[monotoneCheck] && TrueQ[boundCheck]),
  "gate" -> "Interior corridor proof before experimental fitting.",
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[5, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
