(* Run the whole Mathematica boundary track in one go.

   Terminal, from the repository root:
       wolframscript -file mathematica/scripts/run_M01_to_M03.wl

   Front end, from any notebook:
       SetDirectory["<repo root>"];
       Get["mathematica/scripts/run_M01_to_M03.wl"]
*)
here = DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]];
Print["=== Jewel Mathematica track: M01 -> M03 ==="];
Do[
  Print[""];
  Get[FileNameJoin[{here, s}]],
  {s, {"JWL_M01_emit_record.wl", "JWL_M02_emit_record.wl", "JWL_M03_emit_record.wl"}}];
Print[""];
Print["=== done. Files written under outputs/mathematica/ ==="];
Print[FileNames["*", FileNameJoin[{JewelRunner`JewelRoot[], "outputs", "mathematica"}], 2] // Column];
