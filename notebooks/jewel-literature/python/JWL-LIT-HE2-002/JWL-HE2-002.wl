(* ::Package:: *)

(* ::Title:: *)
(*JWL-HE2-002 - Jewel screening: Pressure and Size Dependence of Roton Emission and Vortex Creation by Moving Objects in He~II in $T \to 0$ Limit: Generalized Nonlocal Gross-Pitaevskii Model*)


(* ::Text:: *)
(*Paper JWL-LIT-HE2-002: https://arxiv.org/abs/2605.24075 (v2); PDF SHA-256 1d3187a6b9f6e64d4b22cf75e472a66a1506f52012042583efe8ee2fa034a6c3.*)
(*Automated screening: verifies the archived PDF and evaluates the Jewel reference laws on a fixed grid. Not a fit to this paper and not a new Jewel result.*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "..", "Mathematica_Supplements", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "..", "Mathematica_Supplements", "Common.wl"}]];
id = "JWL-HE2-002"; paperID = "JWL-LIT-HE2-002";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
paper = Import[FileNameJoin[{$here, "paper_reference.json"}], "RawJSON"];


(* ::Section:: *)
(*1. Source integrity*)


pdf = FileNameJoin[{$here, "..", "..", paper["pdf_location"]}];
addCheck["Archived PDF exists and matches the pinned SHA-256", FileExistsQ[pdf] && Sha256[pdf] === paper["pdf_sha256"],
  If[FileExistsQ[pdf], Sha256[pdf], "missing " <> paper["pdf_location"]]];


(* ::Section:: *)
(*2. Jewel reference laws on the fixed screening grid*)


(* ::Text:: *)
(*x = beta (E - mu) on a fixed grid; g = 1/2, lambda = 1 for both Jewel kernels. The grid is not taken from the paper.*)


xs = {-2, -1, 0, 1/2, 1, 2, 4};
tab = JReferenceTable[xs];
fdErr = Max[Abs[#["fd_from_wu_g1"] - #["fermi_dirac"]] & /@ tab];
addCheck["Wu's law at g = 1 equals Fermi-Dirac on the grid", fdErr < 10^-25, ToString[N[fdErr, 3]]];
addCheck["Self-consistent kernel lies below Haldane-Wu at every grid point (state space closes faster)",
  And @@ (#["jewel_selfconsistent"] < #["haldane_wu_g_half"] & /@ tab), "g = 1/2, lambda = 1"];
{xt, nt} = JJump[JLaw["minimal", 1/2, 1]];
addCheck["Minimal kernel: below Haldane-Wu above its jump, saturated at n = 1/g below it (first-order jump)",
  And @@ (If[#["x"] > xt, #["jewel_minimal"] < #["haldane_wu_g_half"], #["jewel_minimal"] == 2] & /@ tab),
  "x_t = " <> ToString[N[xt, 8]] <> ", n_t = " <> ToString[N[nt, 8]]];
py = PythonJewel[];
cross = {
   CrossRow["Haldane-Wu n(x = 0), g = 1/2", ExactDecimal[py["self_consistent"][[1]]["hw_n_at_x0"]], HWClosedForm[0, 1/2], $Tolerances["rounded5"]],
   CrossRow["self-consistent n(x = 0), lambda = 1", ExactDecimal[py["self_consistent"][[2]]["n_at_x0"]],
     First@JOccupation[JLaw["selfconsistent", 1/2, 1], 0], $Tolerances["rounded5"]]};
fig = ListLinePlot[{{#["x"], N@#["haldane_wu_g_half"]} & /@ tab, {#["x"], N@#["jewel_selfconsistent"]} & /@ tab,
    {#["x"], N@#["jewel_minimal"]} & /@ tab, {#["x"], N@#["fermi_dirac"]} & /@ tab}, Mesh -> All, Frame -> True,
   FrameLabel -> {"x = beta (E - mu)", "n"}, PlotLegends -> {"Haldane-Wu", "Jewel self-consistent", "Jewel minimal", "Fermi-Dirac"},
   PlotLabel -> "Jewel reference laws on the screening grid (diagnostic)", ImageSize -> 560];
Export[FileNameJoin[{$here, id <> "_reference_laws.png"}], fig, ImageResolution -> 100];


(* ::Section:: *)
(*3. Result and gates*)


crossFail = Count[cross[[All, "status"]], "FAIL"];
ok = crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"];
result = <|"paper_id" -> paperID, "notebook_id" -> id, "kind" -> "screening_diagnostic", "grid_x" -> xs,
   "reference_table" -> tab, "verification" -> checks, "cross_validation" -> cross,
   "gates" -> <|"source_integrity" -> checks[[1, "status"]], "jewel_reference_laws" -> If[ok, "PASS", "FAIL"],
     "reference_reproduction" -> "UNRESOLVED", "paper_specific_jewel_result" -> "UNRESOLVED"|>,
   "claim" -> "No paper-specific Jewel result"|>;
Export[FileNameJoin[{$here, id <> "_results.json"}], JSONReady[result], "RawJSON", "Compact" -> False];
Print[id, " -> ", result["gates"]];
