(* ::Package:: *)

(* ::Title:: *)
(*Common - references, cross-validation and reporting for the Jewel Mathematica supplements*)


(* ::Text:: *)
(*Notebook ownership: Mathematica supplements belong to Claude; Python notebooks to Codex; R notebooks to Kiro.*)
(*Python and R outputs are read here only as comparison references and are never written.*)


BeginPackage["JewelCommon`", {"JewelCore`"}];

$SuppDir::usage = "Mathematica_Supplements directory."; $RepoRoot::usage = "IHD repository root.";
$Tolerances::usage = "Predeclared tolerances (fixed before any comparison is run).";
PythonJewel::usage = "PythonJewel[] analysis/jewel/results.json (Python Jewel solver) as an association.";
ExternalResults::usage = "ExternalResults[relpath] a JSON results file elsewhere in the repo (Codex/Kiro outputs), or Missing.";
ExactDecimal::usage = "ExactDecimal[x] exact rational from a JSON decimal (via its shortest string form).";
StatusRow::usage = "StatusRow[name, pass, detail] verification row; pass is True, False, \"UNRESOLVED\" (left open by the source) or \"DISCREPANCY\" (the source's printed value disagrees with a verified recomputation; both values go in detail). Anything else counts as FAIL.";
CrossRow::usage = "CrossRow[name, ref, mma, {kind, tol}, refLabel] one cross-validation row.";
JSONReady::usage = "JSONReady[expr] numbers to machine reals for RawJSON export.";
WriteOutputs::usage = "WriteOutputs[id, assoc] writes results.json and verification_report.md.";
NBDir::usage = "NBDir[id] output folder."; SaveFigure::usage = "SaveFigure[id, name, graphic].";
Sha256::usage = "Sha256[file] hex digest.";

SetOptions[ToString, FormatType -> InputForm, NumberMarks -> False];

Begin["`Private`"];

$SuppDir = DirectoryName[$InputFileName];
$RepoRoot = FileNameJoin[{$SuppDir, "..", "..", ".."}] // ExpandFileName;

(* Declared before running any comparison; changing these after seeing results is not allowed.
   "roundedK": the reference was stored rounded to K decimals, so |true - stored| <= 0.5 10^-K (1% slack).
   "grid_x": the reference located a transition on an x-grid of step 10^-3.  "machine": double-precision solver. *)
$Tolerances = <|
   "rounded5" -> {"abs", 505/100 10^-6}, "rounded4" -> {"abs", 505/100 10^-5}, "rounded3" -> {"abs", 505/100 10^-4},
   "grid_x" -> {"abs", 10^-3}, "machine" -> {"abs", 10^-12}, "exact" -> {"abs", 0}|>;

Sha256[f_] := IntegerString[FileHash[f, "SHA256"], 16, 64];
ExactDecimal[x_Integer] := x;
ExactDecimal[x_Real] := Module[{s = ToString[x, InputForm], m, e},
   s = StringReplace[s, "`" ~~ ___ -> ""];
   {m, e} = If[StringContainsQ[s, "*^"], StringSplit[s, "*^"], {s, "0"}];
   With[{parts = StringSplit[m, "."]}, If[Length[parts] == 1, ToExpression[parts[[1]]],
      (ToExpression[parts[[1]] <> parts[[2]]]/10^StringLength[parts[[2]]])]] 10^ToExpression[e]];

PythonJewel[] := Import[FileNameJoin[{$RepoRoot, "analysis", "jewel", "results.json"}], "RawJSON"];
ExternalResults[rel_String] := With[{f = FileNameJoin[{$RepoRoot, rel}]},
   If[FileExistsQ[f], Import[f, "RawJSON"], Missing["NotAvailable", rel]]];

StatusRow[name_, pass_, detail_] := <|"check" -> name, "status" -> Which[pass === True, "PASS", pass === False, "FAIL",
     pass === "UNRESOLVED", "UNRESOLVED", pass === "DISCREPANCY", "DISCREPANCY", True, "FAIL"], "detail" -> detail|>;

CrossRow[name_, ref_, mma_, {kind_, tol_}, label_ : "python"] := Module[{diff = N[mma - ref, 20], rel},
   rel = If[ref == 0, Abs[diff], Abs[diff/ref]];
   <|"quantity" -> name, "reference" -> label, "reference_value" -> N[ref], "mathematica" -> N[mma, 17],
     "difference" -> N[diff], "relative" -> N[rel], "tolerance" -> kind <> " " <> fmt[N[tol]],
     "status" -> If[If[kind === "rel", rel, Abs[diff]] <= tol, "PASS", "FAIL"]|>];

JSONReady[x_?NumericQ] := If[Head[x] === Integer && Abs[x] < 2^53, x, N[x]];
JSONReady[x_Association] := JSONReady /@ x; JSONReady[x_List] := JSONReady /@ x;
JSONReady[x_Missing] := Null; JSONReady[x_] := x;

NBDir[id_] := With[{d = FileNameJoin[{$SuppDir, id}]}, If[! DirectoryQ[d], CreateDirectory[d]]; d];
SaveFigure[id_, name_, g_] := Module[{dir = FileNameJoin[{NBDir[id], "figures"}]},
   If[! DirectoryQ[dir], CreateDirectory[dir]];
   Export[FileNameJoin[{dir, name <> ".png"}], g, ImageResolution -> 110]; "figures/" <> name <> ".png"];

mdTable[rows_List, keys_List] := StringRiffle[Join[
     {"| " <> StringRiffle[keys, " | "] <> " |", "|" <> StringRepeat["---|", Length[keys]]},
     Function[row, "| " <> StringRiffle[Table[fmt[Lookup[row, k, ""]], {k, keys}], " | "] <> " |"] /@ rows], "\n"];
fmt[x_Real] := StringReplace[ToString[N[x]], "*^" -> "e"];
fmt[x_Integer] := ToString[x]; fmt[x_String] := StringReplace[x, "|" -> "/"];
fmt[x_?NumericQ] := fmt[N[x]]; fmt[x_] := StringReplace[ToString[x], "|" -> "/"];

WriteOutputs[id_, r_Association] := Module[{dir = NBDir[id], md, checks, cross, counts},
   Export[FileNameJoin[{dir, "results.json"}], JSONReady[r], "RawJSON", "Compact" -> False];
   checks = Lookup[r, "verification", {}]; cross = Lookup[r, "cross_validation", {}];
   counts = Counts[Join[checks[[All, "status"]], cross[[All, "status"]]]];
   md = StringRiffle[Flatten@{
       "# " <> id <> " verification report", "",
       "Generated by `" <> id <> ".wl` through wolframscript (" <> $Version <> ") on " <> DateString["ISODateTime"] <> ".", "",
       "## Metadata", "", "```text", KeyValueMap[#1 <> ": " <> fmt[#2] &, r["metadata"]], "```", "",
       "## Summary", "", "Overall validation status: **" <> r["validation_status"] <> "**", "",
       "Check counts: " <> StringRiffle[KeyValueMap[#1 <> " " <> ToString[#2] &, counts], ", "], "",
       "## Verification checks", "", mdTable[checks, {"check", "status", "detail"}], "",
       If[cross =!= {}, {"## Cross-validation against independent implementations", "",
         "Tolerances were fixed in `Common.wl` (`$Tolerances`) before any comparison was run.", "",
         mdTable[cross, {"quantity", "reference", "reference_value", "mathematica", "difference", "tolerance", "status"}], ""}, {}],
       "## A. Mathematical findings", "", r["report"]["A"], "",
       "## B. Comparison with the corpus, literature or data", "", r["report"]["B"], "",
       "## C. Jewel implications", "", r["report"]["C"], "",
       "## D. Open questions", "", r["report"]["D"], "",
       "## E. Validation status", "", r["report"]["E"], ""}, "\n"];
   Export[FileNameJoin[{dir, "verification_report.md"}], md, "Text"]; dir];

End[];
EndPackage[];
