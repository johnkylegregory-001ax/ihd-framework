(* ::Package:: *)

(* ::Title:: *)
(*Common - data loading, likelihood helpers, cross-validation and reporting for the IHD supplements*)


BeginPackage["IHDCommon`", {"IHDCore`"}];

$SuppDir::usage = "Mathematica_Supplements directory."; $RepoRoot::usage = "IHD repository root.";
$Tolerances::usage = "Predeclared Python-Mathematica tolerances (fixed before any comparison is run).";
LoadDESIBAO::usage = "LoadDESIBAO[] DESI DR2 Gaussian BAO vector and covariance (analysis/desi/data).";
LyaFS::usage = "DESI DR2 Ly-alpha full-shape (DESI-LYA-004 eq. 26) values as exact decimals.";
Cov2::usage = "Cov2[s1, s2, rho] 2x2 covariance.";
ShapeVector::usage = "ShapeVector[b, zs, qs] model vector divided by A = c/(H0 r_d).";
ProfiledChi2::usage = "ProfiledChi2[s, d, cinv] -> {chi2, A} with A profiled analytically.";
DatasetSpec::usage = "DatasetSpec[name] -> {zs, qs, d, cov} for the four Rev 15.4 data sets.";
FitOmega::usage = "FitOmega[spec, L] profile fit of Om with A profiled; returns best fit, interval, chi2, A.";
PythonRef::usage = "PythonRef[] python_reference.json as an association.";
PairedPython::usage = "PairedPython[paperID, notebookID] Python paper-notebook results JSON (or Missing).";
CrossRow::usage = "CrossRow[name, py, mma, {kind, tol}] one cross-validation row.";
WriteOutputs::usage = "WriteOutputs[id, assoc] write results.json and verification_report.md under the notebook folder.";
NBDir::usage = "NBDir[id] output folder for a notebook."; SaveFigure::usage = "SaveFigure[id, name, graphic].";
Sha256::usage = "Sha256[file] hex digest.";

(* one-line, mark-free number formatting for every ToString used in reports *)
SetOptions[ToString, FormatType -> InputForm, NumberMarks -> False];

Begin["`Private`"];

$SuppDir = DirectoryName[$InputFileName];  (* $InputFileName is Common.wl while it is being read *)
$RepoRoot = FileNameJoin[{$SuppDir, "..", "..", ".."}] // ExpandFileName;

(* Declared before running any comparison; changing these after seeing results is not allowed. *)
$Tolerances = <|
   "background_rel" -> {"rel", 10^-9}, "chi2_abs" -> {"abs", 10^-6}, "omega_abs" -> {"abs", 10^-6},
   "A_rel" -> {"rel", 10^-8}, "sn_chi2_abs" -> {"abs", 10^-4}, "sn_omega_abs" -> {"abs", 10^-4},
   "growth_rel" -> {"rel", 10^-5}|>;

Sha256[f_] := IntegerString[FileHash[f, "SHA256"], 16, 64];

LoadDESIBAO[] := Module[{dir = FileNameJoin[{$RepoRoot, "analysis", "desi", "data"}], mf, cf, rows, cov},
   mf = FileNameJoin[{dir, "desi_gaussian_bao_ALL_GCcomb_mean.txt"}];
   cf = FileNameJoin[{dir, "desi_gaussian_bao_ALL_GCcomb_cov.txt"}];
   rows = Select[StringSplit /@ StringSplit[Import[mf, "Text"], "\n"], Length[#] == 3 && ! StringStartsQ[#[[1]], "#"] &];
   (* exact decimals from the text: no machine rounding enters the data vector *)
   cov = Map[ExactDecimal, StringSplit /@ StringSplit[StringTrim@Import[cf, "Text"], "\n"], {2}];
   <|"z" -> (ExactDecimal /@ rows[[All, 1]]), "d" -> (ExactDecimal /@ rows[[All, 2]]),
     "q" -> (First[StringSplit[#, "_"]] & /@ rows[[All, 3]]), "cov" -> cov,
     "sha256_mean" -> Sha256[mf], "sha256_cov" -> Sha256[cf], "files" -> {mf, cf}|>];

LyaFS = <|"z" -> {233/100, 233/100}, "q" -> {"DM", "DH"}, "d" -> {ExactDecimal["39.32"], ExactDecimal["8.600"]},
   "sigma" -> {ExactDecimal["0.33"], ExactDecimal["0.066"]}, "rho" -> ExactDecimal["0.225"],
   "source" -> "DESI DR2 Results IV (arXiv:2607.27410v3) eq. (26), verified against the archived PDF text"|>;
Cov2[s1_, s2_, r_] := {{s1^2, r s1 s2}, {r s1 s2, s2^2}};

ShapeVector[b_, zs_, qs_] := Module[{uz = DeleteDuplicates[zs], chi},
   chi = AssociationThread[uz, ChiIHD[#, b] & /@ uz];
   MapThread[Switch[#2, "DM", chi[#1], "DH", 1/EIHD[#1, b], "DV", (#1 chi[#1]^2/EIHD[#1, b])^(1/3)] &, {zs, qs}]];

ProfiledChi2[s_, d_, ci_] := Module[{a = (s . ci . d)/(s . ci . s), r}, r = d - a s; {r . ci . r, a}];

DatasetSpec[name_String] := Module[{bao = LoadDESIBAO[], low, lz, lq, ld, lc},
   low = Flatten@Position[bao["z"], _?(# < 2 &)];
   {lz, lq, ld, lc} = {bao["z"][[low]], bao["q"][[low]], bao["d"][[low]], bao["cov"][[low, low]]};
   Switch[name,
    "BAO, all 13", {bao["z"], bao["q"], bao["d"], bao["cov"]},
    "Low-z BAO, 11", {lz, lq, ld, lc},
    "Lya full-shape, 2", {LyaFS["z"], LyaFS["q"], LyaFS["d"], Cov2[Sequence @@ LyaFS["sigma"], LyaFS["rho"]]},
    "Low-z BAO + Lya full-shape, 13", {Join[lz, LyaFS["z"]], Join[lq, LyaFS["q"]], Join[ld, LyaFS["d"]],
      ArrayFlatten[{{lc, 0}, {0, Cov2[Sequence @@ LyaFS["sigma"], LyaFS["rho"]]}}]}]];

FitOmega[{zs_, qs_, d_, cov_}, l_, Optional[{lo0_, hi0_}, {15/100, 1/2}]] := Module[{ci = Inverse[cov], f, om, best, chimin, lo, hi, x},
   f[x_?NumericQ] := First@ProfiledChi2[ShapeVector[Branch[SetPrecision[x, Infinity], l], zs, qs], d, ci];
   (* derivative-free start inside the bracket, then FindMinimum at 30 digits *)
   best = x /. Last@FindMinimum[f[x], {x, 3/10, lo0, hi0}, WorkingPrecision -> 30, AccuracyGoal -> 14, PrecisionGoal -> 14];
   chimin = f[best];
   lo = x /. FindRoot[f[x] - chimin - 1, {x, lo0, best}, Method -> "Brent", WorkingPrecision -> 24, AccuracyGoal -> 14];
   hi = x /. FindRoot[f[x] - chimin - 1, {x, best, hi0}, Method -> "Brent", WorkingPrecision -> 24, AccuracyGoal -> 14];
   <|"omega_m" -> best, "interval" -> {lo, hi}, "chi2" -> chimin,
     "A" -> Last@ProfiledChi2[ShapeVector[Branch[SetPrecision[best, Infinity], l], zs, qs], d, ci]|>];

PythonRef[] := Import[FileNameJoin[{$SuppDir, "python_reference", "python_reference.json"}], "RawJSON"];
PairedPython[pid_, nid_] := With[{f = FileNameJoin[{$SuppDir, "..", "10_NOTEBOOK_ATTACHMENTS", pid, nid <> "_results.json"}]},
   If[FileExistsQ[f], Import[f, "RawJSON"], Missing["NotAvailable", f]]];

CrossRow[name_, py_, mma_, {kind_, tol_}] := Module[{diff = N[mma - py, 20], rel},
   rel = If[py == 0, Abs[diff], Abs[diff/py]];
   <|"quantity" -> name, "python" -> N[py], "mathematica" -> N[mma, 17], "difference" -> N[diff],
     "relative" -> N[rel], "tolerance" -> kind <> " " <> fmt[N[tol]],
     "status" -> If[If[kind === "rel", rel, Abs[diff]] <= tol, "PASS", "FAIL"]|>];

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
       If[cross =!= {}, {"## Python-Mathematica cross-validation", "",
         "Tolerances were fixed in `Common.wl` (`$Tolerances`) before any comparison was run.", "",
         mdTable[cross, {"quantity", "python", "mathematica", "difference", "relative", "tolerance", "status"}], ""}, {}],
       "## A. Mathematical findings", "", r["report"]["A"], "",
       "## B. Observational comparison", "", r["report"]["B"], "",
       "## C. IHD implications", "", r["report"]["C"], "",
       "## D. Open questions", "", r["report"]["D"], "",
       "## E. Validation status", "", r["report"]["E"], ""}, "\n"];
   Export[FileNameJoin[{dir, "verification_report.md"}], md, "Text"]; dir];

End[];
EndPackage[];
