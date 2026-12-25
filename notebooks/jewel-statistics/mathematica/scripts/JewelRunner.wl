(* JewelRunner.wl -- shared plumbing for the M0x emitter scripts.

   Solves three problems the M01-M03 notebooks have:
     1. They resolve the project root with NotebookDirectory[], which is empty
        outside the front end, so they cannot run headless.
     2. They Export nothing, so running them produces no auditable artifact.
     3. A failure is silent -- nothing on disk says a run was attempted.

   Works in both wolframscript and the front end. *)

BeginPackage["JewelRunner`"];

JewelRoot::usage        = "JewelRoot[] returns the Jewel_Statistics project root.";
JewelLoadKernel::usage  = "JewelLoadKernel[] loads the project Kernel packages.";
JewelStage::usage       = "JewelStage[n, msg] prints a numbered progress line.";
JewelFail::usage        = "JewelFail[id, stage, msg] writes a STATUS file and aborts.";
JewelEmit::usage        = "JewelEmit[id, assoc] writes the JSON and text record for notebook id.";
JewelOutDir::usage      = "JewelOutDir[id] returns (and creates) outputs/mathematica/<id>.";

Begin["`Private`"];

marker[dir_] := FileNameJoin[{dir, "data", "metadata", "JWL_SEQUENCE_LOCK.json"}];

climb[start_String] := Module[{dir = start, i = 0},
  While[i < 8 && ! FileExistsQ[marker[dir]], dir = ParentDirectory[dir]; i++];
  If[FileExistsQ[marker[dir]], dir, $Failed]];

$root = $Failed;
JewelRoot[] := Module[{candidates},
  If[StringQ[$root] , Return[$root]];
  candidates = {
    If[StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName], Nothing],
    Directory[],
    Quiet@Check[NotebookDirectory[], Nothing]};
  candidates = Select[Flatten[{candidates}], StringQ];
  Do[If[climb[c] =!= $Failed, $root = climb[c]; Break[]], {c, candidates}];
  If[$root === $Failed,
   Print["JewelRunner: could not locate the project root."];
   Print["  $InputFileName = ", $InputFileName];
   Print["  Directory[]    = ", Directory[]];
   Print["  Fix: SetDirectory to the repository root, then re-run."];
   Abort[]];
  $root];

JewelLoadKernel[] := Module[{kd = FileNameJoin[{JewelRoot[], "mathematica", "Kernel"}]},
  Get[FileNameJoin[{kd, "JewelStatistics.wl"}]];
  Get[FileNameJoin[{kd, "JewelThermodynamics.wl"}]];
  Get[FileNameJoin[{kd, "JewelFitting.wl"}]];
  Get[FileNameJoin[{kd, "JewelUtilities.wl"}]];
  kd];

JewelOutDir[id_String] := Module[{d = FileNameJoin[{JewelRoot[], "outputs", "mathematica", id}]},
  If[! DirectoryQ[d], CreateDirectory[d, CreateIntermediateDirectories -> True]]; d];

JewelStage[n_, msg__] := Print["  ", n, ". ", StringJoin[ToString /@ {msg}]];

JewelFail[id_String, stage_, msg_] := (
  Print["FAILED at stage ", stage, ": ", msg];
  Export[FileNameJoin[{JewelOutDir[id], id <> "_STATUS.txt"}],
    "FAILED at stage " <> ToString[stage] <> ": " <> ToString[msg] <> "\n" <>
    DateString[Now, "ISODateTime"], "Text"];
  Abort[]);

JewelEmit[id_String, record_Association] := Module[{d = JewelOutDir[id], statusFile, jsonFile},
  jsonFile = FileNameJoin[{d, id <> "_" <> Lookup[record, "record_stem", "record"] <> ".json"}];
  Export[jsonFile, KeyDrop[record, "record_stem"], "JSON"];
  Export[StringReplace[jsonFile, ".json" -> ".txt"],
    StringRiffle[(ToString[#1] <> ": " <> ToString[#2]) & @@@ Normal[KeyDrop[record, "record_stem"]], "\n"],
    "Text"];
  statusFile = FileNameJoin[{d, id <> "_STATUS.txt"}];
  If[FileExistsQ[statusFile], DeleteFile[statusFile]];
  jsonFile];

End[];
EndPackage[];
