(* Confirm every generated .nb parses as a Notebook, has syntactically valid code cells, and that its
   code cells reproduce the code of the paired .wl script (ignoring whitespace). Exit code 1 on failure. *)
$supp = ParentDirectory[DirectoryName[$InputFileName]]; $archive = ParentDirectory[$supp];
isMarkup[l_] := StringStartsQ[l, "(* ::"];
res = Table[Module[{nb = Get[f], wl = StringReplace[f, ".nb" ~~ EndOfString -> ".wl"], code, src},
    code = Cases[nb, Cell[t_String, "Code"] :> t, Infinity];
    (* script code = script minus marker lines and the comment lines directly under Title/Section/Text markers *)
    src = Module[{ls = StringSplit[ReadString[wl], "\n"], keep = {}, skip = False},
      Do[Which[isMarkup[l], skip = ! StringContainsQ[l, "::Package::"],
        skip && StringMatchQ[l, "(*" ~~ ___ ~~ "*)" ~~ WhitespaceCharacter ...], Null,
        True, skip = False; AppendTo[keep, l]], {l, ls}]; StringRiffle[keep, "\n"]];
    {FileBaseName[f], Head[nb] === Notebook, AllTrue[code, SyntaxQ],
     StringDelete[StringRiffle[code, "\n"], WhitespaceCharacter] === StringDelete[src, WhitespaceCharacter]}],
  {f, Join[FileNames["JWL-*.nb", FileNames["JWL-*", $supp], 2], FileNames["JWL-*.nb", FileNames["*", FileNameJoin[{$archive, "10_NOTEBOOK_ATTACHMENTS"}]], 2]]}];
Print /@ res;
If[! And @@ Flatten[res[[All, 2 ;;]]], Print["NOTEBOOK CHECK FAILED"]; Exit[1], Print["all notebooks OK"]];
