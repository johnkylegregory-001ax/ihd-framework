BeginPackage["JewelUtilities`"];

ProjectRootFromNotebook::usage = "ProjectRootFromNotebook[dir] returns the Jewel_Statistics project root from a Mathematica notebook directory.";
EnsureDirectory::usage = "EnsureDirectory[path] creates a directory if needed and returns path.";
ImportCSVAssociations::usage = "ImportCSVAssociations[path] imports a CSV file as a list of associations keyed by the header row.";
DatasetPath::usage = "DatasetPath[root, parts...] joins project-root-relative path parts.";

Begin["`Private`"];

ProjectRootFromNotebook[dir_String] := ExpandFileName[FileNameJoin[{dir, "..", ".."}]];

EnsureDirectory[path_String] := Module[{},
  If[!DirectoryQ[path], CreateDirectory[path, CreateIntermediateDirectories -> True]];
  path
];

ImportCSVAssociations[path_String] := Module[{raw},
  raw = Import[path, "CSV"];
  If[!ListQ[raw] || Length[raw] < 1, {}, AssociationThread[First[raw], #] & /@ Rest[raw]]
];

DatasetPath[root_String, parts__String] := FileNameJoin[{root, parts}];

End[];
EndPackage[];
