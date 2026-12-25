BeginPackage["JewelThermodynamics`"];

ThermalCoordinate::usage = "ThermalCoordinate[E, mu, T] returns (E - mu)/T.";
GEffSurfaceSymbol::usage = "GEffSurfaceSymbol[T, gamma] is an inert symbolic g_eff surface.";
ClosureVector::usage = "ClosureVector[gOccupation, gEOS, gP, gC] returns differences against occupation-derived g.";

Begin["`Private`"];

ThermalCoordinate[E_, mu_, T_] := (E - mu)/T;
GEffSurfaceSymbol[T_, gamma_] := Subscript[g, eff][T, gamma];
ClosureVector[gOccupation_, gEOS_, gP_, gC_] := {gOccupation - gEOS, gOccupation - gP, gOccupation - gC};

End[];
EndPackage[];
