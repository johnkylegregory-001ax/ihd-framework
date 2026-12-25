BeginPackage["JewelStatistics`"];

BEOccupation::usage = "BEOccupation[x] gives 1/(Exp[x] - 1).";
FDOccupation::usage = "FDOccupation[x] gives 1/(Exp[x] + 1).";
HaldaneWuEquation::usage = "HaldaneWuEquation[x, w, g] gives w^g (1+w)^(1-g) == Exp[x].";
HaldaneWuOccupationFromW::usage = "HaldaneWuOccupationFromW[w, g] gives 1/(w + g).";
EndpointProofs::usage = "EndpointProofs[] returns symbolic BE and FD endpoint recovery checks.";
ImplicitDWdg::usage = "ImplicitDWdg[x, w, g] gives dw/dg from the Haldane-Wu implicit equation in log form.";
HaldaneWuNumericOccupation::usage = "HaldaneWuNumericOccupation[x, g] numerically evaluates the Haldane-Wu occupation for x = beta (E - mu).";

Begin["`Private`"];

BEOccupation[x_] := 1/(Exp[x] - 1);
FDOccupation[x_] := 1/(Exp[x] + 1);
HaldaneWuEquation[x_, w_, g_] := w^g*(1 + w)^(1 - g) == Exp[x];
HaldaneWuOccupationFromW[w_, g_] := 1/(w + g);

EndpointProofs[] := Module[{x, w, beW, fdW, beProof, fdProof},
  beW = w /. First[Solve[HaldaneWuEquation[x, w, 0], w]];
  fdW = w /. First[Solve[HaldaneWuEquation[x, w, 1], w]];
  beProof = FullSimplify[HaldaneWuOccupationFromW[beW, 0] == BEOccupation[x], Assumptions -> x > 0];
  fdProof = FullSimplify[HaldaneWuOccupationFromW[fdW, 1] == FDOccupation[x], Assumptions -> Element[x, Reals]];
  <|"BEAuxiliaryW" -> beW, "BEProof" -> beProof, "FDAuxiliaryW" -> fdW, "FDProof" -> fdProof|>
];

ImplicitDWdg[x_, w_, g_] := Module[{f},
  f = g*Log[w] + (1 - g)*Log[1 + w] - x;
  FullSimplify[-D[f, g]/D[f, w], Assumptions -> {w > 0, 0 < g < 1}]
];

HaldaneWuNumericOccupation[x_?NumericQ, g_?NumericQ] := Module[{ww, sol},
  Which[
    g == 0, BEOccupation[x],
    g == 1, FDOccupation[x],
    0 < g < 1,
      sol = ww /. FindRoot[g*Log[ww] + (1 - g)*Log[1 + ww] == x, {ww, Max[Exp[x] - 1, 10^-8]}];
      1/(sol + g),
    True, Indeterminate
  ]
];

End[];
EndPackage[];
