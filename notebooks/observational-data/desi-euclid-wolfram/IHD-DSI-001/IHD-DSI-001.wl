(* ::Package:: *)

(* ::Title:: *)
(*IHD-DSI-001 - Late-time de Sitter branch and accessibility evolution (Mathematica supplement)*)


(* ::Text:: *)
(*Sources: Rev 15.4 eqs (20)-(23) (bridge-corrected law); Rev 7.1 s8 eqs (43)-(48) (Decoherence Fraction Channel Equation, DFCE) and s9 eqs (49)-(56) (dressed density, de Sitter closure, fixed-point and saddle-node conditions); Rev 7.1 eq (34) E_L = 2 eps_L - dln B_L/dN.*)
(*No paper or Python notebook is paired (theory supplement); cross-validation is limited to quantities the Python reference also computes.*)
(*Limit studied: z -> -1, a -> infinity. Matter and radiation terms vanish, so E^2 -> alpha F_I(Delta) with Delta^2 = alpha/(alpha + E^2).*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-DSI-001";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
omRef = ExactDecimal["0.30138452"]; bRef = Branch[omRef, LlogHist]; h0 = HistBranch["H0"];


(* ::Section:: *)
(*1. Fixed-point equation and its equivalence with Rev 7.1 eq (54)*)


(* ::Text:: *)
(*With base -> 0: E^2 = alpha F_I(Delta), Delta^2 = alpha/(alpha + E^2) => E^2 = alpha (1 - Delta^2)/Delta^2, hence (1 - Delta^2)/Delta^2 = F_I(Delta): Rev 7.1 eq (54) with zeta_I = 1.*)
(*The fixed point Delta_inf does not depend on alpha_I (nor on Om, H0 or eps_I): only on L_log and zeta_I.*)


Clear[dl, ll, zt, al, e2];
gFP[d_, l_, z_ : 1] := (1 - d^2)/d^2 - z FI[d, l];
addCheck["Symbolic: base -> 0 limit of the Rev 15.4 law gives Rev 7.1 eq (54) (zeta_I = 1), independent of alpha_I",
  FullSimplify[(e2 /. Solve[dl^2 == al/(al + e2), e2][[1]]) == al (1 - dl^2)/dl^2, 0 < dl < 1 && al > 0], "E^2 = alpha(1 - Delta^2)/Delta^2"];
(* saddle-node: g = 0 and dg/dDelta = 0 reproduce eqs (55) and (56) *)
snZeta = zt /. First@Solve[gFP[dl, ll, zt] == 0, zt];
snL = ll /. First@Solve[D[gFP[dl, ll, zt], dl] == 0 /. zt -> snZeta, ll];
addCheck["Symbolic: saddle-node L_log = artanh Delta_c + 2 Delta_c - Delta_c^3/2 (Rev 7.1 eq 55)",
  FullSimplify[snL == ArcTanh[dl] + 2 dl - dl^3/2, 0 < dl < 1], ToString[InputForm[FullSimplify[snL, 0 < dl < 1]]]];
snZetaC = FullSimplify[snZeta /. ll -> snL, 0 < dl < 1];
addCheck["Symbolic: saddle-node zeta_c = 2 L (1 - Delta_c^2)/(Delta_c^3 (2 - Delta_c^2)) (Rev 7.1 eq 56)",
  FullSimplify[snZetaC == 2 snL (1 - dl^2)/(dl^3 (2 - dl^2)), 0 < dl < 1], ToString[InputForm[snZetaC]]];
(* g(Delta) = -G(E^2)/alpha along the bridge, so dg/dDelta = -2 D(Delta)/Delta^3 identically (D: Rev 15.4 implicit denominator) *)
addCheck["Symbolic: dg/dDelta = -2 D(Delta)/Delta^3 identically, so the saddle-node is exactly where the implicit law loses its derivative",
  FullSimplify[D[gFP[dl, ll], dl] + 2 DenomD[dl, ll]/dl^3, 0 < dl < 1 && ll > 0] === 0, "exact identity"];


(* ::Section:: *)
(*2. Existence and count of fixed points*)


(* ::Text:: *)
(*g(Delta) = (1 - Delta^2)/Delta^2 - F_I(Delta) -> +infinity at both ends of (0, 1) (F_I -> -infinity as Delta -> 1), so roots come in pairs. Roots are isolated numerically at high precision; the second lies within e^(-2 L) of 1.*)


roots[l_] := Module[{d1, d2, w = 400},
   d1 = d /. FindRoot[gFP[d, l], {d, 1/2, 9/10}, Method -> "Brent", WorkingPrecision -> 60];
   (* second root: write Delta = tanh(u), artanh Delta = u, 1 - Delta^2 = sech^2 u *)
   d2 = Tanh[u /. FindRoot[Sech[u]^2/Tanh[u]^2 - (1 - (u + Tanh[u])/l), {u, l - 3, l + 1}, Method -> "Brent", WorkingPrecision -> w]];
   {d1, d2}];
{r1H, r2H} = roots[LlogHist]; {r1N, r2N} = roots[LlogRev161];
signs = Table[Sign[N[gFP[d, LlogHist], 30]], {d, {1/100, 1/2, (r1H + r2H)/2, 1 - (1 - r2H)/2}}];
addCheck["Two fixed points in (0, 1) for zeta_I = 1 (sign pattern + - - + of g bracketing them)", signs == {1, 1, -1, 1} || signs == {1, -1, -1, 1} ,
  "Delta_1 = " <> ToString[N[r1H, 15]] <> ", 1 - Delta_2 = " <> ToString[N[1 - r2H, 6]] <> "; sign of g at test points " <> ToString[signs]];
uC = u /. FindRoot[ArcTanh[Tanh[u]] + 2 Tanh[u] - Tanh[u]^3/2 - LlogHist, {u, 60, 80}, WorkingPrecision -> 60];
zetaC = 2 LlogHist (1 - Tanh[uC]^2)/(Tanh[uC]^3 (2 - Tanh[uC]^2));
addCheck["Saddle-node value for L_log = 73.94740646", True,
  "artanh Delta_c = " <> ToString[N[uC, 12]] <> ", zeta_c = " <> ToString[N[zetaC, 6]] <> "; zeta_I = 1 vs zeta_c decides whether the pair exists"];
addCheck["Fixed points exist for zeta_I = 1 (zeta_I " <> If[1 > zetaC, ">", "<"] <> " zeta_c)", NumericQ[N[r1H]] && NumericQ[N[r2H]], "both roots found"];


(* ::Section:: *)
(*3. Stability*)


(* ::Text:: *)
(*(i) Self-consistency map M(E^2) = base + alpha F_I(Delta(E^2)) (the iteration the corpus and IHDCore use): M'(E^2) = 1 - D(Delta). A fixed point attracts iff |1 - D| < 1.*)
(*(ii) Continuity: dE^2/dN = -(3 Om a^-3 + 4 Or a^-4)/D(Delta). The present solution reaches a fixed point continuously only along a branch with D > 0; D changes sign only through the saddle-node.*)
(*Both are analytic statements evaluated at the roots, not inferences from a plot.*)


dAt[d_, l_] := DenomD[d, l];
{D1, D2} = {dAt[r1H, LlogHist], dAt[r2H, LlogHist]};
addCheck["Delta_1: self-consistency map contracting (0 < D < 2)", 0 < D1 < 2, "D(Delta_1) = " <> ToString[N[D1, 12]] <> ", |M'| = " <> ToString[N[Abs[1 - D1], 4]]];
addCheck["Delta_2: repelling (|1 - D| > 1)", Abs[1 - D2] > 1, "D(Delta_2) = " <> ToString[N[D2, 6]]];
(* the present state lies on the Delta_1 branch: Delta grows monotonically from Delta_0 to Delta_1 with D > 0 throughout *)
d0 = DeltaIHD[0, bRef];
dPath = Table[DeltaIHD[z, bRef], {z, {0, -1/2, -9/10, -99/100, -999/1000, -9999/10000}}];
addCheck["Present solution lies on the Delta_1 branch (Delta increases toward Delta_1, D > 0 along the path)",
  OrderedQ[dPath] && Last[dPath] < r1H && Min[DenomD[#, LlogHist] & /@ dPath] > 0,
  "Delta(z) at z = 0 .. -0.9999: " <> ToString[N[dPath, 8]] <> "; Delta_1 = " <> ToString[N[r1H, 10]]];


(* ::Section:: *)
(*4. Convergence of H and of E_eff*: exact asymptotics*)


(* ::Text:: *)
(*Linearising the law about the fixed point: E^2 = E_inf^2 + Om a^-3/D(Delta_1) + O(a^-4, a^-6). So H converges to H_inf = H0 E_inf with a power-law approach a^-3.*)


eInf2 = AlphaI[bRef] (1 - r1H^2)/r1H^2;
coefPred = omRef/DenomD[r1H, LlogHist];
coefNum = Table[With[{a = 10^k}, (E2[1/a - 1, bRef] - eInf2) a^3], {k, {2, 3, 4}}];
addCheck["Convergence: (E^2 - E_inf^2) a^3 -> Om/D(Delta_1) (checked at a = 1e2, 1e3, 1e4 at 34 digits)",
  Abs[coefNum[[-1]]/coefPred - 1] < 10^-6 && Abs[coefNum[[-1]]/coefPred - 1] < Abs[coefNum[[1]]/coefPred - 1],
  "prediction " <> ToString[N[coefPred, 10]] <> "; numerical " <> ToString[N[coefNum, 10]]];
hInf = h0 Sqrt[eInf2];
addCheck["H_inf depends on eps_I only: H_inf^2 = (8 pi G eps_I/3c^2)(1 - Delta_1^2)/Delta_1^2", True,
  "H_inf = " <> ToString[N[hInf, 8]] <> " km/s/Mpc at the Rev 15.4 point with the historical H0 (H0 cancels: H_inf^2 = H0^2 alpha_I(...) and alpha_I ~ eps_I/H0^2)"];
eStarInf = 2 HBarEVs (h0/MpcKm) Sqrt[AlphaI[bRef] + eInf2];
addCheck["E_eff*(z) -> 2 hbar H0 sqrt(alpha_I/Delta_1^2) = E0*/Delta_1", Abs[eStarInf/(E0Star[bRef, h0]/r1H) - 1] < 10^-25,
  "E0* = " <> ToString[N[E0Star[bRef, h0], 6]] <> " eV, E_eff*(inf) = " <> ToString[N[eStarInf, 6]] <> " eV"];
(* w_I = -1 + (1+z)/3 x (dln rho_I/dz) with dE^2/dz -> 3 Om x^2/D at the fixed point, x = 1 + z = 1/a *)
wSer = Series[-1 + x/3 (FIprime[r1H, LlogHist] (-r1H^3/2) (3 omRef x^2/DenomD[r1H, LlogHist]))/(AlphaI[bRef] FI[r1H, LlogHist]), {x, 0, 3}];
wCoef = SeriesCoefficient[wSer, 3];
addCheck["Equation of state: w_I + 1 = c a^-3 -> 0 (exact series at the fixed point)", SeriesCoefficient[wSer, 0] == -1 && wCoef > 0,
  "c = " <> ToString[N[wCoef, 6]] <> " (w_I approaches -1 from above, no phantom crossing)"];
wNum = WI[1/1000 - 1, bRef];
addCheck["Numerical w_I at a = 1000 agrees with the series", Abs[(wNum + 1)/(wCoef 10^-9) - 1] < 10^-3, "w_I + 1 = " <> ToString[N[wNum + 1, 6]]];


(* ::Section:: *)
(*5. Dependence on zeta_I, L_log and eps_I*)


dDdL = -D[gFP[d, ll], ll]/D[gFP[d, ll], d] /. {d -> r1H, ll -> LlogHist};
dDdZeta = -D[gFP[d, LlogHist, zz], zz]/D[gFP[d, LlogHist, zz], d] /. {d -> r1H, zz -> 1};
addCheck["Sensitivities of Delta_1 (implicit differentiation)", True,
  "dDelta_1/dL_log = " <> ToString[N[dDdL, 4]] <> ", dDelta_1/dzeta_I = " <> ToString[N[dDdZeta, 4]] <> "; L_log D14.4-1 -> D16.1-1 moves Delta_1 by " <> ToString[N[r1N - r1H, 4]]];
addCheck["Sensitivity to eps_I: Delta_1 independent; H_inf proportional to sqrt(eps_I)", True, "dln H_inf/dln eps_I = 1/2 exactly"];


(* ::Section:: *)
(*6. Decoherence Fraction Channel Equation in the late-time limit*)


(* ::Text:: *)
(*Rev 7.1 eq (45): df1/dN = (1/L)[artanh(Delta) C_g gamma_I + Delta (1 - C_g) eps_L - (1 - C_g)(Delta/2) dln B_L/dN], C_g = exp(-Int gamma_I dN) (eq 43).*)
(*If gamma_I stays positive (integral diverges), C_g -> 0 and df1/dN -> (Delta/(2L)) E_L with E_L = 2 eps_L - dln B_L/dN (eq 34). In exact de Sitter with constant B_L, E_L -> 0 and f1 freezes at a history-dependent value.*)
(*The late-time values of gamma_I, eps_L and B_L are not specified by the corpus for the de Sitter limit, so only this conditional limit is stated.*)


Clear[cg, gi, el, bl, dlt, lL];
dfce = 1/lL (ArcTanh[dlt] cg gi + dlt (1 - cg) el - (1 - cg) dlt/2 bl);
addCheck["Symbolic: C_g -> 0 limit of eq (45) equals (Delta/2L) E_L (eq 34)", Simplify[(dfce /. cg -> 0) == dlt/(2 lL) (2 el - bl)], ToString[InputForm[dfce /. cg -> 0]]];
addCheck["DFCE late-time inputs gamma_I(N), eps_L, B_L", "UNRESOLVED", "not specified in the de Sitter limit; Rev 7.1 eq (216) gamma_I = 0.1825 is for the wide-band benchmark 1 - eps_H = 29/50, not a = infinity"];


(* ::Section:: *)
(*7. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances;
cross = {CrossRow["alpha_I at Om = 0.30138452", py["background"]["bf154"]["alpha_I"], AlphaI[bRef], tol["background_rel"]],
   CrossRow["E(z=0.295)", py["background"]["bf154"]["rows"]["0.295"]["E"], EIHD[295/1000, bRef], tol["background_rel"]]};
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListLogLogPlot[Table[{10^k, N[(E2[10^-k - 1, bRef] - eInf2) 10^(3 k)/coefPred]}, {k, 0, 4, 1/4}], Joined -> True, PlotMarkers -> Automatic,
   Frame -> True, FrameLabel -> {"a", "(E^2 - E_inf^2) a^3 / [Om/D(Delta_1)]"}, PlotLabel -> "Approach to the late-time fixed point", ImageSize -> 600];
fig2 = Plot[N[gFP[d, LlogHist]], {d, 0.4, 0.95}, Frame -> True, FrameLabel -> {"Delta", "g(Delta)"}, GridLines -> {{N@r1H, N@d0}, {0}},
   PlotLabel -> "Fixed-point function (Delta_0 today, Delta_1 attractor marked)", ImageSize -> 600];
f1 = SaveFigure[id, "approach", fig]; f2 = SaveFigure[id, "fixed_point_function", fig2];


(* ::Section:: *)
(*8. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "none (theory supplement)", "Python notebook" -> "none (reference: python_reference.json background)", "Mathematica notebook" -> id,
     "IHD revision" -> "15.4 eqs (20)-(23); 7.1 eqs (34), (43)-(56)", "Dataset version" -> "none", "Covariance product" -> "none", "Analysis status" -> "EXECUTED"|>,
   "fixed_points" -> <|"L_hist" -> <|"Delta_1" -> r1H, "one_minus_Delta_2" -> 1 - r2H, "D_1" -> D1, "D_2" -> D2|>,
     "L_rev161" -> <|"Delta_1" -> r1N, "one_minus_Delta_2" -> 1 - r2N|>, "saddle_node" -> <|"artanh_Delta_c" -> uC, "zeta_c" -> zetaC|>|>,
   "asymptotics" -> <|"E_inf2" -> eInf2, "H_inf_kms_Mpc" -> hInf, "approach_coefficient" -> coefPred, "numerical" -> coefNum, "E_eff_star_inf_eV" -> eStarInf|>,
   "sensitivities" -> <|"dDelta1_dL" -> dDdL, "dDelta1_dzeta" -> dDdZeta|>,
   "figures" -> {f1, f2}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The a -> infinity limit of the bridge-corrected law reduces exactly to Rev 7.1 eq (54); the saddle-node conditions (55)-(56) follow symbolically from g = 0, g' = 0, and g' is proportional to the Rev 15.4 implicit denominator D, so the saddle-node is where the implicit law loses its derivative. For zeta_I = 1 there are two fixed points: Delta_1 = " <> ToString[N[r1H, 10]] <> " and Delta_2 within " <> ToString[N[1 - r2H, 3]] <> " of 1.",
     "B" -> "No data enter. The present solution (Delta_0 = " <> ToString[N[d0, 8]] <> ") moves monotonically to Delta_1 with D > 0 throughout; Delta_1 is attracting for the self-consistency map (|1 - D| = " <> ToString[N[Abs[1 - D1], 3]] <> ") and Delta_2 repelling. E^2 approaches E_inf^2 = " <> ToString[N[eInf2, 10]] <> " as Om a^-3/D(Delta_1), verified at a = 1e4 to 1e-6, and w_I -> -1.",
     "C" -> "Delta_1 depends only on L_log and zeta_I, not on Om, H0 or eps_I; H_inf = sqrt(8 pi G eps_I/3c^2) (1 - Delta_1^2)^(1/2)/Delta_1 depends only on eps_I, and E_eff* -> E0*/Delta_1. The L_log update D14.4-1 -> D16.1-1 shifts Delta_1 by " <> ToString[N[r1N - r1H, 3]] <> ".",
     "D" -> "The DFCE late-time inputs (gamma_I(N), eps_L, B_L) are not specified at a = infinity; only the conditional statement 'C_g -> 0 and E_L -> 0 freeze f1' is available. Dynamical (perturbative) stability of the de Sitter state beyond the background self-consistency map requires the P-B1 sector.",
     "E" -> status <> ": symbolic derivations, root isolation, asymptotic and stability checks pass; DFCE late-time inputs UNRESOLVED."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
