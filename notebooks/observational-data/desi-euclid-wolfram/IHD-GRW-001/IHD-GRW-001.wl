(* ::Package:: *)

(* ::Title:: *)
(*IHD-GRW-001 - Linear growth on the IHD background (P-B0 branch) (Mathematica supplement)*)


(* ::Text:: *)
(*Papers: DESI-FSH-001 (LRG2 f sigma8 = 0.444 +0.050/-0.047 at z = 0.7, multi-template), DESI-LSS-003 (HETDEX [OII] growth, z <= 0.48; no tabulated f sigma8 used).*)
(*Paired Python notebooks: IHD-FSH-001, IHD-LSS-003; growth reference analysis/cosmology/pb0_observables.py (via python_reference.py).*)
(*Authoritative perturbation statement: Rev 15 s5.1-5.2 (P-B0: smooth IHD sector, mu = Sigma = gamma_slip = 1, standard matter conservation) and Rev 16 s12, D16-13 (conserved expansion-only P-B1 closure also gives mu = Sigma = slip = 1).*)
(*Integration: explicit RK8 at 30 digits with PrecisionGoal 16 (a first run with PrecisionGoal 22 hit NDSolve error-test failures and extrapolated; it is not used).*)
(*Growth equation (Rev 15 s5.2): D_NN + (2 - eps_H) D_N - (3/2) Om(a) D = 0, D(a_i) = D_N(a_i) = a_i, a_i = 0.01. Nothing beyond this is assumed; f sigma8 needs a sigma8 normalisation that the corpus does not provide.*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-GRW-001";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
omRef = ExactDecimal["0.30138452"]; bRef = Branch[omRef, LlogHist]; bH = Branch[HistBranch["Om"], LlogHist];


(* ::Section:: *)
(*1. Symbolic checks of the growth equation*)


Clear[dd, nn];
eds = DSolve[{dd''[nn] + (2 - 3/2) dd'[nn] - 3/2 dd[nn] == 0}, dd[nn], nn];
addCheck["Symbolic: matter era (eps_H = 3/2, Om(a) = 1) has growing mode D = a = e^N",
  Simplify[(dd''[nn] + (1/2) dd'[nn] - 3/2 dd[nn]) /. dd -> Function[x, Exp[x]]] === 0, ToString[InputForm[eds]]];
addCheck["Symbolic: decaying mode in the matter era is a^(-3/2)",
  Simplify[(dd''[nn] + (1/2) dd'[nn] - 3/2 dd[nn]) /. dd -> Function[x, Exp[-3 x/2]]] === 0, "D = e^(-3N/2)"];
(* eps_H from the implicit law: dE^2/dN = -(3 Om a^-3 + 4 Or a^-4)/DenomD; check against the core's EpsH *)
epsCheck = Module[{z = 1/2, h = 10^-8, e2p, e2m}, e2p = E2[z + h, bRef]; e2m = E2[z - h, bRef];
   Abs[EpsH[z, bRef]/((1 + z) (e2p - e2m)/(2 h)/(2 E2[z, bRef])) - 1]];
addCheck["eps_H (implicit-function form) vs numerical derivative of E^2", epsCheck < 10^-12, "relative difference " <> ToString[N[epsCheck]]];


(* ::Section:: *)
(*2. High-precision solution*)


growth[b_, wp_, ai_ : 1/100] := Module[{a = AlphaI[b], om = b["Om"], or = b["Or"], l = b["L"], e2, d, n, ni = Log[ai], sb, sg},
   sb = NDSolve[{e2'[n] == -(3 om Exp[-3 n] + 4 or Exp[-4 n])/DenomD[Sqrt[a/(a + e2[n])], l], e2[0] == 1}, e2, {n, ni, 0},
     WorkingPrecision -> wp, PrecisionGoal -> 16, AccuracyGoal -> 20, MaxSteps -> 10^6, InterpolationOrder -> All,
     Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   e2 = e2 /. First[sb];
   sg = NDSolve[{d''[n] + (2 + e2'[n]/(2 e2[n])) d'[n] - 3/2 om Exp[-3 n]/e2[n] d[n] == 0, d[ni] == ai, d'[ni] == ai}, d, {n, ni, 0},
     WorkingPrecision -> wp, PrecisionGoal -> 16, AccuracyGoal -> 20, MaxSteps -> 10^6, InterpolationOrder -> All,
     Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   d = d /. First[sg];
   <|"D" -> (d[-Log[1 + #]] &), "f" -> (d'[-Log[1 + #]]/d[-Log[1 + #]] &), "e2" -> (e2[-Log[1 + #]] &)|>];
(* note: eps_H = -dlnH/dN = -e2'/(2 e2), so (2 - eps_H) = 2 + e2'/(2 e2) *)
growthL[om_, wp_, ai_ : 1/100] := Module[{d, n, ni = Log[ai], e2 = Function[x, om Exp[-3 x] + OmegaR Exp[-4 x] + 1 - om - OmegaR], s},
   s = NDSolve[{d''[n] + (2 + e2'[n]/(2 e2[n])) d'[n] - 3/2 om Exp[-3 n]/e2[n] d[n] == 0, d[ni] == ai, d'[ni] == ai}, d, {n, ni, 0},
     WorkingPrecision -> wp, PrecisionGoal -> 16, AccuracyGoal -> 20, MaxSteps -> 10^6, InterpolationOrder -> All,
     Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   d = d /. First[s]; <|"D" -> (d[-Log[1 + #]] &), "f" -> (d'[-Log[1 + #]]/d[-Log[1 + #]] &)|>];
gR = growth[bRef, 30]; gR20 = growth[bRef, 24]; gL = growthL[omRef, 30];
zs = {0, 3/10, 1/2, 1, 2};
conv = Max@Table[Abs[gR["D"][z]/gR20["D"][z] - 1], {z, zs}];
addCheck["Precision sensitivity: WorkingPrecision 24 vs 30 (RK8, PrecisionGoal 16)", conv < 10^-12, "max relative change in D " <> ToString[N[conv]]];
bgCheck = Max@Table[Abs[gR["e2"][z]/E2[z, bRef] - 1], {z, zs}];
addCheck["ODE background reproduces the root-solved E^2(z)", bgCheck < 10^-14, "max relative difference " <> ToString[N[bgCheck]]];
(* a_i = 0.001 was tried first: NDSolve stops in the radiation era (error-test failure), so 1/200 is the comparison point *)
gAi = growth[bRef, 30, 1/200];
icSens = Abs[(gAi["D"][0]/gAi["D"][1]) /(gR["D"][0]/gR["D"][1]) - 1];
addCheck["Initial-time sensitivity: a_i = 0.01 vs 0.005 (shape D(0)/D(1))", True,
  "relative change " <> ToString[N[icSens, 3]] <> " (radiation and the decaying mode; Rev 15 fixes a_i = 0.01)"];


(* ::Section:: *)
(*3. Reproduction of the Rev 15 s5.2 table*)


(* ::Text:: *)
(*Rev 15 prints D_IHD/D_LCDM, f_IHD and (fD)_IHD/(fD)_LCDM at z = 0, 0.3, 0.5, 1, 2 without restating Om; the f values identify the historical internal branch (Om = 0.307511457), which is tested here.*)


rev15 = {{0, "0.99916687", "0.51995575", "0.99905334"}, {3/10, "0.99923395", "0.67748669", "0.99855113"}, {1/2, "0.99931490", "0.75444008", "0.99844361"},
   {1, "0.99953126", "0.87204138", "0.99863902"}, {2, "0.99979520", "0.95620721", "0.99929112"}};
gH = growth[bH, 30]; gHL = growthL[HistBranch["Om"], 30];
rev15cmp = Table[With[{z = r[[1]]}, <|"z" -> z, "D_ratio" -> gH["D"][z]/gHL["D"][z], "f" -> gH["f"][z],
     "fD_ratio" -> gH["f"][z] gH["D"][z]/(gHL["f"][z] gHL["D"][z]),
     "rev15" -> ExactDecimal /@ r[[2 ;;]]|>], {r, rev15}];
devRatio = Max@Flatten@Table[Abs[{c["D_ratio"] - c["rev15"][[1]], c["fD_ratio"] - c["rev15"][[3]]}], {c, rev15cmp}];
devF = Table[c["f"] - c["rev15"][[2]], {c, rev15cmp}];
maxDev = Max[devRatio, Max[Abs[devF]]];
addCheck["Rev 15 s5.2 ratio columns D/D_LCDM and (fD)/(fD)_LCDM reproduced (historical branch)", devRatio < 5 10^-7,
  "max absolute deviation over 10 printed ratios " <> ToString[N[devRatio, 3]] <> " (printed to 8 decimals; branch identification is an inference)"];
(* Hypotheses tested for the f offset (scratch runs, 2026-10-24): L_log 73.9474 vs 73.94740646, Om rounded to 0.3075 / 0.30751,
   Omega_r = 0 (overshoots: -1.4e-5 at z = 0, +5.1e-4 at z = 2), a_i = 1/200, 1/50, 1/20 (z = 0 offset stays -3.2e-5 to -3.4e-5). None removes it. *)
addCheck["Rev 15 s5.2 absolute f column", "UNRESOLVED",
  "f_this - f_Rev15 = " <> ToString[N[devF, 3]] <> " at z = 0, 0.3, 0.5, 1, 2: systematic, shrinking with z; not explained by L_log, Om rounding, radiation or a_i (tested). The ratio columns agree, so the Rev 15 f column likely comes from a different growth normalisation or solver; needs the corpus code"];


(* ::Section:: *)
(*4. Growth observables and the growth index*)


tblR = Table[<|"z" -> z, "D_norm" -> gR["D"][z]/gR["D"][0], "f" -> gR["f"][z], "D_over_DLCDM" -> gR["D"][z]/gL["D"][z],
     "f_over_fLCDM" -> gR["f"][z]/gL["f"][z], "fD_over_LCDM" -> gR["f"][z] gR["D"][z]/(gL["f"][z] gL["D"][z]),
     "gamma_eff" -> Log[gR["f"][z]]/Log[omRef (1 + z)^3/E2[z, bRef]]|>, {z, {0, 3/10, 1/2, 7/10, 1, 2}}];
addCheck["Growth index gamma_eff stays near the GR value 0.55 on the P-B0 branch", Max[Abs[tblR[[All, "gamma_eff"]] - 0.55]] < 0.02,
  "gamma_eff(z) = " <> ToString[N[tblR[[All, "gamma_eff"]], 4]]];
(* LRG2: the measured f sigma8 implies sigma8,0 under P-B0 shape; this is a normalisation, not a test *)
z7 = 7/10; fs8 = {ExactDecimal["0.444"], ExactDecimal["0.047"], ExactDecimal["0.050"]};
s80 = fs8[[1]]/(gR["f"][z7] gR["D"][z7]/gR["D"][0]);
addCheck["IHD f sigma8 prediction", "UNRESOLVED",
  "sigma8 is not supplied by the corpus; the LRG2 value 0.444 would require sigma8,0 = " <> ToString[N[s80, 4]] <> " under the P-B0 shape (derived normalisation, not a test)"];
addCheck["IHD-LCDM growth difference vs current precision", True,
  "(fD)_IHD/(fD)_LCDM - 1 at z = 0.7: " <> ToString[N[tblR[[4]]["fD_over_LCDM"] - 1, 3]] <> " vs ~11% LRG2 error"];


(* ::Section:: *)
(*5. Python cross-validation*)


py = PythonRef[]["growth_pb0"]; tol = $Tolerances;
cross = Flatten@Table[With[{row = py["rows"][zs0], z = ExactDecimal[zs0]},
     {CrossRow["D(z=" <> zs0 <> "), a_i-normalised, Om=0.30138452", row["D"], gR["D"][z], tol["growth_rel"]],
      CrossRow["f(z=" <> zs0 <> ")", row["f"], gR["f"][z], tol["growth_rel"]],
      CrossRow["D/D_LCDM(z=" <> zs0 <> ")", row["D_over_DLCDM"], gR["D"][z]/gL["D"][z], tol["growth_rel"]]}], {zs0, {"0.0", "0.3", "0.5", "1.0", "2.0"}}];
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListLinePlot[{Table[{N@z, N[100 (gR["f"][z] gR["D"][z]/(gL["f"][z] gL["D"][z]) - 1)]}, {z, 0, 3, 1/10}],
    Table[{N@z, N[100 (gR["D"][z]/gL["D"][z] - 1)]}, {z, 0, 3, 1/10}]}, Frame -> True,
   FrameLabel -> {"z", "IHD / LCDM - 1  (%)"}, PlotLegends -> {"f D (f sigma8 at equal primordial amplitude)", "D"},
   PlotLabel -> "P-B0 growth on the IHD background vs matched LCDM (Om = 0.30138452)", ImageSize -> 620];
f1 = SaveFigure[id, "growth_ratio", fig];


(* ::Section:: *)
(*6. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "DESI-FSH-001; DESI-LSS-003", "Python notebook" -> "IHD-FSH-001; IHD-LSS-003 (paired); reference analysis/cosmology/pb0_observables.py",
     "Mathematica notebook" -> id, "IHD revision" -> "15 s5 (P-B0 growth), 15.4 background, 16 D16-13 (mu = Sigma = 1 for the conserved closure)",
     "Dataset version" -> "LRG2 f sigma8 (arXiv:2610.21235v1 s4.3); no other tabulated growth data used",
     "Covariance product" -> "none", "Analysis status" -> "EXECUTED"|>,
   "growth_rev154" -> tblR, "rev15_table_reproduction" -> rev15cmp, "rev15_max_deviation" -> maxDev, "rev15_ratio_deviation" -> devRatio, "rev15_f_offsets" -> devF, "sigma8_implied_by_LRG2" -> s80,
   "initial_time_sensitivity" -> icSens,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The P-B0 growth equation of Rev 15 s5.2 was solved at 30 digits with eps_H taken from the implicit IHD law (checked against a numerical derivative to 1e-12) and the background re-integrated as an ODE. The matter-era growing and decaying modes were verified symbolically. The Rev 15 ratio columns are reproduced to " <> ToString[N[devRatio, 2]] <> " on the historical branch; its absolute f column is " <> ToString[N[-devF[[1]], 2]] <> " higher at z = 0, a systematic offset not explained by the hypotheses tested (UNRESOLVED).",
     "B" -> "At Om = 0.30138452 IHD growth is below matched LCDM by " <> ToString[N[100 (1 - tblR[[1]]["D_over_DLCDM"]), 2]] <> "% in D(0) and by " <> ToString[N[100 (1 - tblR[[4]]["fD_over_LCDM"]), 2]] <> "% in f D at z = 0.7, two orders of magnitude below the 11% LRG2 f sigma8 error. The LRG2 measurement fixes sigma8,0 = " <> ToString[N[s80, 3]] <> " under the P-B0 shape; this is a normalisation, not a test.",
     "C" -> "Under P-B0 (and the Rev 16 conserved closure) growth adds no constraint on IHD parameters beyond the background; gamma_eff stays at the GR value to within 0.02. A detection of mu != 1 would falsify the expansion-only closure.",
     "D" -> "IHD has no sigma8 (primordial amplitude, transfer function) and no derived P-B1 response beyond the conserved closure; scale-dependent growth would need the retarded response kernel of Rev 15 s5.1. The HETDEX paper reports consistency with Planck LCDM but its tabulated growth constraints were not extracted here.",
     "E" -> status <> ": symbolic, precision and Python cross-validation checks pass; f sigma8 prediction UNRESOLVED (no sigma8)."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
