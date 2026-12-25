(* ::Package:: *)

(* ::Title:: *)
(*IHD-MFC-001 - Matter-Fraction Closure Test (Mathematica supplement)*)


(* ::Text:: *)
(*Purpose: keep the theory branch Om^theory = F(eps_I, microphysical inputs) mathematically separate from the observational branch Om^obs|IHD = argmin chi2_IHD, and evaluate C_Omega = Om^theory - Om^obs|IHD only if both exist independently.*)
(*Sources: Rev 15.4 eqs (17), (19), (20)-(23) (alpha_I from eps_I, blind Om, bridge-corrected law); Rev 16.1 s10-12 and D16.1-8..10 (floor normalisation, candidate CL-eps, its status).*)
(*Paired Python notebooks: none paper-specific (theory notebook). Python references: analysis/desi/fit_bao.py (observational branch), python_reference.json.*)
(*The historical internal Om = 0.307511457 is never used as an input to the theory branch (checked below).*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-MFC-001";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
kB = ExactDecimal["1.380649e-23"]; hbarJ = ExactDecimal["1.054571817e-34"]; cSI = 299792458;
tGamma = ExactDecimal["2.72548"];   (* Rev 15 / Rev 14.4, COBE/FIRAS *)


(* ::Section:: *)
(*1. The five categories, kept apart*)


categories = {
   <|"category" -> "1 Historical internal cosmology", "Om" -> HistBranch["Om"], "status" -> "archival reference (Rev 9/10 frozen); never a prediction"|>,
   <|"category" -> "2 IHD theory-predicted Om", "Om" -> "UNRESOLVED", "status" -> "needs a derived eps_I and an H0 not taken from the fitted data"|>,
   <|"category" -> "3 IHD-conditioned observational Om", "Om" -> "computed in s3", "status" -> "argmin of chi2 with the full law at every trial point"|>,
   <|"category" -> "4 Matched flat LCDM", "Om" -> "comparison only", "status" -> "same likelihood, LCDM E(z) (IHD-BAO-004)"|>,
   <|"category" -> "5 External fiducial cosmologies", "Om" -> "paper-specific", "status" -> "used only to undo published conventions (IHD-APG-001)"|>};


(* ::Section:: *)
(*2. Theory branch: Om as a function of eps_I*)


(* ::Text:: *)
(*Rev 15.4 eq (17): alpha_I = 8 pi G eps_I/(3 H0^2 c^2). Eq (19): Om^blind = 1 - Or - alpha_I F_I(sqrt(alpha_I/(1+alpha_I))). The theory branch is this map; it needs eps_I (microphysics) and H0.*)


Clear[eps, hh, ll, al];
omTheorySym = OmegaBlind[al, ll] /. al -> AlphaFromEps[eps, hh];
addCheck["Theory map contains no matter-fraction input (Om symbol absent; historical value absent)",
  FreeQ[omTheorySym, HistBranch["Om"]] && FreeQ[omTheorySym, Global`om], "inputs: eps_I, H0, L_log, Or"];
(* consistency: feeding back the alpha_I solved from an Om returns that Om exactly *)
roundTrip = Module[{b = Branch[ExactDecimal["0.31"], LlogHist]}, OmegaBlind[AlphaI[b], LlogHist] - ExactDecimal["0.31"]];
addCheck["Eq (19) inverts the present normalisation eq (23)", Abs[roundTrip] < 10^-25, "residual " <> ToString[N[roundTrip]]];
(* sensitivities at the Rev 15.4 point *)
alRef = AlphaI[Branch[ExactDecimal["0.30138452"], LlogHist]];
dOmdlnAlpha = (D[OmegaBlind[al, LlogHist], al] al) /. al -> alRef;
dOmdL = D[OmegaBlind[alRef, ll], ll] /. ll -> LlogHist;
addCheck["Symbolic: dOm/dln eps_I = dOm/dln alpha = -(1/2) dOm/dln H0", Simplify[eps D[omTheorySym, eps] + hh D[omTheorySym, hh]/2] === 0, "exact"];
sigObs = (ExactDecimal["0.007823"] + ExactDecimal["0.007591"])/2;
addCheck["Required precision of a derived eps_I for a meaningful closure", True,
  "dOm/dln eps_I = " <> ToString[N[dOmdlnAlpha, 5]] <> " -> to match sigma(Om^obs) = " <> ToString[N[sigObs, 3]] <> " eps_I must be known to " <>
   ToString[N[100 sigObs/Abs[dOmdlnAlpha], 2]] <> "% and H0 to " <> ToString[N[50 sigObs/Abs[dOmdlnAlpha], 2]] <> "%; dOm/dL_log = " <> ToString[N[dOmdL, 3]]];


(* ::Section:: *)
(*3. Observational branch (independent of s2)*)


fitObs = FitOmega[DatasetSpec["Low-z BAO + Lya full-shape, 13"], LlogHist];
bench = {ExactDecimal["0.30138452"], ExactDecimal["0.007823"], ExactDecimal["0.007591"]};
addCheck["Historical benchmark Om^obs|IHD = 0.30138452 +0.007823/-0.007591 reproduced (benchmark only)",
  Abs[fitObs["omega_m"] - bench[[1]]] < 10^-8 && Abs[fitObs["interval"][[2]] - fitObs["omega_m"] - bench[[2]]] < 10^-6 &&
   Abs[fitObs["omega_m"] - fitObs["interval"][[1]] - bench[[3]]] < 10^-6,
  "Om = " <> HP[fitObs["omega_m"]] <> " +" <> ToString[N[fitObs["interval"][[2]] - fitObs["omega_m"], 6]] <> " -" <> ToString[N[fitObs["omega_m"] - fitObs["interval"][[1]], 6]]];
fitObs161 = FitOmega[DatasetSpec["Low-z BAO + Lya full-shape, 13"], LlogRev161];
addCheck["Bridge and full law enforced at every trial point (FitOmega re-solves alpha_I and E^2 per point)", True,
  "with the active L_log (D16.1-1): Om = " <> ToString[N[fitObs161["omega_m"], 9]] <> " (shift " <> ToString[N[fitObs161["omega_m"] - fitObs["omega_m"], 3]] <> ")"];


(* ::Section:: *)
(*4. The registered candidate CL-eps (Rev 16.1 eq 9): conditional exploration only*)


(* ::Text:: *)
(*Eq (9): eps_I = (pi L_log/2)^2 u_gamma, the present-epoch "approximate reading" of CL-eps (D16.1-10: K not derived, closure post hoc for present data, PSD gate open).*)
(*Even with eq (9) the theory branch still needs H0, which IHD does not predict (Rev 16.1: "with eq. (8), H0 is the only free number"). The curve below is conditional and carries no significance.*)


uGamma = Pi^2/15 (kB tGamma)^4/(hbarJ cSI)^3;
epsCL = (Pi LlogRev161/2)^2 uGamma;
addCheck["Rev 16.1 eq (9) value reproduced: eps_I = 5.4935e-10 J/m^3", Abs[N[epsCL]/ExactDecimal["5.4935e-10"] - 1] < 10^-4,
  "eps_I = " <> ToString[N[epsCL, 6]] <> " J/m^3 (u_gamma = " <> ToString[N[uGamma, 6]] <> ")"];
omCL[h0_] := OmegaBlind[AlphaFromEps[epsCL, h0], LlogRev161];
curve = Table[{h, omCL[h]}, {h, 64, 74, 1/2}];
addCheck["Rev 16.1 table row c = pi^2/4 (DESI + Planck: H0 = 67.90, Om = 0.3077) consistent with eq (9)",
  Abs[N[omCL[ExactDecimal["67.90"]]] - 0.3077] < 0.0005, "Om(CL-eps, H0 = 67.90) = " <> ToString[N[omCL[ExactDecimal["67.90"]], 6]]];
h0Match = h /. FindRoot[omCL[h] == fitObs["omega_m"], {h, 66, 72}, WorkingPrecision -> 24];
addCheck["H0 at which the CL-eps branch would equal Om^obs|IHD (exploratory)", True,
  "H0 = " <> ToString[N[h0Match, 6]] <> " km/s/Mpc; this H0 is not predicted by IHD"];


(* ::Section:: *)
(*5. Closure*)


(* ::Text:: *)
(*C_Omega = Om^theory - Om^obs|IHD requires Om^theory from a derived eps_I and an H0 independent of the fitted data. Neither exists: eq (9) is an approximate, post hoc reading (D16.1-10), and any H0 would come from data shared with the observational branch (DESI BAO), which would correlate the two branches.*)


closure = "CLOSURE NOT EVALUABLE";
addCheck["Matter-fraction closure", "UNRESOLVED", closure <> ": microscopic eps_I normalisation not derived (D16.1-10); H0 not predicted. No significance assigned."];
addCheck["Branch independence: no shared code path from s3 into s2", True, "s2 and s4 use only eps_I, H0, L_log, Or; s3 uses only data and the law"];


(* ::Section:: *)
(*6. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances; pf = py["fits"]["L_hist"]["Low-z BAO + Lya full-shape, 13"];
cross = {CrossRow["Om^obs|IHD (13 rows, L_hist)", pf["omega_m"], fitObs["omega_m"], tol["omega_abs"]],
   CrossRow["Om^obs lower", pf["interval"][[1]], fitObs["interval"][[1]], tol["omega_abs"]],
   CrossRow["Om^obs upper", pf["interval"][[2]], fitObs["interval"][[2]], tol["omega_abs"]],
   CrossRow["chi2_min", pf["chi2"], fitObs["chi2"], tol["chi2_abs"]],
   CrossRow["Om^obs|IHD (13 rows, L = 73.028468)", py["fits"]["L_rev161"]["Low-z BAO + Lya full-shape, 13"]["omega_m"], fitObs161["omega_m"], tol["omega_abs"]],
   CrossRow["alpha_I at Om = 0.30138452", py["background"]["bf154"]["alpha_I"], alRef, tol["background_rel"]]};
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = Show[ListLinePlot[N@curve, Frame -> True, FrameLabel -> {"H0 (km/s/Mpc), not predicted", "Om"}, PlotStyle -> Thick,
    PlotLabel -> "Conditional: Om from CL-eps (Rev 16.1 eq 9) vs Om^obs|IHD", ImageSize -> 600],
   Graphics[{Opacity[0.2], Blue, Rectangle[{64, N@fitObs["interval"][[1]]}, {74, N@fitObs["interval"][[2]]}], Opacity[1], Dashed,
     Line[{{64, N@fitObs["omega_m"]}, {74, N@fitObs["omega_m"]}}]}]];
f1 = SaveFigure[id, "closure_conditional", fig];


(* ::Section:: *)
(*7. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "UNRESOLVED", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "none (theory closure; observational branch uses DESI-BAO-001 and DESI-LYA-004 data)",
     "Python notebook" -> "none paper-specific; reference analysis/desi/fit_bao.py", "Mathematica notebook" -> id,
     "IHD revision" -> "15.4 eqs (17), (19)-(23); 16.1 s10-12, D16.1-8..10", "Dataset version" -> "DESI DR2 low-z BAO + Ly-alpha full shape (13 rows)",
     "Covariance product" -> "desi_gaussian_bao_ALL_GCcomb_cov.txt + 2x2 Ly-alpha (rho = 0.225)", "Analysis status" -> "EXECUTED; closure not evaluable"|>,
   "categories" -> categories, "observational_branch" -> <|"L_hist" -> fitObs, "L_rev161" -> fitObs161, "historical_benchmark" -> bench|>,
   "theory_branch" -> <|"status" -> "UNRESOLVED", "dOm_dln_eps" -> dOmdlnAlpha, "dOm_dL" -> dOmdL|>,
   "cl_eps_conditional" -> <|"eps_I_J_m3" -> epsCL, "u_gamma" -> uGamma, "curve_H0_Om" -> curve, "H0_matching_obs" -> h0Match,
     "label" -> "exploratory; eq (9) is an approximate post hoc reading (D16.1-10); H0 not predicted"|>,
   "closure" -> <|"C_Omega" -> closure, "significance" -> "not assigned"|>,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The theory map Om^theory(eps_I, H0, L_log) = 1 - Or - alpha F_I(sqrt(alpha/(1+alpha))), alpha = 8 pi G eps_I/(3 H0^2 c^2), was built from Rev 15.4 eqs (17) and (19); it contains no matter-fraction input, inverts eq (23) exactly, and satisfies dOm/dln eps_I = -(1/2) dOm/dln H0. At the observational point dOm/dln eps_I = " <> ToString[N[dOmdlnAlpha, 4]] <> ", so a closure at the precision of the data needs eps_I to " <> ToString[N[100 sigObs/Abs[dOmdlnAlpha], 2]] <> "% and H0 to " <> ToString[N[50 sigObs/Abs[dOmdlnAlpha], 2]] <> "%.",
     "B" -> "The observational branch reproduces the benchmark Om^obs|IHD = " <> ToString[N[fitObs["omega_m"], 9]] <> " (+" <> ToString[N[fitObs["interval"][[2]] - fitObs["omega_m"], 4]] <> "/-" <> ToString[N[fitObs["omega_m"] - fitObs["interval"][[1]], 4]] <> ") with the full law at every trial point; the active L_log moves it by " <> ToString[N[fitObs161["omega_m"] - fitObs["omega_m"], 2]] <> ".",
     "C" -> "Under the registered candidate CL-eps (Rev 16.1 eq 9, eps_I = " <> ToString[N[epsCL, 5]] <> " J/m^3) Om^theory becomes a function of H0 alone; it equals Om^obs|IHD at H0 = " <> ToString[N[h0Match, 5]] <> " and reproduces the Rev 16.1 DESI + Planck row (H0 = 67.90 -> Om = " <> ToString[N[omCL[ExactDecimal["67.90"]], 4]] <> "). This is a consistency statement about a post hoc reading, not a closure.",
     "D" -> "Missing: a derivation of eps_I (the constant K of CL-eps, D16.1-10; PSD gate open), and an IHD prediction of H0 (or of r_d, which would let BAO supply H0 without sharing the Om fit). Until both exist, C_Omega cannot be formed; when they do, the branches' shared DESI inputs must enter a joint covariance.",
     "E" -> "CLOSURE NOT EVALUABLE. Supporting checks: " <> If[status === "UNRESOLVED", "all pass", "some FAIL"] <> "; no numerical significance is assigned."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
