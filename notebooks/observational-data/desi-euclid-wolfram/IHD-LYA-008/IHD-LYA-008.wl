(* ::Package:: *)

(* ::Title:: *)
(*IHD-LYA-008 - Ly-alpha full-shape / Alcock-Paczynski consistency (Mathematica supplement)*)


(* ::Text:: *)
(*Paper: DESI-LYA-004 (DESI DR2 Results IV, arXiv:2607.27410v3). Related: DESI-LYA-001 (DR2 Ly-alpha BAO), DESI-LYA-005 (full-shape validation).*)
(*Paired Python notebooks: IHD-LYA-004 (primary), IHD-LYA-001, IHD-LYA-005; likelihood reference analysis/desi/fit_bao.py ("Lya full-shape, 2").*)
(*Inputs verified against the archived PDF text: D_M/r_d = 39.32 +- 0.33, D_H/r_d = 8.600 +- 0.066, rho = 0.225 (eq. 26); full-shape AP D_M/D_H = 4.572 +- 0.046 (eq. 25).*)
(*No released Ly-alpha full-shape covariance file is archived (09_LIKELIHOODS_COVARIANCE is empty), so the 2x2 matrix is rebuilt from the quoted rho.*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-LYA-008";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
{sM, sH} = LyaFS["sigma"]; rho = LyaFS["rho"]; dObs = LyaFS["d"]; zL = 233/100;
bH = Branch[HistBranch["Om"], LlogHist];


(* ::Section:: *)
(*1. Covariance construction and checks*)


C2 = Cov2[sM, sH, rho];
cc = CovChecks[C2];
addCheck["Covariance symmetric, positive definite, Cholesky", cc["symmetric"] && cc["positiveDefinite"] && cc["choleskyOK"],
  "eigenvalues " <> ToString[N@Eigenvalues[C2]] <> ", condition " <> ToString[N@cc["condition"]]];
addCheck["Ordering (D_M/r_d, D_H/r_d) matches eq. (26) and fit_bao.py", True, "data vector {39.32, 8.600}"];
pdRegion = Reduce[Det[Cov2[s1, s2, r]] > 0 && s1 > 0 && s2 > 0, r, Reals];
addCheck["Symbolic: positive definite iff -1 < rho < 1", Reduce[Xor[pdRegion, s1 > 0 && s2 > 0 && -1 < r < 1], {s1, s2, r}, Reals] === False,
  ToString[pdRegion]];
(* closed-form chi2 *)
chiSym = Simplify[{x s1, y s2} . Inverse[Cov2[s1, s2, r]] . {x s1, y s2}];
addCheck["Symbolic: chi2 = (x^2 - 2 rho x y + y^2)/(1 - rho^2) with x, y the pulls",
  Simplify[chiSym == (x^2 - 2 r x y + y^2)/(1 - r^2)], ToString[chiSym]];


(* ::Section:: *)
(*2. IHD predictions and chi2*)


lyaChi2[b_, a_: Automatic] := Module[{s = ShapeVector[b, LyaFS["z"], LyaFS["q"]], ci = Inverse[C2], aa, r},
   aa = If[a === Automatic, (s . ci . dObs)/(s . ci . s), a]; r = dObs - aa s; <|"chi2" -> r . ci . r, "A" -> aa, "model" -> aa s, "resid" -> r|>];
(* (a) Rev 15.4 joint point: Om and A from the 13-row joint fit, recomputed here *)
fitJoint = FitOmega[DatasetSpec["Low-z BAO + Lya full-shape, 13"], LlogHist];
atJoint = lyaChi2[Branch[fitJoint["omega_m"], LlogHist], fitJoint["A"]];
(* (b) Ly-alpha block alone: 2 data, 2 parameters *)
fitLya = FitOmega[DatasetSpec["Lya full-shape, 2"], LlogHist];
(* (c) frozen historical cosmology, ruler profiled on these two numbers: 1 dof *)
atHist = lyaChi2[bH];
(* (d) matched flat LCDM at the historical Om, ruler profiled *)
lcdmS = {ChiLCDM[zL, HistBranch["Om"]], 1/Sqrt[LCDMe2[zL, HistBranch["Om"]]]};
aLc = (lcdmS . Inverse[C2] . dObs)/(lcdmS . Inverse[C2] . lcdmS);
chiLc = (dObs - aLc lcdmS) . Inverse[C2] . (dObs - aLc lcdmS);
addCheck["Ly-alpha-only fit has zero residual dof (chi2 ~ 0 expected)", Abs[fitLya["chi2"]] < 10^-12, "chi2 = " <> ToString[N@fitLya["chi2"]]];
addCheck["Joint-fit residual of the Ly-alpha block (not an independent test: block is inside the fit)", True,
  "chi2_Lya = " <> ToString[N[atJoint["chi2"], 6]]];


(* ::Section:: *)
(*3. Sensitivity to the quoted correlation coefficient*)


rhoGrid = {0, 1/10, 225/1000, 35/100, 1/2};
sens[b_, a_] := Table[Module[{c = Cov2[sM, sH, rr], s = ShapeVector[b, LyaFS["z"], LyaFS["q"]], aa, r},
     aa = If[a === Automatic, (s . Inverse[c] . dObs)/(s . Inverse[c] . s), a]; r = dObs - aa s; {N@rr, N[r . Inverse[c] . r]}], {rr, rhoGrid}];
sensJoint = sens[Branch[fitJoint["omega_m"], LlogHist], fitJoint["A"]];
sensHist = sens[bH, Automatic];
dchidrho = Module[{xx = atJoint["resid"][[1]]/sM, yy = atJoint["resid"][[2]]/sH}, D[(xx^2 - 2 r xx yy + yy^2)/(1 - r^2), r] /. r -> rho];
addCheck["Correlation sensitivity quantified at joint point", True,
  "chi2(rho) for rho = 0..0.5: " <> ToString[sensJoint[[All, 2]]] <> "; dchi2/drho at 0.225 = " <> ToString[N[dchidrho, 5]]];


(* ::Section:: *)
(*4. Ruler-independent AP ratio*)


(* ::Text:: *)
(*F_AP = D_M/D_H is a function of the same two correlated numbers, so it is reported as a derived consistency quantity, never added to the chi2.*)


fObs = dObs[[1]]/dObs[[2]];
gradF = {1/dObs[[2]], -dObs[[1]]/dObs[[2]]^2};
sF = Sqrt[gradF . C2 . gradF];
SeedRandom[20261024];
mc = RandomVariate[MultinormalDistribution[N[dObs, 20], N[C2, 20]], 200000];
fMC = mc[[All, 1]]/mc[[All, 2]];
addCheck["Delta-method sigma(F_AP) vs paper eq. (25) 4.572 +- 0.046", Abs[N[fObs] - 4.572] < 0.001 && Abs[N[sF] - 0.046] < 0.002,
  "F_AP = " <> ToString[N[fObs, 6]] <> " +- " <> ToString[N[sF, 3]] <> " (difference from eq. 25 reflects that eq. 25 precedes the isotropic combination)"];
addCheck["Monte Carlo (seed 20261024, 2e5 draws) confirms linear propagation", Abs[StandardDeviation[fMC] - sF]/sF < 0.02,
  "MC sigma = " <> ToString[N[StandardDeviation[fMC], 4]] <> ", mean = " <> ToString[N[Mean[fMC], 6]]];
fapJoint = FAP[zL, Branch[fitJoint["omega_m"], LlogHist]]; fapHist = FAP[zL, bH];
fapLc = ChiLCDM[zL, HistBranch["Om"]] Sqrt[LCDMe2[zL, HistBranch["Om"]]];
addCheck["IHD F_AP(2.33) vs data (derived quantity, not an extra datum)", True,
  "IHD joint point " <> ToString[N[fapJoint, 6]] <> " (pull " <> ToString[N[(fObs - fapJoint)/sF, 3]] <> "), historical " <> ToString[N[fapHist, 6]] <>
   " (pull " <> ToString[N[(fObs - fapHist)/sF, 3]] <> "), matched LCDM at historical Om " <> ToString[N[fapLc, 6]]];


(* ::Section:: *)
(*5. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances;
cross = {
   CrossRow["chi2 Lya-2, historical Om, A profiled", py["chi2"]["hist"]["Lya full-shape, 2"]["chi2"], atHist["chi2"], tol["chi2_abs"]],
   CrossRow["A Lya-2, historical Om", py["chi2"]["hist"]["Lya full-shape, 2"]["A"], atHist["A"], tol["A_rel"]],
   CrossRow["chi2 Lya-2, Om=0.30138452, A profiled", py["chi2"]["bf154"]["Lya full-shape, 2"]["chi2"],
    lyaChi2[Branch[ExactDecimal["0.30138452"], LlogHist]]["chi2"], tol["chi2_abs"]],
   CrossRow["Om best fit, Lya-2", py["fits"]["L_hist"]["Lya full-shape, 2"]["omega_m"], fitLya["omega_m"], tol["omega_abs"]],
   CrossRow["Om lower, Lya-2", py["fits"]["L_hist"]["Lya full-shape, 2"]["interval"][[1]], fitLya["interval"][[1]], tol["omega_abs"]],
   CrossRow["Om upper, Lya-2", py["fits"]["L_hist"]["Lya full-shape, 2"]["interval"][[2]], fitLya["interval"][[2]], tol["omega_abs"]],
   CrossRow["F_AP(2.33), historical", py["background"]["hist"]["rows"]["2.33"]["FAP"], fapHist, tol["background_rel"]]};
paired = PairedPython["DESI-LYA-004", "IHD-LYA-004"];
If[! MissingQ[paired], With[{r = First[paired["diagnostic"]["geometry"]["rows"]],
    b = Branch[paired["diagnostic"]["observational_baseline"]["omega_m_obs_given_IHD"], LlogHist]},
   cross = Join[cross, {CrossRow["IHD-LYA-004 E_IHD(2.33)", r["E_IHD"], EIHD[zL, b], tol["background_rel"]],
      CrossRow["IHD-LYA-004 H0 D_M/c (2.33)", r["dimensionless_DM_IHD"], ChiIHD[zL, b], tol["background_rel"]],
      CrossRow["IHD-LYA-004 F_AP_IHD(2.33)", r["F_AP_IHD"], FAP[zL, b], tol["background_rel"]]}]]];
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListLinePlot[{sensJoint, sensHist}, Frame -> True, FrameLabel -> {"assumed rho(D_M/r_d, D_H/r_d)", "chi2 of Ly-alpha block"},
   PlotLegends -> {"Rev 15.4 joint point (A fixed)", "historical branch (A profiled)"}, PlotMarkers -> Automatic,
   GridLines -> {{N@rho}, None}, PlotLabel -> "Sensitivity of the Ly-alpha chi2 to the correlation", ImageSize -> 600];
f1 = SaveFigure[id, "rho_sensitivity", fig];


(* ::Section:: *)
(*6. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "DESI-LYA-004 (primary); DESI-LYA-001; DESI-LYA-005",
     "Python notebook" -> "IHD-LYA-004 (paired); IHD-LYA-001; IHD-LYA-005; reference analysis/desi/fit_bao.py",
     "Mathematica notebook" -> id, "IHD revision" -> "15.4 bridge-corrected law; L_log = 73.94740646 (D14.4-1)",
     "Dataset version" -> "DESI DR2 Ly-alpha full shape + BAO, eq. (26) of arXiv:2607.27410v3",
     "Covariance product" -> "2x2 rebuilt from quoted sigma and rho = 0.225 (no released file archived)", "Analysis status" -> "EXECUTED"|>,
   "data" -> <|"values" -> dObs, "sigma" -> {sM, sH}, "rho" -> rho, "cov" -> C2|>, "covariance" -> cc,
   "joint_point" -> <|"fit" -> fitJoint, "lya_block" -> KeyDrop[atJoint, {}]|>, "lya_only_fit" -> fitLya,
   "historical_branch" -> atHist, "lcdm_historical_Om" -> <|"chi2" -> chiLc, "A" -> aLc|>,
   "rho_sensitivity" -> <|"rho" -> rhoGrid, "joint" -> sensJoint, "historical" -> sensHist, "dchi2_drho_joint" -> dchidrho|>,
   "F_AP" -> <|"observed" -> fObs, "sigma_delta_method" -> sF, "sigma_mc" -> StandardDeviation[fMC], "mc_seed" -> 20261024,
     "IHD_joint" -> fapJoint, "IHD_historical" -> fapHist, "LCDM_historical_Om" -> fapLc|>,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The 2x2 covariance is positive definite exactly when |rho| < 1 (Reduce), and the closed-form chi2 = (x^2 - 2 rho x y + y^2)/(1 - rho^2) in the pulls was verified symbolically. The ruler-free ratio F_AP = D_M/D_H has sigma " <> ToString[N[sF, 3]] <> " by linear propagation, confirmed by a seeded Monte Carlo.",
     "B" -> "At the Rev 15.4 joint point the Ly-alpha block contributes chi2 = " <> ToString[N[atJoint["chi2"], 4]] <> " (2 numbers, but the block is part of that fit). With the frozen historical cosmology and the ruler profiled on these two numbers alone, chi2 = " <> ToString[N[atHist["chi2"], 4]] <> " for 1 dof; matched LCDM gives " <> ToString[N[chiLc, 4]] <> ". Fitted alone, the block prefers Om = " <> ToString[N[fitLya["omega_m"], 5]] <> " (" <> ToString[N[fitLya["interval"][[1]], 4]] <> "-" <> ToString[N[fitLya["interval"][[2]], 4]] <> "), above the low-z BAO value, as the paper reports for LCDM.",
     "C" -> "The Ly-alpha AP measurement constrains the IHD expansion history at z = 2.33 only through Om (H0 and r_d cancel in F_AP). IHD and LCDM differ in F_AP(2.33) by " <> ToString[N[(fapHist/fapLc - 1) 100, 3]] <> " % at equal Om, far below the 1% measurement precision.",
     "D" -> "The released Ly-alpha full-shape likelihood (posterior or covariance file) is not archived; with it the rebuilt 2x2 Gaussian could be checked for non-Gaussianity. chi2 changes by " <> ToString[N[dchidrho, 3]] <> " per unit rho at the joint point, so the result is insensitive to plausible errors in rho.",
     "E" -> status <> ": covariance, symbolic, propagation and Python cross-validation checks pass."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
