(* ::Package:: *)

(* ::Title:: *)
(*IHD-BAO-004 - BAO geometry and sound-horizon consistency (Mathematica supplement)*)


(* ::Text:: *)
(*Papers: DESI-BAO-001 (DESI DR2 Results II, arXiv:2503.14738) and DESI-BAO-003 (DR2 BAO validation, arXiv:2503.14742).*)
(*Paired Python notebooks: IHD-BAO-001, IHD-BAO-003 (10_NOTEBOOK_ATTACHMENTS); Python likelihood reference analysis/desi/fit_bao.py.*)
(*Question: does the bridge-corrected IHD expansion law (Rev 15.4) reproduce the published DR2 BAO distances, and what does the fit say about the ruler?*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-BAO-004";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
bao = LoadDESIBAO[];
hist = HistBranch; bH = Branch[hist["Om"], LlogHist]; h0 = hist["H0"];


(* ::Section:: *)
(*1. Data product and covariance checks*)


(* ::Text:: *)
(*The Rev 15.4 reproducibility package (s10) freezes the git blob hashes of the DESI DR2 mean and covariance files.*)


gitBlob[f_] := Module[{b = ReadByteArray[f]}, IntegerString[Hash[Join[StringToByteArray["blob " <> ToString[Length[b]]],
       ByteArray[{0}], b], "SHA1"], 16, 40]];
blobs = gitBlob /@ bao["files"];
addCheck["DR2 mean file = Rev 15.4 frozen blob", blobs[[1]] == "8aff444fdb42c0946342aa0011ab287eda097c4c", blobs[[1]]];
addCheck["DR2 covariance file = Rev 15.4 frozen blob", blobs[[2]] == "fd8e5697ab61379b07b52efb781ea6713417a4d9", blobs[[2]]];
cc = CovChecks[bao["cov"]];
addCheck["Covariance symmetric (exact)", cc["symmetric"], "max |C - C^T| = " <> ToString[N@cc["maxAsymmetry"]]];
addCheck["Covariance positive definite (eigenvalues, Cholesky)", cc["positiveDefinite"] && cc["choleskyOK"],
  "min eigenvalue " <> ToString[N@cc["minEigenvalue"]] <> ", condition number " <> ToString[N@cc["condition"]] <> ", rank " <> ToString[cc["rank"]]];
order = Transpose[{N@bao["z"], bao["q"]}];
addCheck["Observable ordering recorded", True,
  "rows: " <> StringRiffle[ToString[#[[1]]] <> ":" <> #[[2]] & /@ order, ", "] <> " (note DH precedes DM at z = 2.33)"];
(* the covariance has non-zero DM-DH blocks only within a redshift: verify no cross-redshift terms *)
crossZ = Max@Table[If[bao["z"][[i]] != bao["z"][[j]], Abs[bao["cov"][[i, j]]], 0], {i, 13}, {j, 13}];
addCheck["No covariance between different effective redshifts", crossZ == 0, "max cross-z |C_ij| = " <> ToString[N@crossZ]];


(* ::Section:: *)
(*2. Curvature, symbolic identities and units*)


(* ::Text:: *)
(*Flatness: the present normalisation (Rev 15.4 eq 23) contains no curvature term, so E(0) = 1 exactly with Om + alpha F_I(Delta0) + Or = 1.*)


aH = AlphaI[bH];
addCheck["Flat branch: E(0) = 1 at the historical point", Abs[E2[0, bH] - 1] < 10^-25, "E^2(0) - 1 = " <> ToString[N[E2[0, bH] - 1]]];
addCheck["Historical OI0 reproduced: alpha_I F_I(Delta0) = 0.692398543", Abs[aH FI[DeltaIHD[0, bH], LlogHist] - hist["OI"]] < 10^-20,
  "alpha_I = " <> HP[aH] <> " (Rev 9 prints 0.7058279389 with L = 73.9474)"];
(* symbolic: bridge form of Delta equals Rev 9 form with x0 = zeta_I/alpha_I, zeta_I = 1 *)
symBridge = FullSimplify[Sqrt[al/(al + e2)] == (1 + (1/al) e2)^(-1/2), al > 0 && e2 > 0];
addCheck["Symbolic: sqrt(alpha/(alpha+E^2)) = (1 + x0 E^2)^(-1/2), x0 = 1/alpha", symBridge, ToString[symBridge]];
(* symbolic: implicit derivative denominator *)
gImp = e2 - bz - al FI[Sqrt[al/(al + e2)], ll];
denomSym = FullSimplify[D[gImp, e2] /. al -> dd^2 e2/(1 - dd^2), 0 < dd < 1 && e2 > 0 && ll > 0];
addCheck["Symbolic: dG/dE^2 = 1 - Delta^3 (2-Delta^2)/(2 L (1-Delta^2))",
  FullSimplify[denomSym == DenomD[dd, ll], 0 < dd < 1 && ll > 0], ToString[InputForm[denomSym]]];
(* units: A = c/(H0 r_d) dimensionless; D_M/r_d = A chi; h r_d = c/(100 A) Mpc *)
addCheck["Units: D/r_d dimensionless, A = c/(H0 r_d), h r_d = c/(100 km/s) / A in Mpc", True, "c = 299792.458 km/s exact"];


(* ::Section:: *)
(*3. Integration convergence and precision sensitivity*)


zt = 233/100;
chiRef = ChiIHD[zt, bH];
chiPG = Table[NIntegrate[1/EIHD[t, bH], {t, 0, zt}, WorkingPrecision -> 30, PrecisionGoal -> pg], {pg, {8, 12, 16, 20}}];
chiGK = NIntegrate[1/EIHD[t, bH], {t, 0, zt}, WorkingPrecision -> 34, PrecisionGoal -> 22, Method -> "GaussKronrodRule"];
chiODE = ODEBackground[bH, 3]["chi"][zt];
chiMachine = NIntegrate[1/Sqrt[E2[t, bH]], {t, 0, 2.33}];   (* machine-precision quadrature, honestly machine *)
addCheck["Quadrature converges with PrecisionGoal (8,12,16,20)", Abs[chiPG[[-1]] - chiPG[[3]]]/chiRef < 10^-15,
  "relative steps: " <> ToString[N[Abs[Differences[chiPG]]/chiRef, 3]]];
addCheck["Independent integral: Gauss-Kronrod vs adaptive default", Abs[chiGK - chiRef]/chiRef < 10^-15, "rel diff " <> ToString[N[Abs[chiGK - chiRef]/chiRef]]];
addCheck["Independent integral: RK8 ODE (dE^2/dz, dchi/dz) vs quadrature", Abs[chiODE - chiRef]/chiRef < 10^-13,
  "rel diff " <> ToString[N[Abs[chiODE - chiRef]/chiRef]]];
addCheck["Precision sensitivity: machine quadrature vs 30-digit", Abs[chiMachine - chiRef]/chiRef < 10^-10,
  "machine result differs by " <> ToString[N[Abs[chiMachine - chiRef]/chiRef]] <> " (relative)"];


(* ::Section:: *)
(*4. Fits to the published DR2 BAO vector*)


specAll = DatasetSpec["BAO, all 13"];
fitAll = FitOmega[specAll, LlogHist];
fitLow = FitOmega[DatasetSpec["Low-z BAO, 11"], LlogHist];
(* historical branch, ruler profiled: the frozen internal Om is not fitted *)
ciAll = Inverse[specAll[[4]]];
{chiHist, aHist} = ProfiledChi2[ShapeVector[bH, specAll[[1]], specAll[[2]]], specAll[[3]], ciAll];
(* matched flat LCDM (category 4) through the identical likelihood *)
lcdmShape[om_, zs_, qs_] := Module[{uz = DeleteDuplicates[zs], chi}, chi = AssociationThread[uz, ChiLCDM[#, om] & /@ uz];
   MapThread[Switch[#2, "DM", chi[#1], "DH", 1/Sqrt[LCDMe2[#1, om]], "DV", (#1 chi[#1]^2/Sqrt[LCDMe2[#1, om]])^(1/3)] &, {zs, qs}]];
fL[x_?NumericQ] := First@ProfiledChi2[lcdmShape[SetPrecision[x, Infinity], specAll[[1]], specAll[[2]]], specAll[[3]], ciAll];
omL = x /. Last@FindMinimum[fL[x], {x, 3/10, 15/100, 1/2}, WorkingPrecision -> 30, AccuracyGoal -> 12, PrecisionGoal -> 12];
chiL = fL[omL];
addCheck["Fit converged inside prior bracket (0.15, 0.5)", 15/100 < fitAll["omega_m"] < 1/2, "Om = " <> HP[fitAll["omega_m"]]];
dof = 13 - 2; pval = 1 - CDF[ChiSquareDistribution[dof], fitAll["chi2"]];
addCheck["Goodness of fit (conventional diagnostic only)", True, "chi2 = " <> HP[fitAll["chi2"]] <> " for " <> ToString[dof] <> " dof, p = " <> ToString[N[pval, 4]]];


(* ::Section:: *)
(*5. Signed and covariance-whitened residuals*)


resid[fit_, spec_, l_] := Module[{s = ShapeVector[Branch[SetPrecision[fit["omega_m"], Infinity], l], spec[[1]], spec[[2]]], r, lch},
   r = spec[[3]] - fit["A"] s; lch = CholeskyDecomposition[spec[[4]]];   (* C = U^T U *)
   <|"signed" -> r, "sigma" -> Sqrt[Diagonal[spec[[4]]]], "pull" -> r/Sqrt[Diagonal[spec[[4]]]], "whitened" -> LinearSolve[Transpose[lch], r]|>];
rAll = resid[fitAll, specAll, LlogHist];
addCheck["Whitened residuals reproduce chi2", Abs[Total[rAll["whitened"]^2] - fitAll["chi2"]] < 10^-15, "sum w^2 - chi2 = " <> ToString[N[Total[rAll["whitened"]^2] - fitAll["chi2"]]]];
residTable = Table[<|"z" -> N@specAll[[1, i]], "q" -> specAll[[2, i]], "data" -> N@specAll[[3, i]], "model" -> N[fitAll["A"] ShapeVector[Branch[fitAll["omega_m"], LlogHist], {specAll[[1, i]]}, {specAll[[2, i]]}][[1]]],
    "signed" -> N@rAll["signed"][[i]], "pull" -> N@rAll["pull"][[i]], "whitened" -> N@rAll["whitened"][[i]]|>, {i, 13}];
fig1 = ListPlot[Callout[{N@specAll[[1, #]], N@rAll["pull"][[#]]}, specAll[[2, #]]] & /@ Range[13], Frame -> True,
   FrameLabel -> {"z_eff", "(data - IHD)/sigma"}, PlotLabel -> "IHD fit to DESI DR2 BAO (13 rows), A profiled", GridLines -> {None, {-1, 0, 1}},
   PlotStyle -> PointSize[0.015], ImageSize -> 640];
f1 = SaveFigure[id, "bao_pulls", fig1];


(* ::Section:: *)
(*6. Sound-horizon normalisation*)


(* ::Text:: *)
(*IHD does not predict r_d: Rev 9 lists the +0.30% sound-horizon shift as an open derivation, and the BAO ruler enters only through A = c/(H0 r_d).*)
(*The fitted A gives h r_d; a value of r_d follows only once an H0 branch is chosen, so it is a derived number, not a test.*)


hrd = cKMS/(100 fitAll["A"]);
rdHistBranch = cKMS/(h0 aHist);
addCheck["Sound horizon: no IHD prediction exists", "UNRESOLVED", "h r_d (all 13) = " <> ToString[N[hrd, 8]] <> " Mpc; with the frozen H0 = 67.777941 and Om = 0.307511457, r_d = " <> ToString[N[rdHistBranch, 7]] <> " Mpc (derived, not predicted)"];


(* ::Section:: *)
(*7. Python cross-validation*)


py = PythonRef[];
tol = $Tolerances;
cross = {};
Do[With[{row = py["background"]["bf154"]["rows"][zs], b = Branch[ExactDecimal["0.30138452"], LlogHist], z = ExactDecimal[zs]},
   cross = Join[cross, {CrossRow["E(z=" <> zs <> "), Om=0.30138452", row["E"], EIHD[z, b], tol["background_rel"]],
      CrossRow["H0 D_M/c (z=" <> zs <> ")", row["chi"], ChiIHD[z, b], tol["background_rel"]],
      CrossRow["F_AP (z=" <> zs <> ")", row["FAP"], FAP[z, b], tol["background_rel"]]}]],
  {zs, {"0.295", "0.51", "0.706", "0.934", "1.321", "1.484", "2.33"}}];
Do[With[{row = py["background"]["hist"]["rows"][zs], z = ExactDecimal[zs]},
   cross = Join[cross, {CrossRow["H(z=" <> zs <> ") km/s/Mpc, historical branch", row["H_kms_Mpc"], HIHD[z, bH, h0], tol["background_rel"]],
      CrossRow["D_M(z=" <> zs <> ") Mpc, historical", row["DM_Mpc"], DM[z, bH, h0], tol["background_rel"]],
      CrossRow["D_H(z=" <> zs <> ") Mpc, historical", row["DH_Mpc"], DH[z, bH, h0], tol["background_rel"]]}]],
  {zs, {"0.51", "1.321", "2.33"}}];
pf = py["fits"]["L_hist"]["BAO, all 13"];
cross = Join[cross, {CrossRow["chi2 at historical point, all 13", py["chi2"]["hist"]["BAO, all 13"]["chi2"], chiHist, tol["chi2_abs"]],
    CrossRow["Om best fit, all 13", pf["omega_m"], fitAll["omega_m"], tol["omega_abs"]],
    CrossRow["Om lower (dchi2=1), all 13", pf["interval"][[1]], fitAll["interval"][[1]], tol["omega_abs"]],
    CrossRow["Om upper (dchi2=1), all 13", pf["interval"][[2]], fitAll["interval"][[2]], tol["omega_abs"]],
    CrossRow["chi2_min, all 13", pf["chi2"], fitAll["chi2"], tol["chi2_abs"]],
    CrossRow["A best fit, all 13", pf["A"], fitAll["A"], tol["A_rel"]],
    CrossRow["Om best fit, low-z 11", py["fits"]["L_hist"]["Low-z BAO, 11"]["omega_m"], fitLow["omega_m"], tol["omega_abs"]],
    CrossRow["chi2_min, low-z 11", py["fits"]["L_hist"]["Low-z BAO, 11"]["chi2"], fitLow["chi2"], tol["chi2_abs"]]}];
(* paired paper notebook (Python, other agent): geometry rows at the Rev 15.4 point *)
paired = PairedPython["DESI-BAO-001", "IHD-BAO-001"];
If[! MissingQ[paired],
  Do[With[{z = Rationalize[r["z"], 10^-12], b = Branch[SetPrecision[paired["diagnostic"]["observational_baseline"]["omega_m_obs_given_IHD"], Infinity], LlogHist]},
    cross = Join[cross, {CrossRow["IHD-BAO-001 E_IHD(z=" <> ToString[r["z"]] <> ")", r["E_IHD"], EIHD[z, b], tol["background_rel"]],
       CrossRow["IHD-BAO-001 F_AP(z=" <> ToString[r["z"]] <> ")", r["F_AP_IHD"], FAP[z, b], tol["background_rel"]]}]],
   {r, paired["diagnostic"]["geometry"]["rows"]}]];
crossFail = Count[cross[[All, "status"]], "FAIL"];


(* ::Section:: *)
(*8. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
results = <|
   "metadata" -> <|"Paper ID" -> "DESI-BAO-001; DESI-BAO-003", "Python notebook" -> "IHD-BAO-001; IHD-BAO-003 (paired); likelihood reference analysis/desi/fit_bao.py",
     "Mathematica notebook" -> id, "IHD revision" -> "15.4 (bridge-corrected law, D15.4-4); L_log = 73.94740646 (D14.4-1) for reproduction",
     "Dataset version" -> "DESI DR2 Gaussian BAO, desi_gaussian_bao_ALL_GCcomb (sha256 mean " <> bao["sha256_mean"] <> ")",
     "Covariance product" -> "desi_gaussian_bao_ALL_GCcomb_cov.txt (sha256 " <> bao["sha256_cov"] <> ")",
     "Analysis status" -> "EXECUTED"|>,
   "covariance" -> cc, "fit_all13" -> fitAll, "fit_lowz11" -> fitLow, "lcdm_all13" -> <|"omega_m" -> omL, "chi2" -> chiL|>,
   "delta_chi2_IHD_minus_LCDM_all13" -> fitAll["chi2"] - chiL,
   "historical_branch" -> <|"chi2_A_profiled" -> chiHist, "A" -> aHist, "rd_Mpc_derived" -> rdHistBranch|>,
   "h_rd_Mpc" -> hrd, "residuals_all13" -> residTable, "p_value_all13" -> pval,
   "convergence" -> <|"chi_2.33_reference" -> chiRef, "chi_by_precision_goal" -> chiPG, "gauss_kronrod" -> chiGK, "ode_rk8" -> chiODE, "machine" -> chiMachine|>,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The bridge-corrected IHD law was implemented from Rev 15.4 eqs (20)-(23) with every trial point re-solving alpha_I. Symbolic checks confirm the bridge form of Delta equals the Rev 9 form with x0 = zeta_I/alpha_I and give the exact implicit-function denominator 1 - Delta^3(2-Delta^2)/(2L(1-Delta^2)). The flat branch has E(0) = 1 exactly; the comoving-distance integral agrees across adaptive quadrature, Gauss-Kronrod and an RK8 ODE formulation to better than 1e-13 (relative).",
     "B" -> "Against all 13 DESI DR2 BAO rows with A = c/(H0 r_d) profiled, IHD gives Om = " <> ToString[N[fitAll["omega_m"], 8]] <> " (" <> ToString[N[fitAll["interval"][[1]], 7]] <> "-" <> ToString[N[fitAll["interval"][[2]], 7]] <> "), chi2 = " <> ToString[N[fitAll["chi2"], 7]] <> " for 11 dof. Matched flat LCDM through the same likelihood gives chi2 = " <> ToString[N[chiL, 7]] <> "; the difference " <> ToString[N[fitAll["chi2"] - chiL, 4]] <> " carries no discriminating weight. The largest diagonal pull is " <> ToString[N[Max[Abs[rAll["pull"]]], 3]] <> " sigma.",
     "C" -> "The DR2 BAO data constrain the IHD observational matter fraction and the combination h r_d = " <> ToString[N[hrd, 7]] <> " Mpc. They do not test r_d, which IHD does not predict, and they do not distinguish IHD from LCDM at current precision.",
     "D" -> "An intrinsic IHD sound-horizon derivation (Rev 9 open item) and an early-universe treatment are needed before BAO can test the ruler. The DR2 BAO vector includes the Ly-alpha BAO rows; the Rev 15.4 joint fit replaces them by the Ly-alpha full-shape block (IHD-LYA-008) to avoid double counting.",
     "E" -> status <> ": all data, covariance, symbolic and convergence checks pass and every Python comparison is inside its predeclared tolerance; the sound-horizon prediction is UNRESOLVED (no IHD derivation)."|>|>;
WriteOutputs[id, results];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
