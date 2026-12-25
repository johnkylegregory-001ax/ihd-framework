(* ::Package:: *)

(* ::Title:: *)
(*IHD-SNI-003 - Supernova distances and the inverse distance ladder (Mathematica supplement)*)


(* ::Text:: *)
(*Papers: SNI-001 (Najera et al., inverse distance ladder with DES-Dovekie + DESI, arXiv:2610.23657) and SNI-002 (Choudhury et al., corrected Pantheon+/DES-Dovekie H0, arXiv:2607.24443).*)
(*Paired Python notebooks: IHD-SNI-001, IHD-SNI-002; likelihood reference analysis/desi/de_fit.py (Supernovae.chi2) through python_reference.py.*)
(*Data: DES-Dovekie Hubble diagram (CobayaSampler/sn_data, analysis/desi/data/sn/DES-Dovekie) with its total inverse covariance (float32, packed upper triangle).*)
(*Sample configurations: "full" = DES (IDSURVEY 10, 1623 SNe) plus low-z legacy samples (197 SNe); "DES only" = the DES block, obtained by marginalising the legacy SNe out of the covariance (never by combining the two configurations).*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-SNI-003";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
snDir = FileNameJoin[{$RepoRoot, "analysis", "desi", "data", "sn", "DES-Dovekie"}];
hdFile = FileNameJoin[{snDir, "DES-Dovekie_HD.csv"}]; npzFile = FileNameJoin[{snDir, "covtot_inv_000.npz"}];


(* ::Section:: *)
(*1. Data products*)


tab = Import[hdFile, "CSV"]; hdr = First[tab]; rows = Rest[tab];
col[name_] := rows[[All, First@Flatten@Position[hdr, name]]];
zHD = col["zHD"]; zHEL = col["zHEL"]; mu = col["MU"]; survey = col["IDSURVEY"];
n = Length[rows];
(* .npz is a zip of .npy files; read the raw little-endian payload after the npy header *)
readNPY[bytes_ByteArray, type_] := Module[{hl = FromDigits[Reverse@Normal[bytes[[9 ;; 10]]], 256]},
   ImportByteArray[bytes[[11 + hl ;;]], type, ByteOrdering -> -1]];
tmp = CreateDirectory[]; ExtractArchive[npzFile, tmp];
nsn = First@readNPY[ReadByteArray[FileNameJoin[{tmp, "nsn.npy"}]], "Integer64"];
packed = readNPY[ReadByteArray[FileNameJoin[{tmp, "cov.npy"}]], "Real32"];
DeleteDirectory[tmp, DeleteContents -> True];
addCheck["Inverse covariance size matches the Hubble diagram", nsn == n && Length[packed] == n (n + 1)/2,
  "n = " <> ToString[n] <> ", packed length " <> ToString[Length[packed]]];
(* numpy triu_indices order: row-major upper triangle *)
icov = Module[{m = ConstantArray[0., {n, n}], k = 0},
   Do[k++; m[[i, j]] = packed[[k]], {i, n}, {j, i, n}];
   m + Transpose[m] - DiagonalMatrix[Diagonal[m]]];
evI = Eigenvalues[icov];
addCheck["Inverse covariance symmetric and positive definite", SymmetricMatrixQ[icov] && Min[evI] > 0,
  "min/max eigenvalue " <> ToString[Min[evI]] <> " / " <> ToString[Max[evI]] <> ", condition " <> ToString[Max[evI]/Min[evI]]];
addCheck["Precision note: covariance stored as float32", True,
  "relative storage precision ~6e-8; machine arithmetic is used and no added precision is claimed"];
des = Flatten@Position[survey, 10]; leg = Complement[Range[n], des];
addCheck["Sample split recorded", Length[des] == 1623, "DES " <> ToString[Length[des]] <> ", legacy " <> ToString[Length[leg]] <>
   " (surveys " <> ToString[Union[survey[[leg]]]] <> ")"];
cov = Inverse[icov];
icovDES = Inverse[cov[[des, des]]];
addCheck["DES-only covariance from marginalisation (Schur complement equals block inverse)",
  Max[Abs[icovDES - (icov[[des, des]] - icov[[des, leg]] . Inverse[icov[[leg, leg]]] . icov[[leg, des]])]]/Max[Abs[icovDES]] < 10^-8,
  "relative max difference " <> ToString[Max[Abs[icovDES - (icov[[des, des]] - icov[[des, leg]] . Inverse[icov[[leg, leg]]] . icov[[leg, des]])]]/Max[Abs[icovDES]]]];


(* ::Section:: *)
(*2. Distance modulus and the absolute-magnitude nuisance*)


(* ::Text:: *)
(*mu = 5 log10(D_L/Mpc) + 25, D_L = (1 + z_hel) D_M(z_cmb) (heliocentric correction as in de_fit.py). With D_M = (c/H0) chi, mu = 5 log10[(1 + z_hel) chi] + 5 log10(c/H0) + 25; the constant is degenerate with the absolute magnitude M.*)
(*Analytic marginalisation (flat prior on the offset): chi2 = r.W.r - (1.W.r)^2/(1.W.1), which equals min over the offset.*)


Clear[w11, w12, w22, r1, r2, mm];
wS = {{w11, w12}, {w12, w22}}; rS = {r1, r2};
chiOff = (rS - mm) . wS . (rS - mm);
mStar = mm /. First@Solve[D[chiOff, mm] == 0, mm];
addCheck["Symbolic: minimum over the offset equals the analytic marginal form (2 SNe, general W)",
  Simplify[(chiOff /. mm -> mStar) == rS . wS . rS - ({1, 1} . wS . rS)^2/({1, 1} . wS . {1, 1})], ToString[InputForm[Simplify[mStar]]]];
addCheck["Units: c/H0 in Mpc enters only through the offset; H0 is unconstrained by SNe alone", True,
  "5 log10(c/H0 / Mpc) = " <> ToString[N[5 Log10[cKMS/ExactDecimal["67.777941"]]]] <> " at the historical H0, absorbed by M"];


(* ::Section:: *)
(*3. Background at machine precision, validated against the 34-digit core*)


chiFun[om_?NumericQ, l_] := Module[{b = Branch[om, l], a, e2, chi, z},
   a = N[AlphaI[b]];
   chi /. First@NDSolve[{e2'[z] == (3 N[b["Om"]] (1 + z)^2 + 4 N[OmegaR] (1 + z)^3)/DenomD[Sqrt[a/(a + e2[z])], N[l]],
       chi'[z] == 1/Sqrt[e2[z]], e2[0] == 1, chi[0] == 0}, {e2, chi}, {z, 0, 2.5}, PrecisionGoal -> 13, AccuracyGoal -> 15,
      MaxSteps -> 10^6, Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}, InterpolationOrder -> All]];
cHist = chiFun[HistBranch["Om"], LlogHist];
valid = Max@Table[Abs[cHist[z]/ChiIHD[z, Branch[HistBranch["Om"], LlogHist]] - 1], {z, {1/100, 1/10, 1/2, 1, 2}}];
addCheck["Machine RK8 chi(z) vs 34-digit quadrature", valid < 10^-10, "max relative difference " <> ToString[valid]];

snChi2[om_?NumericQ, idx_, w_, l_ : LlogHist] := Module[{c = chiFun[om, l], r},
   r = mu[[idx]] - (5 Log10[(1 + zHEL[[idx]]) (c /@ zHD[[idx]])] + 25);
   r . w . r - (Total[w, {1}] . r)^2/Total[w, 2]];
fitSN[idx_, w_] := Module[{f, best, cmin, lo, hi, x},
   f[x_?NumericQ] := snChi2[x, idx, w];
   best = x /. Last@FindMinimum[f[x], {x, 3/10, 1/10, 6/10}, AccuracyGoal -> 9, PrecisionGoal -> 9];
   cmin = f[best];
   lo = x /. FindRoot[f[x] - cmin - 1, {x, 1/20, best}, Method -> "Brent"];
   hi = x /. FindRoot[f[x] - cmin - 1, {x, best, 8/10}, Method -> "Brent"];
   <|"omega_m" -> best, "interval" -> {lo, hi}, "chi2_min" -> cmin, "chi2_at_hist" -> f[N@HistBranch["Om"]], "n" -> Length[idx]|>];
all = Range[n];
fitFull = fitSN[all, icov];
fitDES = fitSN[des, icovDES];
addCheck["Both configurations converge inside (0.1, 0.6)", And @@ (0.1 < #["omega_m"] < 0.6 & /@ {fitFull, fitDES}),
  "full " <> ToString[fitFull["omega_m"]] <> ", DES only " <> ToString[fitDES["omega_m"]]];
shiftSig = (fitFull["omega_m"] - fitDES["omega_m"])/((fitDES["interval"][[2]] - fitDES["interval"][[1]])/2);
addCheck["Sample dependence of the IHD-conditioned Om (not a test: the configurations are nested)", True,
  "full minus DES-only = " <> ToString[fitFull["omega_m"] - fitDES["omega_m"]] <> " (" <> ToString[shiftSig] <> " DES-only sigma)"];
(* matched flat LCDM on the full sample, same estimator *)
chiL[om_?NumericQ] := Module[{z, c}, c = First[c /. NDSolve[{c'[z] == 1/Sqrt[om (1 + z)^3 + 9.*^-5 (1 + z)^4 + 1 - om - 9.*^-5], c[0] == 0}, c, {z, 0, 2.5},
       PrecisionGoal -> 13, AccuracyGoal -> 15]]; c];
snChi2L[om_?NumericQ] := Module[{c = chiL[om], r}, r = mu - (5 Log10[(1 + zHEL) (c /@ zHD)] + 25);
   r . icov . r - (Total[icov, {1}] . r)^2/Total[icov, 2]];
omLfull = x /. Last@FindMinimum[snChi2L[x], {x, 3/10, 1/10, 6/10}, AccuracyGoal -> 9, PrecisionGoal -> 9];
addCheck["Matched flat LCDM through the same estimator (full sample)", True,
  "Om = " <> ToString[omLfull] <> ", chi2 = " <> ToString[snChi2L[omLfull]] <> " vs IHD " <> ToString[fitFull["chi2_min"]]];


(* ::Section:: *)
(*4. Inverse distance ladder (paper results, conditional)*)


(* ::Text:: *)
(*SNI-001 calibrates M through DESI BAO plus an r_d prior. In IHD, BAO fixes only A = c/(H0 r_d) (IHD-BAO-004), so an IHD inverse-ladder H0 needs an r_d that the corpus does not derive. The paper's H0 values (Planck/BBN-type r_d, LCDM-fitted) are recorded, not reused as IHD likelihoods.*)


najera = <|"H0_DES" -> {ExactDecimal["76.25"], ExactDecimal["2.87"]}, "H0_DES_legacy" -> {ExactDecimal["67.98"], ExactDecimal["0.69"]}|>;
addCheck["IHD inverse-ladder H0", "UNRESOLVED", "requires an IHD r_d; paper values (DES only 76.25 +- 2.87, DES + legacy 67.98 +- 0.69) are LCDM-conditioned and are not imported"];
hrdIHD = cKMS/(100 ExactDecimal["29.6473872176572"]);
addCheck["What IHD can state: H0 = (c/A)/r_d with A from the Rev 15.4 joint fit", True,
  "h r_d = " <> ToString[N[hrdIHD, 7]] <> " Mpc; e.g. r_d = 147.05 Mpc would give H0 = " <> ToString[N[100 hrdIHD/ExactDecimal["147.05"], 5]] <> " (illustration only, r_d not from IHD)"];


(* ::Section:: *)
(*5. Python cross-validation*)


py = PythonRef[]["supernovae_dovekie"]; tol = $Tolerances;
cross = {
   CrossRow["n SNe, full", py["n_full"], n, {"abs", 0}], CrossRow["n SNe, DES only", py["n_des"], Length[des], {"abs", 0}],
   CrossRow["chi2 at historical Om, full", py["full"]["chi2_at_hist"], fitFull["chi2_at_hist"], tol["sn_chi2_abs"]],
   CrossRow["chi2 at historical Om, DES only", py["des_only"]["chi2_at_hist"], fitDES["chi2_at_hist"], tol["sn_chi2_abs"]],
   CrossRow["Om best fit, full", py["full"]["omega_m"], fitFull["omega_m"], tol["sn_omega_abs"]],
   CrossRow["Om best fit, DES only", py["des_only"]["omega_m"], fitDES["omega_m"], tol["sn_omega_abs"]],
   CrossRow["chi2_min, full", py["full"]["chi2_min"], fitFull["chi2_min"], tol["sn_chi2_abs"]],
   CrossRow["chi2_min, DES only", py["des_only"]["chi2_min"], fitDES["chi2_min"], tol["sn_chi2_abs"]],
   CrossRow["Om lower, full", py["full"]["interval"][[1]], fitFull["interval"][[1]], tol["sn_omega_abs"]],
   CrossRow["Om upper, full", py["full"]["interval"][[2]], fitFull["interval"][[2]], tol["sn_omega_abs"]],
   CrossRow["Om lower, DES only", py["des_only"]["interval"][[1]], fitDES["interval"][[1]], tol["sn_omega_abs"]],
   CrossRow["Om upper, DES only", py["des_only"]["interval"][[2]], fitDES["interval"][[2]], tol["sn_omega_abs"]]};
crossFail = Count[cross[[All, "status"]], "FAIL"];

prof = Table[{om, snChi2[om, all, icov] - fitFull["chi2_min"], snChi2[om, des, icovDES] - fitDES["chi2_min"]}, {om, 0.24, 0.40, 0.01}];
fig = ListLinePlot[{prof[[All, {1, 2}]], prof[[All, {1, 3}]]}, Frame -> True, FrameLabel -> {"Om (IHD branch)", "Delta chi2"},
   PlotLegends -> {"DES + legacy (1820)", "DES only (1623)"}, PlotRange -> {0, 12}, GridLines -> {{0.30138452}, {1}},
   PlotLabel -> "DES-Dovekie profile in Om under IHD, M marginalised", ImageSize -> 600];
f1 = SaveFigure[id, "sn_profiles", fig];


(* ::Section:: *)
(*6. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "SNI-001; SNI-002", "Python notebook" -> "IHD-SNI-001; IHD-SNI-002 (paired); reference analysis/desi/de_fit.py via python_reference.py",
     "Mathematica notebook" -> id, "IHD revision" -> "15.4 bridge-corrected law; L_log = 73.94740646",
     "Dataset version" -> "DES-Dovekie_HD.csv (sha256 " <> Sha256[hdFile] <> ")",
     "Covariance product" -> "covtot_inv_000.npz (sha256 " <> Sha256[npzFile] <> "), inverse covariance, float32 packed",
     "Analysis status" -> "EXECUTED"|>,
   "fit_full" -> fitFull, "fit_des_only" -> fitDES, "lcdm_full_omega_m" -> omLfull, "shift_full_minus_des_in_sigma" -> shiftSig,
   "inverse_ladder_paper_values" -> najera, "h_rd_Mpc_rev154" -> hrdIHD,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The analytic absolute-magnitude marginalisation was verified symbolically to equal the minimum over a free offset; H0 enters SN distances only through that offset. The inverse covariance was rebuilt from its packed float32 form, checked symmetric and positive definite, and the DES-only likelihood was derived by marginalising the legacy SNe (Schur complement verified). The machine-precision IHD distance agrees with the 34-digit core to 1e-10.",
     "B" -> "Under the IHD expansion law the DES-Dovekie supernovae give Om = " <> ToString[NumberForm[fitFull["omega_m"], 5]] <> " (" <> ToString[NumberForm[fitFull["interval"][[1]], 4]] <> "-" <> ToString[NumberForm[fitFull["interval"][[2]], 4]] <> ") with the legacy low-z sample and " <> ToString[NumberForm[fitDES["omega_m"], 5]] <> " (" <> ToString[NumberForm[fitDES["interval"][[1]], 4]] <> "-" <> ToString[NumberForm[fitDES["interval"][[2]], 4]] <> ") from DES alone. Matched LCDM on the full sample gives " <> ToString[NumberForm[omLfull, 5]] <> ".",
     "C" -> "SNe constrain the IHD-conditioned Om; the choice of sample moves it by " <> ToString[NumberForm[shiftSig, 2]] <> " DES-only standard deviations, so sample choice matters at the level of the BAO-SN comparison. SNe say nothing about H0 or r_d in IHD without an external calibration.",
     "D" -> "An IHD inverse-ladder H0 requires an IHD sound horizon. The paper's DES-only/DES+legacy H0 values are LCDM-conditioned and were not imported. A joint SN + BAO IHD fit must use one SN configuration only.",
     "E" -> status <> ": data, covariance, symbolic, precision and cross-validation checks pass; the inverse-ladder H0 is UNRESOLVED."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
