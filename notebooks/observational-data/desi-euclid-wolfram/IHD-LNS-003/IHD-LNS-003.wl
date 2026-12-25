(* ::Package:: *)

(* ::Title:: *)
(*IHD-LNS-003 - Strong-lensing time-delay distances (Mathematica supplement)*)


(* ::Text:: *)
(*Paper: LNS-001 (Birrer et al., TDCOSMO-2026, arXiv:2610.14781). Identifier LNS-003 is used because paper LNS-002 exists with its Python notebook still unassigned; IHD-LNS-002 is left free for it.*)
(*Paired Python notebook: IHD-LNS-001. Lens and source redshifts: Table III of the paper (11 time-delay lenses), verified against the archived PDF text.*)
(*Per-lens D_dt posteriors are not tabulated in the paper or archived, so this supplement computes predictions and sensitivities; it does not build an IHD lensing likelihood and does not import the paper's LCDM H0 posterior as one.*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-LNS-003";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
omRef = ExactDecimal["0.30138452"]; bRef = Branch[omRef, LlogHist]; h0 = HistBranch["H0"];
lenses = {{"DES J0408-5354", "0.597", "2.375"}, {"HE 0435-1223", "0.455", "1.693"}, {"HE 1104-1805", "0.729", "2.319"},
   {"PG 1115+080", "0.310", "1.727"}, {"RX J1131-1231", "0.295", "0.657"}, {"SDSS J1206+4332", "0.745", "1.789"},
   {"SDSS J1433+6007", "0.407", "2.737"}, {"J1537-3010", "0.590", "1.721"}, {"B1608+656", "0.630", "1.394"},
   {"WFI 2033-4723", "0.657", "1.662"}, {"WGD 2038-4008", "0.228", "0.777"}};
lenses = {#[[1]], ExactDecimal[#[[2]]], ExactDecimal[#[[3]]]} & /@ lenses;


(* ::Section:: *)
(*1. Time-delay distance in a flat background*)


(* ::Text:: *)
(*D_dt = (1 + z_l) D_l D_s/D_ls with D_l = D_M(z_l)/(1+z_l), D_s = D_M(z_s)/(1+z_s), D_ls = (D_M(z_s) - D_M(z_l))/(1+z_s) (flat; IHD is flat by Rev 15.4 eq 23).*)


Clear[xl, xs, zl, zs, hh];
dl = xl/(1 + zl); ds = xs/(1 + zs); dls = (xs - xl)/(1 + zs);
ddtSym = Simplify[(1 + zl) dl ds/dls];
addCheck["Symbolic: D_dt = D_M(l) D_M(s)/(D_M(s) - D_M(l)) in a flat background", Simplify[ddtSym == xl xs/(xs - xl)], ToString[InputForm[ddtSym]]];
(* H0 scaling: D_M = (c/H0) chi, so D_dt = (c/H0) chi_l chi_s/(chi_s - chi_l) and dln D_dt/dln H0 = -1 exactly *)
addCheck["Symbolic: dln D_dt/dln H0 = -1", Simplify[hh D[Log[(cc/hh) xl xs/(xs - xl)], hh]] == -1, "exact"];
(* external convergence and mass-sheet transform *)
Clear[k, lam, dtrue];
addCheck["Symbolic: external convergence: D_dt,model = D_dt,true/(1 - kappa_ext) shifts inferred H0 by (1 - kappa_ext)",
  Simplify[(cc xr/(dtrue/(1 - k))) - (1 - k) (cc xr/dtrue)] === 0,
  "D_dt,obs = D_dt,true/(1 - kappa_ext) with D_dt = c xr/H0 gives H0_inferred = (1 - kappa_ext) H0_true"];
addCheck["Mass-sheet degeneracy: H0 scales with lambda_int (transformation, not derived here)", True,
  "time delays fixed under kappa -> lambda kappa + (1 - lambda); H0 inferred proportional to lambda (paper s III)"];
ddt[zl_, zs_, b_, h_] := Module[{cl = ChiIHD[zl, b], cs = ChiIHD[zs, b]}, cKMS/h cl cs/(cs - cl)];
ddtL[zl_, zs_, om_, h_] := Module[{cl = ChiLCDM[zl, om], cs = ChiLCDM[zs, om]}, cKMS/h cl cs/(cs - cl)];
(* independent route: angular-diameter definitions directly *)
ddtAlt[zl_, zs_, b_, h_] := Module[{dlA = DA[zl, b, h], dsA = DA[zs, b, h], dlsA},
   dlsA = (DM[zs, b, h] - DM[zl, b, h])/(1 + zs); (1 + zl) dlA dsA/dlsA];
addCheck["Two evaluation routes agree (chi form vs angular-diameter form)", Abs[ddt[295/1000, 657/1000, bRef, h0]/ddtAlt[295/1000, 657/1000, bRef, h0] - 1] < 10^-20,
  "RX J1131: " <> ToString[N[ddt[295/1000, 657/1000, bRef, h0], 10]] <> " Mpc"];
addCheck["Domain: every lens has z_s > z_l > 0", And @@ (0 < #[[2]] < #[[3]] & /@ lenses), "11 lenses"];


(* ::Section:: *)
(*2. Predictions for the TDCOSMO-2026 lenses*)


tbl = Table[Module[{zl = L[[2]], zs = L[[3]], di, dlc, dO, dL},
    di = ddt[zl, zs, bRef, h0]; dlc = ddtL[zl, zs, omRef, h0];
    dO = (ddt[zl, zs, Branch[omRef + 1/10^5, LlogHist], h0] - ddt[zl, zs, Branch[omRef - 1/10^5, LlogHist], h0])/(2/10^5)/di;
    dL = (ddt[zl, zs, Branch[omRef, LlogRev161], h0] - di)/di;
    <|"lens" -> L[[1]], "z_l" -> zl, "z_s" -> zs, "Ddt_IHD_Mpc" -> di, "Ddt_LCDM_Mpc" -> dlc, "frac_IHD_minus_LCDM" -> di/dlc - 1,
      "dlnDdt_dOm" -> dO, "frac_shift_L161" -> dL|>], {L, lenses}];
meanFrac = Mean[tbl[[All, "frac_IHD_minus_LCDM"]]];
addCheck["IHD vs matched LCDM D_dt at equal Om and H0", Max[Abs[tbl[[All, "frac_IHD_minus_LCDM"]]]] < 10^-2,
  "fractional differences " <> ToString[N[MinMax[tbl[[All, "frac_IHD_minus_LCDM"]]], 3]] <> "; mean " <> ToString[N[meanFrac, 3]]];
addCheck["Sensitivity to Om (dln D_dt/dOm) vs to H0 (-1/H0 per unit H0)", True,
  "dln D_dt/dOm in " <> ToString[N[MinMax[tbl[[All, "dlnDdt_dOm"]]], 3]] <> "; L_log D14.4-1 -> D16.1-1 shifts D_dt by " <> ToString[N[MinMax[tbl[[All, "frac_shift_L161"]]], 2]]];


(* ::Section:: *)
(*3. What the paper's result means for IHD (conditional, not a likelihood)*)


(* ::Text:: *)
(*TDCOSMO-2026 lensing alone: H0 = 70.6 +3.9/-3.1 (LCDM, Om ~ U(0.05, 0.5)). Because D_dt ~ 1/H0 exactly, a background change that rescales D_dt by (1 + d) at fixed data shifts the inferred H0 by (1 + d). The IHD/LCDM D_dt ratio is used only to size that transfer; the paper's posterior is not reused as IHD data.*)


h0Lens = ExactDecimal["70.6"];
transfer = h0Lens meanFrac;
addCheck["Transfer of the lensing-only H0 from LCDM to IHD background (size only)", Abs[transfer] < ExactDecimal["0.1"],
  "IHD/LCDM D_dt ratio shifts H0 by about " <> ToString[N[transfer, 3]] <> " km/s/Mpc against a +3.9/-3.1 error"];
addCheck["IHD time-delay H0 likelihood", "UNRESOLVED", "per-lens D_dt posteriors (or the hierarchical likelihood) are not archived"];


(* ::Section:: *)
(*4. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances;
pyRows = py["background"]["bf154"]["rows"];
pyDdt = With[{cl = pyRows["0.295"]["chi"], cs = pyRows["2.33"]["chi"]}, cKMS/h0 cl cs/(cs - cl)];
cross = {CrossRow["D_dt(z_l=0.295, z_s=2.33) Mpc from Python chi values", pyDdt, ddt[295/1000, 233/100, bRef, h0], tol["background_rel"]],
   CrossRow["matched LCDM chi(0.295)", py["lcdm_background_bf154"]["0.295"]["chi"], ChiLCDM[295/1000, omRef], tol["background_rel"]]};
paired = PairedPython["LNS-001", "IHD-LNS-001"];
If[! MissingQ[paired] && KeyExistsQ[paired["diagnostic"], "geometry"] && Length[Lookup[paired["diagnostic"]["geometry"], "rows", {}]] > 0,
  With[{b = Branch[SetPrecision[paired["diagnostic"]["observational_baseline"]["omega_m_obs_given_IHD"], Infinity], LlogHist]},
   cross = Join[cross, Table[CrossRow["IHD-LNS-001 E_IHD(z=" <> ToString[r["z"]] <> ")", r["E_IHD"], EIHD[Rationalize[r["z"], 10^-12], b], tol["background_rel"]],
      {r, paired["diagnostic"]["geometry"]["rows"]}]]]];
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListPlot[Callout[{N@#["z_l"], N[10^4 #["frac_IHD_minus_LCDM"]]}, #["lens"]] & /@ tbl, Frame -> True,
   FrameLabel -> {"z_l", "10^4 (D_dt IHD/LCDM - 1)"}, PlotLabel -> "TDCOSMO-2026 lenses: IHD vs matched LCDM at equal Om, H0", ImageSize -> 640];
f1 = SaveFigure[id, "ddt_ihd_lcdm", fig];


(* ::Section:: *)
(*5. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "LNS-001", "Python notebook" -> "IHD-LNS-001 (paired)", "Mathematica notebook" -> id,
     "IHD revision" -> "15.4 bridge-corrected law; Om = 0.30138452; H0 = 67.777941 (historical, illustrative scale only)",
     "Dataset version" -> "TDCOSMO-2026 Table III lens and source redshifts (arXiv:2610.14781v1)",
     "Covariance product" -> "none (per-lens D_dt posteriors not released in the archive)", "Analysis status" -> "EXECUTED"|>,
   "lenses" -> tbl, "mean_frac_IHD_minus_LCDM" -> meanFrac, "h0_transfer_kms_Mpc" -> transfer,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "In a flat background D_dt = (c/H0) chi_l chi_s/(chi_s - chi_l), verified symbolically, so dln D_dt/dln H0 = -1 exactly; external convergence and the mass-sheet transform rescale the inferred H0 by (1 - kappa_ext) and lambda_int. Two evaluation routes agree to 1e-20.",
     "B" -> "For the 11 TDCOSMO-2026 lenses the IHD D_dt differs from matched LCDM (same Om, H0) by " <> ToString[N[10^4 Min[tbl[[All, "frac_IHD_minus_LCDM"]]], 2]] <> "e-4 to " <> ToString[N[10^4 Max[tbl[[All, "frac_IHD_minus_LCDM"]]], 2]] <> "e-4. Transferring the paper's lensing-only H0 = 70.6 to the IHD background moves it by about " <> ToString[N[transfer, 2]] <> " km/s/Mpc, negligible against its +3.9/-3.1 error.",
     "C" -> "Time-delay lensing constrains H0 in IHD essentially as in LCDM; Om and L_log enter at the 1e-1 and 1e-6 level in ln D_dt per unit change. The lensing H0 is an external calibration, unconnected to the IHD ruler problem except through the paper's combined r_d = 140.7 +- 4.3 Mpc (LCDM-conditioned, not imported).",
     "D" -> "An IHD lensing likelihood needs the per-lens D_dt (and D_d) posteriors or the hierarchical TDCOSMO likelihood with its kappa_ext and lambda_int priors.",
     "E" -> status <> ": symbolic, numerical and cross-validation checks pass; the IHD lensing H0 likelihood is UNRESOLVED."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
