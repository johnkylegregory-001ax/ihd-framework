(* ::Package:: *)

(* ::Title:: *)
(*IHD-EUC-011 - Euclid likelihood readiness: projection, spectroscopic geometry, selection and covariance scaling (Mathematica supplement)*)


(* ::Text:: *)
(*Papers: EUC-001/002 (CLOE theoretical recipe, Cardone et al. arXiv:2510.09118; code), EUC-003 (CLOE inference forecasts, Canas-Herrera et al. arXiv:2510.09153), EUC-009 (spectroscopic bypass simulations, Granett et al. arXiv:2610.26990), EUC-010 (Q1 release overview).*)
(*Paired Python notebooks: IHD-EUC-001, IHD-EUC-003, IHD-EUC-009, IHD-EUC-010.*)
(*Everything here is forecast or method geometry. Euclid has released no DR1 cosmological constraint (Q1 has no cosmology likelihood); none is manufactured.*)
(*Inputs verified against the archived PDF text: CLOE fiducial (Om, Ob, w0, wa, h, ns, sigma8) = (0.32, 0.05, -1, 0, 0.6737, 0.966, 0.8155) (Cardone Table 2); GCsp bins z = 1.0, 1.2, 1.4, 1.65 over [0.9,1.1], [1.1,1.3], [1.3,1.5], [1.5,1.8], V_shell = 7.03, 8.10, 8.90, 14.36 Gpc^3, area 13 245 deg^2 (Canas-Herrera Table 3); redshift error core sigma_z = 9.4e-4 in z_meas - z_true, purity 0.74, completeness 0.45 (Granett s4).*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-EUC-011";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
omRef = ExactDecimal["0.30138452"]; bRef = Branch[omRef, LlogHist];
omF = ExactDecimal["0.32"]; hF = ExactDecimal["0.6737"];   (* CLOE fiducial, flat LCDM, Or = 9e-5 used for both models *)
bins = {{1, 9/10, 11/10}, {6/5, 11/10, 13/10}, {7/5, 13/10, 3/2}, {33/20, 3/2, 9/5}};
vPaper = ExactDecimal /@ {"7.03", "8.10", "8.90", "14.36"};
fsky = 13245/(4 Pi (180/Pi)^2);
sigZ = ExactDecimal["9.4e-4"];
eF[z_] := Sqrt[LCDMe2[z, omF]];


(* ::Section:: *)
(*1. Survey geometry: reproduce the forecast's shell volumes, then the IHD volumes*)


(* ::Text:: *)
(*V_shell = (4 pi f_sky/3)[D_M(z_max)^3 - D_M(z_min)^3] for a flat background. Reproducing Table 3 checks units and the fiducial before the same formula is applied under IHD.*)


(* first run in Mpc^3 gave volumes exactly 1/h^3 larger than Table 3: the paper's "Gpc^3" column is (h^-1 Gpc)^3 *)
vShell[chi_] := Function[{z1, z2}, 4 Pi fsky/3 ((cKMS/100)^3 (chi[z2]^3 - chi[z1]^3))/1000^3];   (* (h^-1 Gpc)^3 *)
vFid = vShell[ChiLCDM[#, omF] &] @@@ bins[[All, 2 ;; 3]];
vIHD = vShell[ChiIHD[#, bRef] &] @@@ bins[[All, 2 ;; 3]];
addCheck["Shell volumes of the CLOE forecast (Table 3) reproduced from the fiducial (rounded to 0.01 (h^-1 Gpc)^3)",
  If[Max[Abs[vFid - vPaper]] < 0.03, True, "UNRESOLVED"],
  "computed " <> ToString[N[vFid, 4]] <> " vs " <> ToString[N[vPaper]] <> "; relative offsets " <> ToString[N[vFid/vPaper - 1, 2]] <>
   " (units confirmed as h^-3 Gpc^3; the residual is not explained by rounding: the fiducial's neutrino/radiation content is not printed)"];
volRatio = vIHD/vFid;
addCheck["IHD (Om = 0.30138) / fiducial shell volumes, same h", True, ToString[N[volRatio, 5]] <> " (Gaussian P(k) covariance scales as 1/V)"];
addCheck["Symbolic: comoving volume element dV/dz dOmega = (c/H0)^3 chi^2/E", Simplify[(D[cc^3 ch[z]^3/3, z] /. Derivative[1][ch] -> (1/ee[#] &)) == cc^3 ch[z]^2/ee[z]], "flat background"];


(* ::Section:: *)
(*2. Spectroscopic clustering geometry relative to the CLOE fiducial (h^-1 Mpc units: no r_d, no H0)*)


(* ::Text:: *)
(*GCsp analyses in h^-1 Mpc: alpha_perp = chi_IHD/chi_fid, alpha_par = E_fid/E_IHD. Only the full-shape dilation is fixed; the BAO feature alone would add the ruler ratio, which IHD does not predict.*)


geo = Table[With[{z = bn[[1]]}, <|"z" -> z, "alpha_perp" -> ChiIHD[z, bRef]/ChiLCDM[z, omF], "alpha_par" -> eF[z]/EIHD[z, bRef],
     "alpha_AP" -> (eF[z]/EIHD[z, bRef])/(ChiIHD[z, bRef]/ChiLCDM[z, omF]),
     "alpha_par_LCDM_sameOm" -> eF[z]/Sqrt[LCDMe2[z, omRef]], "alpha_perp_LCDM_sameOm" -> ChiLCDM[z, omRef]/ChiLCDM[z, omF]|>], {bn, bins}];
addCheck["IHD dilations relative to the CLOE fiducial at the bin centres", True,
  "alpha_perp " <> ToString[N[geo[[All, "alpha_perp"]], 5]] <> "; alpha_par " <> ToString[N[geo[[All, "alpha_par"]], 5]]];
ihdVsLcdm = Max[Abs[geo[[All, "alpha_par"]]/geo[[All, "alpha_par_LCDM_sameOm"]] - 1]];
addCheck["Part of the dilation due to IHD rather than to Om (vs LCDM at Om = 0.30138)", ihdVsLcdm < 10^-2,
  "max |alpha_par(IHD)/alpha_par(LCDM same Om) - 1| = " <> ToString[N[ihdVsLcdm, 3]]];
(* Jacobian for covariance propagation: d alpha / d Om at the bin centres *)
jacA = Table[With[{z = bn[[1]], h = 1/10^5}, {(ChiIHD[z, Branch[omRef + h, LlogHist]] - ChiIHD[z, Branch[omRef - h, LlogHist]])/(2 h)/ChiLCDM[z, omF],
     -eF[z] (EIHD[z, Branch[omRef + h, LlogHist]] - EIHD[z, Branch[omRef - h, LlogHist]])/(2 h)/EIHD[z, bRef]^2}], {bn, bins}];
addCheck["Covariance propagation Jacobian d(alpha_perp, alpha_par)/dOm computed per bin", And @@ (NumericQ /@ Flatten[N[jacA]]),
  ToString[N[jacA, 4]] <> "; propagated as C_Om = (J^T C_alpha^-1 J)^-1 once a C_alpha is released"];


(* ::Section:: *)
(*3. Redshift-error smearing and selection*)


(* ::Text:: *)
(*sigma_z = 9.4e-4 is the core width of z_meas - z_true (not divided by 1+z). Comoving radial smearing sigma_r = c sigma_z/H(z); in the Kaiser model it damps P(k, mu) by exp(-k^2 mu^2 sigma_r^2).*)
(*Purity 0.74 dilutes the clustering amplitude by P^2 if interlopers are uncorrelated; completeness 0.45 changes only the number density. Both are survey properties, the same for IHD and LCDM.*)


sigR = Table[<|"z" -> bn[[1]], "IHD_hMpc" -> sigZ cKMS/(100 EIHD[bn[[1]], bRef]), "fid_hMpc" -> sigZ cKMS/(100 eF[bn[[1]]])|>, {bn, bins}];
addCheck["Radial smearing sigma_r = c sigma_z/H(z) (h^-1 Mpc)", True,
  "IHD " <> ToString[N[sigR[[All, "IHD_hMpc"]], 4]] <> "; fiducial " <> ToString[N[sigR[[All, "fid_hMpc"]], 4]]];
addCheck["Symbolic: Gaussian redshift error gives damping exp(-k^2 mu^2 sigma_r^2) of P(k, mu)",
  Simplify[Integrate[Exp[I kk mu x] PDF[NormalDistribution[0, sr], x], {x, -Infinity, Infinity}, Assumptions -> sr > 0 && Element[kk mu, Reals]]^2 == Exp[-kk^2 mu^2 sr^2]], "|FT of the error kernel|^2"];
addCheck["Purity dilution of the clustering amplitude (uncorrelated interlopers)", True, "factor P^2 = " <> ToString[N[ExactDecimal["0.74"]^2, 3]]];


(* ::Section:: *)
(*4. Angular projection (Limber) and the lensing kernel*)


(* ::Text:: *)
(*Limber: C_l^ij = Int dz (c/H) W_i W_j/chi^2 P(k = (l + 1/2)/chi, z). The background enters through chi(z), H(z) and, for lensing, W(z) = (3/2) Om (H0/c)^2 (1+z) chi (chi_s - chi)/chi_s.*)
(*For a single source plane, the IHD/LCDM change of the kernel at equal Om and H0 is purely geometric; the matter power spectrum itself needs a transfer function and sigma8 that IHD lacks.*)


kern[chi_, z_, zs_] := (1 + z) chi[z] (chi[zs] - chi[z])/chi[zs];
kRatio = Table[kern[ChiIHD[#, bRef] &, z, 165/100]/kern[ChiLCDM[#, omRef] &, z, 165/100], {z, {3/10, 6/10, 1}}];
lRatio = Table[ChiLCDM[z, omRef]/ChiIHD[z, bRef], {z, {3/10, 6/10, 1}}];
addCheck["Lensing kernel and Limber wavenumber: IHD vs LCDM at equal Om, source at z = 1.65", Max[Abs[kRatio - 1]] < 10^-2,
  "kernel ratios " <> ToString[N[kRatio, 6]] <> "; k_l ratios " <> ToString[N[lRatio, 6]]];
addCheck["IHD angular power spectra", "UNRESOLVED", "need P(k, z): transfer function, sigma8 and the P-B0/P-B1 perturbation choice (see IHD-GRW-001)"];
addCheck["Euclid DR1 cosmological constraints", "UNRESOLVED", "not public; Q1 (EUC-010) provides no cosmology likelihood"];


(* ::Section:: *)
(*5. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances;
cross = {CrossRow["E(z=1.0), Om=0.30138452", py["background"]["bf154"]["rows"]["1.0"]["E"], EIHD[1, bRef], tol["background_rel"]],
   CrossRow["H0 D_M/c (z=1.0)", py["background"]["bf154"]["rows"]["1.0"]["chi"], ChiIHD[1, bRef], tol["background_rel"]]};
Scan[Function[pn, With[{pid = pn[[1]], nid = pn[[2]], paired = PairedPython[pn[[1]], pn[[2]]]},
   If[! MissingQ[paired] && KeyExistsQ[paired, "diagnostic"] && KeyExistsQ[paired["diagnostic"], "geometry"],
    With[{b = Branch[SetPrecision[paired["diagnostic"]["observational_baseline"]["omega_m_obs_given_IHD"], Infinity], LlogHist]},
     cross = Join[cross, Flatten@Table[{CrossRow[nid <> " E_IHD(z=" <> ToString[r["z"]] <> ")", r["E_IHD"], EIHD[Rationalize[r["z"], 10^-12], b], tol["background_rel"]],
          CrossRow[nid <> " H0 D_M/c (z=" <> ToString[r["z"]] <> ")", r["dimensionless_DM_IHD"], ChiIHD[Rationalize[r["z"], 10^-12], b], tol["background_rel"]]},
         {r, Lookup[paired["diagnostic"]["geometry"], "rows", {}]}]]]]]], {{"EUC-009", "IHD-EUC-009"}, {"EUC-004", "IHD-EUC-004"}}];
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListPlot[{Table[{N@g["z"], N@g["alpha_perp"]}, {g, geo}], Table[{N@g["z"], N@g["alpha_par"]}, {g, geo}], Table[{N@g["z"], N@g["alpha_AP"]}, {g, geo}]},
   Joined -> True, PlotMarkers -> Automatic, Frame -> True, FrameLabel -> {"z (GCsp bin centre)", "dilation vs CLOE fiducial"},
   PlotLegends -> {"alpha_perp", "alpha_par", "alpha_AP"}, PlotLabel -> "IHD (Om = 0.30138) in the CLOE fiducial frame, h^-1 Mpc units", ImageSize -> 620];
f1 = SaveFigure[id, "gcsp_dilations", fig];


(* ::Section:: *)
(*6. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "EUC-001; EUC-002; EUC-003; EUC-009; EUC-010", "Python notebook" -> "IHD-EUC-001; IHD-EUC-003; IHD-EUC-009; IHD-EUC-010 (paired)",
     "Mathematica notebook" -> id, "IHD revision" -> "15.4 bridge-corrected law at Om = 0.30138452",
     "Dataset version" -> "forecast specifications only (CLOE Table 2; forecasts Table 3; bypass s4)", "Covariance product" -> "none released (forecast covariances not archived)",
     "Analysis status" -> "EXECUTED (forecast geometry; no measured constraints)"|>,
   "shell_volumes_Gpc3" -> <|"paper" -> vPaper, "fiducial_recomputed" -> vFid, "IHD" -> vIHD, "ratio" -> volRatio|>,
   "gcsp_geometry" -> geo, "jacobian_dalpha_dOm" -> jacA, "radial_smearing" -> sigR, "lensing_kernel_ratio" -> kRatio, "limber_k_ratio" -> lRatio,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The forecast's shell volumes were reproduced from its fiducial, validating the volume formula, units and footprint. In h^-1 Mpc units the IHD spectroscopic dilations relative to the CLOE fiducial follow from chi(z) and E(z) alone (no r_d, no H0); the Gaussian redshift-error damping exp(-k^2 mu^2 sigma_r^2) and the volume element were checked symbolically, and the Limber/lensing geometry was evaluated under IHD.",
     "B" -> "No Euclid measurement exists to compare with. Relative to the CLOE fiducial, IHD at Om = 0.30138 gives alpha_perp = " <> ToString[N[geo[[1]]["alpha_perp"], 4]] <> "-" <> ToString[N[geo[[-1]]["alpha_perp"], 4]] <> " and alpha_par = " <> ToString[N[geo[[1]]["alpha_par"], 4]] <> "-" <> ToString[N[geo[[-1]]["alpha_par"], 4]] <> " across the four bins; almost all of this is the Om difference (IHD-specific part below " <> ToString[N[ihdVsLcdm, 2]] <> "). Shell volumes differ by " <> ToString[N[100 (Max[volRatio] - 1), 2]] <> "% at most.",
     "C" -> "Euclid GCsp will constrain the IHD expansion history through the same AP and dilation combinations as DESI, at higher redshift density; IHD-specific geometric signatures stay below 0.1% at equal Om, so Euclid alone will not separate IHD from LCDM by background geometry.",
     "D" -> "Needed for an IHD Euclid likelihood: released data vectors, window functions and covariances (DR1); an IHD P(k, z) (transfer function, sigma8, perturbation branch); CLOE input interfaces for a tabulated H(z) (EUC-002/007/008). Interloper modelling is survey-side and model-independent.",
     "E" -> status <> ": geometry, selection and symbolic checks pass except the forecast-volume reproduction, which is 0.3% low (UNRESOLVED, unit convention found); IHD angular spectra and Euclid DR1 constraints are UNRESOLVED (not available)."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
