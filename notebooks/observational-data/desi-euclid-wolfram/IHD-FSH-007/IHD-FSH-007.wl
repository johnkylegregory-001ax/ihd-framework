(* ::Package:: *)

(* ::Title:: *)
(*IHD-FSH-007 - Full-shape clustering: geometric mapping, dilations and growth degeneracies (Mathematica supplement)*)


(* ::Text:: *)
(*Paper: DESI-FSH-001 (Song et al., DESI DR1 LRG2 with varying power-spectrum shape, arXiv:2610.21235). Related: DESI-FSH-005/006 (joint FS + DR2 BAO, not used: they reuse DR2 BAO).*)
(*Paired Python notebook: IHD-FSH-001. No IHD perturbation-level power-spectrum model exists in the corpus beyond P-B0 (mu = Sigma = 1), so no full-shape IHD likelihood is claimed.*)
(*Values verified against the archived PDF text: single template (s4.2) alpha_perp = 0.940 +- 0.021, alpha_par = 0.967 +0.049/-0.042, alpha_iso = 0.950 +0.017/-0.016, alpha_AP = 1.028 +0.066/-0.057, f sigma8 = 0.445 +0.048/-0.046; multi template (s4.3) alpha_iso = 0.950 +0.017/-0.016, alpha_AP = 1.030 +0.064/-0.058, f sigma8 = 0.444 +0.050/-0.047; z_eff = 0.7.*)


(* ::Section:: *)
(*Setup*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];  (* script or notebook *)
Get[FileNameJoin[{$here, "..", "IHDCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "IHD-FSH-007";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
omRef = ExactDecimal["0.30138452"]; bRef = Branch[omRef, LlogHist]; zE = 7/10;


(* ::Section:: *)
(*1. Geometric mapping between observed and true coordinates*)


(* ::Text:: *)
(*With alpha_par = (D_H/r_d)/(D_H/r_d)_fid and alpha_perp = (D_M/r_d)/(D_M/r_d)_fid, observed wavevectors map as k_par' = k_par/alpha_par, k_perp' = k_perp/alpha_perp.*)
(*In (k, mu): k' = (k/alpha_perp) sqrt(1 + mu^2 (1/F^2 - 1)), mu' = (mu/F)/sqrt(1 + mu^2 (1/F^2 - 1)), F = alpha_par/alpha_perp; P_obs(k, mu) = P(k', mu')/(alpha_par alpha_perp^2).*)


Clear[k, mu, ap, at, kp, kt];
kPrime = Sqrt[(k mu/ap)^2 + (k Sqrt[1 - mu^2]/at)^2];
muPrime = (k mu/ap)/kPrime;
fF = ap/at;
addCheck["Symbolic: k' = (k/alpha_perp) sqrt(1 + mu^2(1/F^2 - 1))",
  FullSimplify[kPrime == k/at Sqrt[1 + mu^2 (1/fF^2 - 1)], k > 0 && ap > 0 && at > 0 && 0 <= mu <= 1], "FullSimplify"];
addCheck["Symbolic: mu' = (mu/F)/sqrt(1 + mu^2(1/F^2 - 1))",
  FullSimplify[muPrime == (mu/fF)/Sqrt[1 + mu^2 (1/fF^2 - 1)], k > 0 && ap > 0 && at > 0 && 0 <= mu <= 1], "FullSimplify"];
jacVol = Det[D[{kp/ap, kt/at}, {{kp, kt}}]];   (* per transverse direction; 3D volume factor is 1/(alpha_par alpha_perp^2) *)
addCheck["Symbolic: 3D k-space volume Jacobian = 1/(alpha_par alpha_perp^2)",
  Simplify[Det[DiagonalMatrix[{1/ap, 1/at, 1/at}]] == 1/(ap at^2)], ToString[InputForm[jacVol]] <> " (2D slice), 3D determinant checked"];


(* ::Section:: *)
(*2. DESI-convention dilations: internal consistency of the published values*)


aT = ExactDecimal["0.940"]; aP = ExactDecimal["0.967"];
isoFrom = (aP aT^2)^(1/3); apFrom = aP/aT;
addCheck["Published single-template alpha_iso = (alpha_par alpha_perp^2)^(1/3)", Abs[isoFrom - ExactDecimal["0.950"]] < 0.0015,
  "from (0.967, 0.940): " <> ToString[N[isoFrom, 5]] <> " vs 0.950"];
addCheck["Published single-template alpha_AP = alpha_par/alpha_perp", Abs[apFrom - ExactDecimal["1.028"]] < 0.0015,
  "from (0.967, 0.940): " <> ToString[N[apFrom, 5]] <> " vs 1.028"];
(* inverse map and its Jacobian *)
invMap = Solve[{iso == (p t^2)^(1/3), ra == p/t}, {p, t}, PositiveReals];
addCheck["Symbolic inverse: alpha_par = alpha_iso alpha_AP^(2/3), alpha_perp = alpha_iso alpha_AP^(-1/3)",
  Length[invMap] == 1 && FullSimplify[({p, t} /. First[invMap]) == {iso ra^(2/3), iso ra^(-1/3)}, iso > 0 && ra > 0], ToString[InputForm[invMap]]];


(* ::Section:: *)
(*3. IHD prediction of the ruler-free part (alpha_AP) and the ruler-dependent part (alpha_iso)*)


(* ::Text:: *)
(*alpha_AP = F_AP,fid/F_AP,IHD needs only the fiducial Om (template omega_c = 0.1202, omega_b = 0.02236, massless neutrinos; h = 0.6736 assumed, see IHD-APG-001).*)
(*alpha_iso also needs (r_d H0)_fid/(r_d H0)_IHD. IHD does not predict r_d and the template r_d is not printed, so alpha_iso can only be expressed in terms of the unknown ruler ratio.*)


omFid = (ExactDecimal["0.1202"] + ExactDecimal["0.02236"])/ExactDecimal["0.6736"]^2;
fapFid = ChiLCDM[zE, omFid] Sqrt[LCDMe2[zE, omFid]];
aAPihd = fapFid/FAP[zE, bRef];
(* alpha_iso = R * [chi_IHD^2 / E_IHD]^(1/3) / [chi_fid^2 / E_fid]^(1/3), R = (H0 r_d)_fid/(H0 r_d)_IHD *)
dvShape[ch_, e_] := (ch^2/e)^(1/3);
shapeRatio = dvShape[ChiIHD[zE, bRef], EIHD[zE, bRef]]/dvShape[ChiLCDM[zE, omFid], Sqrt[LCDMe2[zE, omFid]]];
rNeeded = ExactDecimal["0.950"]/shapeRatio;
addCheck["alpha_AP(IHD, z = 0.7) vs multi-template 1.030 +0.064/-0.058", Abs[(ExactDecimal["1.030"] - aAPihd)/ExactDecimal["0.058"]] < 2,
  "IHD " <> ToString[N[aAPihd, 6]] <> ", pull " <> ToString[N[(ExactDecimal["1.030"] - aAPihd)/ExactDecimal["0.058"], 3]]];
addCheck["alpha_iso: no IHD prediction without an r_d derivation", "UNRESOLVED",
  "alpha_iso = R x " <> ToString[N[shapeRatio, 6]] <> "; the measured 0.950 requires R = (H0 r_d)_fid/(H0 r_d)_IHD = " <> ToString[N[rNeeded, 5]]];


(* ::Section:: *)
(*4. Growth-amplitude degeneracy (linear Kaiser)*)


(* ::Text:: *)
(*P_s(k, mu) = (b sigma8 + f sigma8 mu^2)^2 P_hat(k), with P_hat the sigma8 = 1 linear spectrum. Legendre multipoles P_0, P_2, P_4 depend on (b, f, sigma8) only through b sigma8 and f sigma8: the Jacobian has rank 2.*)
(*This is why the paper reports f sigma8, and why an IHD growth comparison needs a sigma8 normalisation that the corpus does not supply.*)


ps = (b s8 + f s8 m^2)^2;   (* P_lin normalised to sigma8 = 1, so the amplitude enters as sigma8^2 *)
mult = Table[(2 l + 1)/2 Integrate[ps LegendreP[l, m], {m, -1, 1}], {l, {0, 2, 4}}];
jK = D[mult, {{b, f, s8}}];
addCheck["Symbolic: Kaiser multipoles have rank-2 Jacobian in (b, f, sigma8)",
  MatrixRank[jK /. {b -> 2, f -> 4/5, s8 -> 4/5}] == 2 && FullSimplify[mult - (mult /. {b -> b c, f -> f c, s8 -> s8/c}), c > 0] === {0, 0, 0},
  "rank " <> ToString[MatrixRank[jK /. {b -> 2, f -> 4/5, s8 -> 4/5}]] <> "; invariant under (b, f, sigma8) -> (c b, c f, sigma8/c), i.e. at fixed b sigma8 and f sigma8"];
(* AP-RSD partial degeneracy: quadrupole-to-monopole ratio for a power-law P(k) ~ k^n under a small AP distortion *)
ratioQ[beta_, eps_, n_] := Module[{kk = 1, mm, kpr, mpr, pobs},
   kpr = Sqrt[1 + mm^2 (1/(1 + eps)^2 - 1)]; mpr = (mm/(1 + eps))/kpr;
   pobs = (1 + beta mpr^2)^2 kpr^n;
   NIntegrate[5/2 pobs LegendreP[2, mm], {mm, -1, 1}, WorkingPrecision -> 20]/NIntegrate[1/2 pobs, {mm, -1, 1}, WorkingPrecision -> 20]];
beta0 = 2/5; nInd = -3/2;
dRdBeta = (ratioQ[beta0 + 1/1000, 0, nInd] - ratioQ[beta0 - 1/1000, 0, nInd])/(2/1000);
dRdEps = (ratioQ[beta0, 1/1000, nInd] - ratioQ[beta0, -1/1000, nInd])/(2/1000);
addCheck["AP-RSD degeneracy: P2/P0 responds to both beta and the AP distortion (power law n = -3/2)", dRdBeta != 0 && dRdEps != 0,
  "dR/dbeta = " <> ToString[N[dRdBeta, 5]] <> ", dR/deps = " <> ToString[N[dRdEps, 5]] <> "; a 1% AP error mimics dbeta = " <> ToString[N[dRdEps/dRdBeta/100, 3]]];
(* IHD-vs-LCDM AP distortion at equal Om, translated into an apparent beta shift *)
epsIHD = FAP[zE, bRef]/(ChiLCDM[zE, omRef] Sqrt[LCDMe2[zE, omRef]]) - 1;
addCheck["IHD-LCDM AP distortion at z = 0.7 (equal Om) as an apparent beta shift", True,
  "eps = " <> ToString[N[epsIHD, 4]] <> " -> dbeta ~ " <> ToString[N[-epsIHD dRdEps/dRdBeta, 3]] <> " (vs measured fsigma8 error ~ 11%)"];
addCheck["IHD f sigma8 prediction", "UNRESOLVED",
  "requires sigma8 normalisation (not in corpus) and accepts P-B0 only conditionally; the shape-only P-B0 growth is in IHD-GRW-001"];


(* ::Section:: *)
(*5. Python cross-validation*)


py = PythonRef[]; tol = $Tolerances;
cross = {};
paired = PairedPython["DESI-FSH-001", "IHD-FSH-001"];
If[! MissingQ[paired], With[{rows = paired["diagnostic"]["geometry"]["rows"], b = Branch[SetPrecision[paired["diagnostic"]["observational_baseline"]["omega_m_obs_given_IHD"], Infinity], LlogHist]},
   cross = Flatten@Table[{CrossRow["IHD-FSH-001 E_IHD(z=" <> ToString[r["z"]] <> ")", r["E_IHD"], EIHD[Rationalize[r["z"], 10^-12], b], tol["background_rel"]],
       CrossRow["IHD-FSH-001 H0 D_M/c (z=" <> ToString[r["z"]] <> ")", r["dimensionless_DM_IHD"], ChiIHD[Rationalize[r["z"], 10^-12], b], tol["background_rel"]],
       CrossRow["IHD-FSH-001 F_AP_IHD(z=" <> ToString[r["z"]] <> ")", r["F_AP_IHD"], FAP[Rationalize[r["z"], 10^-12], b], tol["background_rel"]]}, {r, rows}]];
  pub = Lookup[paired["diagnostic"], "published_summary", <||>];
  If[KeyExistsQ[pub, "alpha_AP"], addCheck["Python attachment alpha_AP central value matches the PDF multi-template value", pub["alpha_AP"][[1]] == 1.03,
    "attachment " <> ToString[pub["alpha_AP"]]]]];
cross = Join[cross, {CrossRow["F_AP(z=0.706), Om=0.30138452 (fit_bao)", py["background"]["bf154"]["rows"]["0.706"]["FAP"], FAP[706/1000, bRef], tol["background_rel"]]}];
crossFail = Count[cross[[All, "status"]], "FAIL"];

fig = ListLinePlot[Table[{N@F, N[ratioQ[beta0, F - 1, nInd]]}, {F, 96/100, 104/100, 1/100}], Frame -> True,
   FrameLabel -> {"1 + eps (AP distortion)", "P2/P0 (beta = 0.4, n = -3/2)"}, PlotMarkers -> Automatic,
   GridLines -> {{N[1 + epsIHD]}, None}, PlotLabel -> "AP distortion leaks into the RSD quadrupole; IHD offset marked", ImageSize -> 600];
f1 = SaveFigure[id, "ap_rsd_leakage", fig];


(* ::Section:: *)
(*6. Report*)


status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Paper ID" -> "DESI-FSH-001", "Python notebook" -> "IHD-FSH-001 (paired)", "Mathematica notebook" -> id,
     "IHD revision" -> "15.4 bridge-corrected law; P-B0 branch for growth statements (Rev 15 s5)",
     "Dataset version" -> "DESI DR1 LRG2, published summary values (arXiv:2610.21235v1 s4.2-4.3)",
     "Covariance product" -> "none released (1D asymmetric errors only)", "Analysis status" -> "EXECUTED"|>,
   "published" -> <|"single" -> <|"alpha_perp" -> aT, "alpha_par" -> aP, "alpha_iso" -> ExactDecimal["0.950"], "alpha_AP" -> ExactDecimal["1.028"]|>,
     "multi" -> <|"alpha_iso" -> ExactDecimal["0.950"], "alpha_AP" -> ExactDecimal["1.030"], "fsigma8" -> ExactDecimal["0.444"]|>|>,
   "fiducial_Om" -> omFid, "alpha_AP_IHD" -> aAPihd, "alpha_iso_shape_ratio" -> shapeRatio, "ruler_ratio_needed" -> rNeeded,
   "ap_rsd" -> <|"dR_dbeta" -> dRdBeta, "dR_deps" -> dRdEps, "eps_IHD_minus_LCDM" -> epsIHD|>,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "The observed-to-true coordinate map (k', mu') and the 1/(alpha_par alpha_perp^2) volume factor were verified symbolically, as was the inverse map from (alpha_iso, alpha_AP) to (alpha_par, alpha_perp). In linear Kaiser theory the multipoles have a rank-2 Jacobian in (b, f, sigma8), so only b sigma8 and f sigma8 are measurable. An AP distortion leaks into P2/P0 with dR/deps = " <> ToString[N[dRdEps, 4]] <> " against dR/dbeta = " <> ToString[N[dRdBeta, 4]] <> ".",
     "B" -> "The ruler-free LRG2 alpha_AP = 1.030 (+0.064/-0.058) is consistent with the IHD value " <> ToString[N[aAPihd, 5]] <> ". The isotropic dilation alpha_iso = 0.950 cannot be predicted: it needs (H0 r_d)_fid/(H0 r_d)_IHD = " <> ToString[N[rNeeded, 4]] <> ", and IHD does not derive r_d.",
     "C" -> "Full-shape geometry tests IHD only through F_AP at present, with the same conclusion as IHD-APG-001. The IHD-LCDM AP difference at equal Om (" <> ToString[N[epsIHD, 3]] <> ") would shift beta by about " <> ToString[N[Abs[epsIHD dRdEps/dRdBeta], 2]] <> ", far below current errors.",
     "D" -> "An IHD full-shape likelihood needs: the P-B1 perturbation sector (or acceptance of P-B0), a sigma8 normalisation, an IHD r_d, and the released LRG2 data vector, window and covariance.",
     "E" -> status <> ": mapping, consistency and degeneracy checks pass; alpha_iso and f sigma8 predictions are UNRESOLVED."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
