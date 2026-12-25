(* ::Package:: *)

(* ::Title:: *)
(*IHDCore - shared IHD background definitions for the Mathematica supplements*)


(* ::Text:: *)
(*Source of every definition (corpus/text, PDF is the record):*)
(*  Cosmological Function F_I(Delta) = 1 - (artanh Delta + Delta)/L_log ..... Rev 9 s19; Rev 15.4 eq (20)*)
(*  Implicit law E^2 = Om(1+z)^3 + Or(1+z)^4 + alpha_I F_I(Delta(z)) ....... Rev 9 s16.1; Rev 15.4 s5*)
(*  Bridge Delta^2 = alpha_I/(alpha_I + E^2), x0 = zeta_I/alpha_I ........... Rev 15.3; Rev 15.4 eq (22), D15.4-4*)
(*  Present normalisation 1 - Om - Or = alpha_I F_I(sqrt(alpha_I/(1+alpha_I))) Rev 15.4 eq (23)*)
(*  E*^2(z) = 4 hbar^2 H0^2 [alpha_I + E^2(z)], E0* = 2 hbar H_eps ........... Rev 15.4 eqs (12)-(16)*)
(*  alpha_I = 8 pi G eps_I / (3 H0^2 c^2) .................................... Rev 15.4 eq (17)*)
(*  q = -1 + eps_H, eps_H = -dlnH/dN ........................................ Rev 9 (q0 = -1 + eps_H0)*)
(*  w_I = -1 - (1/3) dln rho_I/dN, rho_I = eps_I F_I(Delta) ................ Rev 9 s19*)
(*  zeta_I = 1 ............................................................... Rev 9 s16; Rev 16.1 s10*)
(*  L_log = 73.94740646 (D14.4-1, historical) or 73.028468 (D16.1-1, active) . Rev 14.4; Rev 16.1 s3*)
(*Flatness: the normalisation (23) has no curvature term, so the IHD branch is spatially flat by construction.*)
(*Nothing here is a Lambda-CDM substitute: LCDMe2 exists only as the matched comparison model (category 4).*)


BeginPackage["IHDCore`"];

$IHDWP::usage = "Working precision used throughout (digits).";
cKMS::usage = "Speed of light in km/s (exact).";
OmegaR::usage = "Radiation fraction used throughout the corpus (9 x 10^-5, exact).";
LlogHist::usage = "L_log of D14.4-1 (historical, 73.94740646).";
LlogRev161::usage = "L_log of D16.1-1 (active band, 73.028468 +- 0.000209).";
LlogRev161Sigma::usage = "Uncertainty on LlogRev161.";
ZetaI::usage = "zeta_I = 1 (corpus assumption).";
HistBranch::usage = "Category 1: frozen historical internal cosmology (Rev 9/10 IHD_REDSHIFT_SOP_FROZEN).";
Branch::usage = "Branch[Om, L] returns an association describing an IHD trial point (Om, L_log, Or).";
FI::usage = "FI[Delta, L] Cosmological Function.";
FIprime::usage = "FIprime[Delta, L] dF_I/dDelta.";
AlphaI::usage = "AlphaI[branch] solves the present normalisation (Rev 15.4 eq 23) for alpha_I.";
E2::usage = "E2[z, branch] solves the implicit IHD law for E^2(z) (bridge enforced).";
EIHD::usage = "EIHD[z, branch] = H_IHD(z)/H0.";
DeltaIHD::usage = "DeltaIHD[z, branch] Spacetime Transform Delta(z) from the bridge.";
DenomD::usage = "DenomD[Delta, L] = 1 - alpha F_I' dDelta/dE^2 = 1 - Delta^3(2-Delta^2)/(2L(1-Delta^2)).";
dE2dz::usage = "dE2dz[z, branch] exact derivative of E^2 by the implicit-function theorem.";
EpsH::usage = "EpsH[z, branch] = -dlnH/dN.";
QIHD::usage = "QIHD[z, branch] deceleration parameter -1 + eps_H.";
WI::usage = "WI[z, branch] equation of state of the IHD sector.";
ChiIHD::usage = "ChiIHD[z, branch] dimensionless comoving distance H0 D_M / c (quadrature).";
ODEBackground::usage = "ODEBackground[branch, zmax] independent NDSolve solution {e2[z], chi[z]} of the ODE form.";
DH::usage = "DH[z, branch, H0] Hubble distance c/H in Mpc."; DM::usage = "DM[z, branch, H0] in Mpc.";
DA::usage = "DA[z, branch, H0] in Mpc."; DL::usage = "DL[z, branch, H0] in Mpc.";
FAP::usage = "FAP[z, branch] = D_M H / c (ruler and H0 independent).";
HIHD::usage = "HIHD[z, branch, H0] in km/s/Mpc.";
E0Star::usage = "E0Star[branch, H0] in eV."; EeffStar::usage = "EeffStar[z, branch, H0] in eV.";
EpsilonI::usage = "EpsilonI[branch, H0] Gamma Energy Floor implied by alpha_I (J/m^3) - a reparameterisation, not a prediction.";
AlphaFromEps::usage = "AlphaFromEps[eps, H0] Rev 15.4 eq (17).";
OmegaBlind::usage = "OmegaBlind[alpha, L] = 1 - Or - alpha F_I(sqrt(alpha/(1+alpha))) Rev 15.4 eq (19).";
LCDMe2::usage = "LCDMe2[z, Om, Or, Ode] matched / fiducial flat LCDM E^2 (comparison only).";
ChiLCDM::usage = "ChiLCDM[z, Om, Or] dimensionless comoving distance of the matched flat LCDM.";
AgeGyr::usage = "AgeGyr[z, branch, H0] cosmic age at z in Gyr (Julian year).";
GNewton::usage = "G (CODATA 2018)."; HBarEVs::usage = "hbar in eV s (CODATA 2018)."; MpcKm::usage = "1 Mpc in km (IAU).";
ExactDecimal::usage = "ExactDecimal[\"0.307511457\"] exact rational from a decimal string (no SetPrecision on machine numbers).";
CovChecks::usage = "CovChecks[C] symmetry, eigenvalues, condition number, Cholesky.";
JSONReady::usage = "JSONReady[expr] converts numbers to machine reals for RawJSON export.";
HP::usage = "HP[x] high-precision string (20 significant digits).";
StatusRow::usage = "StatusRow[name, pass, detail] association for verification tables.";

Begin["`Private`"];

$IHDWP = 34;
ExactDecimal[s_String] := Module[{sg = If[StringStartsQ[s, "-"], -1, 1], t = StringDelete[s, "-"], ip, fp},
    {ip, fp} = PadRight[StringSplit[t, "."], 2, ""];
    sg FromDigits[ip <> fp]/10^StringLength[fp]] /; StringFreeQ[s, "e"];
ExactDecimal[s_String] := Module[{m, e}, {m, e} = StringSplit[s, "e"]; ExactDecimal[m] 10^ToExpression[e]];

cKMS = 299792458/1000;
OmegaR = 9/100000;
LlogHist = ExactDecimal["73.94740646"];
LlogRev161 = ExactDecimal["73.028468"];
LlogRev161Sigma = ExactDecimal["0.000209"];
ZetaI = 1;
GNewton = ExactDecimal["6.67430e-11"];
HBarEVs = ExactDecimal["6.582119569e-16"];
MpcKm = ExactDecimal["3.0856775814913673e19"];

HistBranch = <|"Name" -> "Historical internal (Rev 9/10 frozen; archival per Rev 13.1)",
   "H0" -> ExactDecimal["67.777941"], "Om" -> ExactDecimal["0.307511457"],
   "OI" -> ExactDecimal["0.692398543"], "Or" -> OmegaR, "L" -> LlogHist|>;

Branch[om_, l_: LlogHist, or_: OmegaR] := <|"Om" -> SetPrecision[om, Infinity], "L" -> l, "Or" -> or|>;  (* trial points are taken as exact *)

FI[d_, l_] := 1 - (ArcTanh[d] + d)/l;
FIprime[d_, l_] := -(1/(1 - d^2) + 1)/l;

ClearAll[alphaCache];
AlphaI[b_Association] := alphaCache[b["Om"], b["L"], b["Or"]];
alphaCache[om_, l_, or_] := alphaCache[om, l, or] = Module[{a},
   a /. FindRoot[a FI[Sqrt[a/(1 + a)], l] - (1 - om - or), {a, 1/10, 5},
      Method -> "Brent", WorkingPrecision -> $IHDWP, AccuracyGoal -> $IHDWP - 6, PrecisionGoal -> $IHDWP - 6]];

base[z_, b_] := b["Om"] (1 + z)^3 + b["Or"] (1 + z)^4;

(* For bz > 10^6 the bracket cannot be resolved at fixed working precision; there the map
   e -> bz + alpha F_I(sqrt(alpha/(alpha+e))) is a contraction with factor < 10^-9, so iterate it. *)
E2[z_?NumericQ, b_Association] := Module[{a = AlphaI[b], bz = base[SetPrecision[z, Infinity], b]},
    FixedPoint[N[bz + a FI[Sqrt[a/(a + #)], b["L"]], $IHDWP] &, N[bz + a, $IHDWP], 50]] /;
   base[SetPrecision[z, Infinity], b] > 10^6;
E2[z_?NumericQ, b_Association] := Module[{a = AlphaI[b], bz = base[SetPrecision[z, Infinity], b], e},
   e /. FindRoot[bz + a FI[Sqrt[a/(a + e)], b["L"]] - e, {e, bz, bz + 2 a + 1},
      Method -> "Brent", WorkingPrecision -> $IHDWP, AccuracyGoal -> $IHDWP - 6, PrecisionGoal -> $IHDWP - 6]];
EIHD[z_?NumericQ, b_Association] := Sqrt[E2[z, b]];
DeltaIHD[z_?NumericQ, b_Association] := Sqrt[AlphaI[b]/(AlphaI[b] + E2[z, b])];

DenomD[d_, l_] := 1 - d^3 (2 - d^2)/(2 l (1 - d^2));
dE2dz[z_?NumericQ, b_Association] := Module[{zz = SetPrecision[z, Infinity], d = DeltaIHD[z, b]},
   (3 b["Om"] (1 + zz)^2 + 4 b["Or"] (1 + zz)^3)/DenomD[d, b["L"]]];
EpsH[z_?NumericQ, b_Association] := (1 + SetPrecision[z, Infinity]) dE2dz[z, b]/(2 E2[z, b]);
QIHD[z_?NumericQ, b_Association] := -1 + EpsH[z, b];
WI[z_?NumericQ, b_Association] := Module[{d = DeltaIHD[z, b], a = AlphaI[b], l = b["L"]},
   (* d rho/dz = alpha F'(Delta) dDelta/dE^2 dE^2/dz ; dDelta/dE^2 = -Delta^3/(2 alpha) *)
   -1 + (1 + SetPrecision[z, Infinity])/3 (a FIprime[d, l] (-d^3/(2 a)) dE2dz[z, b])/(a FI[d, l])];

ChiIHD[z_?NumericQ, b_Association, opts___] := If[z == 0, 0,
   NIntegrate[1/EIHD[t, b], {t, 0, SetPrecision[z, Infinity]}, opts, WorkingPrecision -> $IHDWP - 4,
    PrecisionGoal -> 16, AccuracyGoal -> 24, MaxRecursion -> 30]];

ODEBackground[b_Association, zmax_, wp_: 40] := Module[{a, l = b["L"], e2, chi, z, e20, s, x},
   (* independent of the root-solver chain: alpha_I and E^2(0)=1 are re-derived at higher precision;
      E^2(0) = 1 holds exactly by the normalisation (23) *)
   a = x /. FindRoot[x FI[Sqrt[x/(1 + x)], l] - (1 - b["Om"] - b["Or"]), {x, 1/10, 5}, Method -> "Brent",
       WorkingPrecision -> wp + 15, AccuracyGoal -> wp + 8, PrecisionGoal -> wp + 8];
   e20 = 1;
   s = NDSolve[{e2'[z] == (3 b["Om"] (1 + z)^2 + 4 b["Or"] (1 + z)^3)/DenomD[Sqrt[a/(a + e2[z])], l],
      chi'[z] == 1/Sqrt[e2[z]], e2[0] == e20, chi[0] == 0}, {e2, chi}, {z, 0, zmax},
     WorkingPrecision -> wp, PrecisionGoal -> wp - 8, AccuracyGoal -> wp - 6, MaxSteps -> 10^6,
     Method -> {"ExplicitRungeKutta", "DifferenceOrder" -> 8}];
   <|"e2" -> (e2 /. First[s]), "chi" -> (chi /. First[s])|>];

HIHD[z_, b_, h0_] := h0 EIHD[z, b];
DH[z_, b_, h0_] := cKMS/h0/EIHD[z, b];
DM[z_, b_, h0_] := cKMS/h0 ChiIHD[z, b];
DA[z_, b_, h0_] := DM[z, b, h0]/(1 + z);
DL[z_, b_, h0_] := DM[z, b, h0] (1 + z);
FAP[z_, b_] := ChiIHD[z, b] EIHD[z, b];

h0SI[h0_] := h0/MpcKm;  (* s^-1 *)
E0Star[b_, h0_] := 2 HBarEVs h0SI[h0] Sqrt[AlphaI[b]];
EeffStar[z_, b_, h0_] := 2 HBarEVs h0SI[h0] Sqrt[AlphaI[b] + E2[z, b]];
rhoC[h0_] := 3 h0SI[h0]^2/(8 Pi GNewton);           (* kg m^-3 *)
EpsilonI[b_, h0_] := AlphaI[b] rhoC[h0] (cKMS 1000)^2;  (* J m^-3 *)
AlphaFromEps[eps_, h0_] := 8 Pi GNewton eps/(3 h0SI[h0]^2 (cKMS 1000)^2);
OmegaBlind[a_, l_, or_: OmegaR] := 1 - or - a FI[Sqrt[a/(1 + a)], l];

LCDMe2[z_, om_, or_: OmegaR, ode_: Automatic] := om (1 + z)^3 + or (1 + z)^4 + If[ode === Automatic, 1 - om - or, ode];
ChiLCDM[z_?NumericQ, om_, or_: OmegaR] := If[z == 0, 0, NIntegrate[1/Sqrt[LCDMe2[t, om, or]], {t, 0, SetPrecision[z, Infinity]},
    WorkingPrecision -> $IHDWP - 4, PrecisionGoal -> 16]];

AgeGyr[z_?NumericQ, b_, h0_] := Module[{gyr = 36525/100 86400 10^9},
   NIntegrate[1/((1 + t) EIHD[t, b]), {t, SetPrecision[z, Infinity], Infinity}, WorkingPrecision -> 26, PrecisionGoal -> 12,
     MaxRecursion -> 40]/h0SI[h0]/gyr];

CovChecks[c_?MatrixQ] := Module[{ev = Eigenvalues[c], chol},
   chol = Quiet@Check[CholeskyDecomposition[c], $Failed];
   <|"n" -> Length[c], "symmetric" -> SymmetricMatrixQ[c, Tolerance -> 0],
     "maxAsymmetry" -> Max[Abs[c - Transpose[c]]],
     "minEigenvalue" -> Min[ev], "maxEigenvalue" -> Max[ev], "condition" -> Max[ev]/Min[ev],
     "rank" -> MatrixRank[c], "positiveDefinite" -> PositiveDefiniteMatrixQ[c], "choleskyOK" -> (chol =!= $Failed)|>];

JSONReady[x_?NumericQ] := If[Head[x] === Integer && Abs[x] < 2^53, x, N[x]];
JSONReady[x_Association] := JSONReady /@ x;
JSONReady[x_List] := JSONReady /@ x;
JSONReady[x_] := x;
HP[x_] := ToString[N[x, 20], InputForm, NumberMarks -> False];
(* a check that does not evaluate to True/False (or an explicit status string) is a FAIL, never a silent pass *)
StatusRow[name_, pass_, detail_] := <|"check" -> name, "status" -> Which[pass === True, "PASS", pass === False, "FAIL", StringQ[pass], pass, True, "FAIL"],
   "detail" -> If[BooleanQ[pass] || StringQ[pass], detail, "check did not evaluate to True/False: " <> ToString[pass] <> "; " <> ToString[detail]]|>;

End[];
EndPackage[];
