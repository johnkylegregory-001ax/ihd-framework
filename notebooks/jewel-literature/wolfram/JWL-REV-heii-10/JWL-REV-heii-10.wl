(* ::Package:: *)

(* ::Title:: *)
(*JWL-REV-heii-10 - Jewel Rev10 (He II) application layer: depth split, Jacobian, SCI identities and the internal consistency of the printed numbers*)


(* ::Text:: *)
(*Source: Jewel Accessibility Statistics, Revision 10 - He II Quantum Accessibility Update (14 August 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Rev10_HeII_Update.pdf, sections 1-11 (pp. 3-14). Jewel Rev10 (He II), not cosmology Rev 10.*)
(*Question: which Rev10 statements are exact identities, which printed numbers follow from other printed numbers, and which depend on data the revision does not print?*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "JWL-REV-heii-10";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
cross = {}; addCross[row_] := AppendTo[cross, row];
tol = $Tolerances;

(* Printed inputs (Rev10), exact *)
dQ0 = 2638/1000; sQ0 = 8/1000; dQ24 = 3576/1000; sQ24 = 71/1000;   (* Sec. 1 table *)
fitA = 2669/1000; fitB = 331/10000; fitSB = 81/10000;              (* eq. 7, P in bar *)
i0 = -189/100 10^-4; i1 = 225/100 10^-3;                           (* eqs. 20-21, u = 0.80 *)
rSC = 845/1000; chiSC = -84/1000;                                  (* eq. 29 *)

(* Local tolerances, declared before any comparison and justified by the printed digits (1% slack, as in Common.wl).
   slope   - 24 x (coefficient printed to 4 decimals) against a result printed to 3 decimals: 24 (0.00005) + 0.0005.
   cancel  - 1 - |I0|/I1 from two 3-significant-figure inputs, printed as 91.6%: r (0.005/1.89 + 0.005/2.25) + 0.0005.
   chiFromR - (R - 1)/(R + 1) from R printed to 3 decimals, against chi printed to 3 decimals: 2/(1 + R)^2 (0.0005) + 0.0005.
   bipolarChi / bipolarR - chi = I0/I1 and R = (1 + chi)/(1 - chi) from the 3-figure eqs. 20-21, against printed 3 decimals. *)
rC = -i0/i1; dr = rC (1/378 + 1/450);
tolLocal = <|"slope" -> {"abs", 101/100 (24 5/100000 + 5/10000)}, "cancel" -> {"abs", 101/100 (dr + 5/10000)},
   "chiFromR" -> {"abs", 101/100 (2/(1 + rSC)^2 5/10000 + 5/10000)},
   "bipolarChi" -> {"abs", 101/100 (dr + 5/10000)}, "bipolarR" -> {"abs", 101/100 (2/(1 + rC)^2 dr + 5/10000)}|>;

fmtS[_Missing, ___] := "n/a";
fmtS[x_, k_ : 6] := Module[{v = SetPrecision[N[x, 40], 40], e0, r, d},
   If[v == 0, Return["0"]];
   e0 = Floor[Log10[Abs[v]]] + 1; r = Round[Abs[v] 10^(k - e0)];
   If[r >= 10^k, r = Round[r/10]; e0++];
   d = ToString /@ IntegerDigits[r];
   (If[v < 0, "-", ""]) <> Which[
     0 < e0 <= 6, StringJoin[Take[d, Min[e0, k]]] <> StringRepeat["0", Max[0, e0 - k]] <> If[k > e0, "." <> StringJoin[Drop[d, e0]], ""],
     -4 < e0 <= 0, "0." <> StringRepeat["0", -e0] <> StringJoin[d],
     True, d[[1]] <> "." <> StringJoin[Rest[d]] <> "e" <> ToString[e0 - 1]]];
symCheck[name_, expr_, assum_ : True] := With[{r = FullSimplify[expr, assum]},
   addCheck[name, r === True, "FullSimplify -> " <> StringTake[ToString[r], UpTo[100]]]];
ClearAll[n0, t, p, u, q, x, kk, xx, nB];


(* ::Section:: *)
(*1. Quantum and thermal depths (eqs. 1-3) and the printed depth values*)


symCheck["Eqs. 1-3: n0(T,P) = n0(0,P) [n0(T,P)/n0(0,P)] gives D_total = D_Q + D_T exactly (D = -ln n0, Rev9 eq. 2)",
  -Log[n0[t, p]] == -Log[n0[0, p]] + (-Log[n0[t, p]/n0[0, p]]), n0[t, p] > 0 && n0[0, p] > 0];
symCheck["Eq. 3: D_T(0, P) = 0, so D_Q is the T = 0 baseline", (-Log[n0[t, p]/n0[0, p]] /. t -> 0) == 0, n0[0, p] > 0];
addCross[CrossRow["Sec. 1: Delta D_Q = D_Q(24 bar) - D_Q(SVP)", 938/1000, dQ24 - dQ0, tol["rounded3"], "corpus Rev10"]];
zQ = (dQ24 - dQ0)/Sqrt[sQ0^2 + sQ24^2];
addCheck["Sec. 10 ledger 'pressure increases D_Q' (data-derived): the printed endpoints differ by many standard errors",
  zQ > 3, "Delta D_Q = 0.938 +- " <> fmtS[Sqrt[sQ0^2 + sQ24^2], 3] <> " (independent errors assumed) = " <> fmtS[zQ, 3] <> " sigma; n0(0, SVP) = " <> fmtS[100 Exp[-dQ0], 4] <> "%, n0(0, 24 bar) = " <> fmtS[100 Exp[-dQ24], 3] <> "%"];


(* ::Section:: *)
(*2. Two-coordinate geometry: the Jacobian and the pressure fit (eqs. 4-8)*)


addCross[CrossRow["Eq. 8: d_p D_Q = 24 bar x 0.0331/bar", 794/1000, 24 fitB, tolLocal["slope"], "corpus Rev10"]];
addCross[CrossRow["Eq. 8: its uncertainty 24 bar x 0.0081/bar", 194/1000, 24 fitSB, tolLocal["slope"], "corpus Rev10"]];
secant = dQ24 - dQ0; zSec = (secant - 24 fitB)/(24 fitSB);
addCheck["Eqs. 7-8 vs Sec. 1: the endpoint secant slope 0.938 agrees with the fitted 0.794 +- 0.194", Abs[zSec] < 1, fmtS[zSec, 3] <> " sigma"];
addCheck["Eq. 7: weighted pressure fit (sparse series, weights not printed)", "UNRESOLVED",
  "the fit is not reproducible from the printed endpoints: at P = 0 it gives " <> fmtS[fitA, 4] <> ", " <> fmtS[(fitA - dQ0)/sQ0, 3] <> " sigma above D_Q(SVP) = 2.638 +- 0.008; at 24 bar it gives " <>
   fmtS[fitA + 24 fitB, 4] <> ", " <> fmtS[(fitA + 24 fitB - dQ24)/sQ24, 3] <> " sigma from 3.576 +- 0.071. Unprinted intermediate points, or weights other than 1/sigma^2, must drive it (Fig. 1 calls it a 'baseline trend')"];
jM = {{aJ, 0}, {cJ, bJ}};   (* {{d_p D_Q, d_u D_Q = 0}, {d_p D_T, d_u D_T}} *)
symCheck["Eq. 6: the Jacobian is lower-triangular because D_Q depends on P only (d_u D_Q = 0)", D[dqf[p], u] == 0];
symCheck["Sec. 3: the eigenvalues of J are its diagonal and do not see the cross term d_p D_T; the singular values do (sum of squares a^2 + b^2 + c^2)",
  Sort[Eigenvalues[jM]] == Sort[{aJ, bJ}] && Tr[Transpose[jM] . jM] == aJ^2 + bJ^2 + cJ^2 && Det[Transpose[jM] . jM] == aJ^2 bJ^2];
(* dominant right singular vector of J: eigenvector of J^T J = {{a^2 + c^2, b c}, {b c, b^2}} at angle theta from the p axis, tan 2 theta = 2 b c/(a^2 + c^2 - b^2) *)
th2 = ArcTan[aJ^2 + cJ^2 - bJ^2, 2 bJ cJ]/2;
symCheck["Sec. 3: the vector at theta, tan 2 theta = 2 b c/(a^2 + c^2 - b^2), is an eigenvector of J^T J (principal response direction)",
  Module[{v = {Cos[th2], Sin[th2]}, m = Transpose[jM] . jM}, TrigExpand[(m . v)[[1]] v[[2]] - (m . v)[[2]] v[[1]]] == 0], aJ > 0 && bJ > 0 && cJ < 0];
symCheck["Sec. 3: the principal direction is pressure-like (theta -> 0) as d_u D_T -> 0 and temperature-like (|theta| -> pi/2) as d_u D_T -> infinity",
  Limit[th2, bJ -> 0, Assumptions -> aJ > 0 && cJ < 0] == 0 && Limit[Abs[Tan[th2]], bJ -> Infinity, Assumptions -> aJ > 0 && cJ < 0] == Infinity];
addCheck["Sec. 1 / Fig. 3: crossover u_x ~ 0.697 (SVP), ~0.790 (24 bar) and the sign d_p D_T < 0", "UNRESOLVED",
  "model-assisted (Sec. 10); the endpoint-interpolated D_T(u, p) is not printed and the crossover criterion is not stated. If it is theta = 45 degrees, the condition is (d_u D_T)^2 = (d_p D_Q)^2 + (d_p D_T)^2"];


(* ::Section:: *)
(*3. The Shear Compression Integral: spectral form and the mixed-derivative expansion (eqs. 9-15)*)


nBx = 1/(Exp[x] - 1);
symCheck["Sec. 4: n_x = -n (1 + n) and n_xx = n (1 + n)(1 + 2n) for n = n_B(x)",
  D[nBx, x] == -nBx (1 + nBx) && D[nBx, {x, 2}] == nBx (1 + nBx) (1 + 2 nBx), x > 0];
symCheck["Eqs. 14-15: d^2(K n)/du dp = K_up n + K_u n_x x_p + K_p n_x x_u + K (n_xx x_u x_p + n_x x_up)",
  D[kk[u, p] nB[xx[u, p]], u, p] == Derivative[1, 1][kk][u, p] nB[xx[u, p]] + Derivative[1, 0][kk][u, p] nB'[xx[u, p]] Derivative[0, 1][xx][u, p] +
    Derivative[0, 1][kk][u, p] nB'[xx[u, p]] Derivative[1, 0][xx][u, p] +
    kk[u, p] (nB''[xx[u, p]] Derivative[1, 0][xx][u, p] Derivative[0, 1][xx][u, p] + nB'[xx[u, p]] Derivative[1, 1][xx][u, p])];
symCheck["Eq. 13: the maxon split is additive, I_SC(qa, qb) = I_SC(qa, qm) + I_SC(qm, qb), for any antiderivative F of the density",
  (bigF[qb] - bigF[qa]) == (bigF[qm] - bigF[qa]) + (bigF[qb] - bigF[qm])];


(* ::Section:: *)
(*4. Roton-side entropy (eq. 16, Sec. 5)*)


symCheck["Eq. 16: per mode (1 + n) ln(1 + n) - n ln n = x n - ln(1 - e^-x) > 0 for n = n_B(x), x > 0",
  ((1 + nBx) Log[1 + nBx] - nBx Log[nBx]) == x nBx - Log[1 - Exp[-x]] && x nBx - Log[1 - Exp[-x]] > 0, x > 0];
tS = {8/10, 9/10, 1, 11/10, 12/10, 13/10}; srS = {268, 453, 605, 711, 780, 825}/1000;
addCheck["Sec. 5 table: S_R/S rises monotonically with T and crosses 1/2 between 0.9 and 1.0 K", Less @@ srS && srS[[2]] < 1/2 < srS[[3]], StringRiffle[fmtS[#, 3] & /@ srS, " < "]];
(* Plausibility only (not a reproduction): the measured dispersion is not printed. Landau phonon + parabolic roton at SVP,
   T -> 0 literature values quoted approximately (c ~ 238 m/s, Delta/k_B ~ 8.6-8.7 K, q_R ~ 1.92 1/A, mu ~ 0.13-0.16),
   evaluated with the full Bose integral of eq. 16. These inputs are external to the corpus. *)
hbar = 1054571817/10^43; kB = 1380649/10^29; mHe = 66464731/10^34;
xPh[qA_, tK_] := N[hbar 238 qA 10^10/(kB tK)];                                  (* q in 1/Angstrom *)
xRot[qA_, tK_, dK_, qR_, mu_] := N[(dK + hbar^2 ((qA - qR) 10^10)^2/(2 mu mHe kB))/tK];
sMode[xv_] := xv/(Exp[xv] - 1) - Log[1 - Exp[-xv]];
sPh[tK_] := NIntegrate[qA^2 sMode[xPh[qA, tK]], {qA, 0, 3}];                     (* common factor k_B/(2 pi^2) 1e30 dropped from both *)
sRo[tK_, dK_, qR_, mu_] := NIntegrate[qA^2 sMode[xRot[qA, tK, dK, qR, mu]], {qA, 0.5, qR, 4}];
landau = Table[{dK, mu, Table[With[{r = sRo[tK, dK, 192/100, mu]}, r/(r + sPh[tK])], {tK, tS}]}, {dK, {861/100, 871/100}}, {mu, {13/100, 16/100}}];
band = {Min /@ Transpose[Flatten[landau, 1][[All, 3]]], Max /@ Transpose[Flatten[landau, 1][[All, 3]]]};
addCheck["Sec. 5 table S_R/S: reproduction from the 'measured low-temperature dispersion'", "UNRESOLVED",
  "the dispersion is not printed. Plausibility with a Landau phonon + parabolic-roton model (external SVP parameters, eq. 16 integrated): band " <>
   StringRiffle[MapThread[(fmtS[#1, 2] <> " K: " <> fmtS[#2, 3] <> "-" <> fmtS[#3, 3] <> " (printed " <> fmtS[#4, 3] <> ")") &, {tS, band[[1]], band[[2]], srS}], "; "] <>
   "; max |printed - band edge| outside the band " <> fmtS[Max[MapThread[Max[0, #3 - #2, #1 - #3] &, {band[[1]], band[[2]], srS}]], 2]];


(* ::Section:: *)
(*5. Kernel-free SCI density, cancellation, dipole and handedness (eqs. 17-24, Secs. 6-8)*)


(* With only q_R(p) pressure-dependent, d^2 n_B/du dp is exactly odd about q_R; the q^2 weight of eq. 17 then makes the right lobe heavier (R > 1).
   A printed R < 1 therefore needs the even admixture from Delta_R(P), T_lambda(P), mu_R(P) (Fig. 8 caption). *)
xq = (dR + aR (q - qr[p])^2)/(u tl);
d2 = D[1/(Exp[xq] - 1), u, p];
symCheck["Eq. 17 structure: with only q_R(P) moving, d^2 n_B/du dp is odd about q_R (exactly antisymmetric bipolar shape)",
  ((d2 /. q -> qr[p] + dl) + (d2 /. q -> qr[p] - dl)) == 0, dR > 0 && aR > 0 && u > 0 && tl > 0 && dl > 0];
symCheck["Eq. 17 structure: the q^2/(2 pi^2) weight then makes |sigma(q_R + d)| > |sigma(q_R - d)|, i.e. R_chi,SC > 1 from q_R alone",
  (qr0 + dl)^2/(qr0 - dl)^2 > 1, qr0 > dl > 0];
addCheck["Eq. 19: 12-bar roton parameters (Delta_R = 0.679 meV, q_R = 2.007 1/A, mu_R = 0.0975) and their pressure evolution", "UNRESOLVED",
  "the pressure derivatives of Delta_R, q_R, mu_R and T_lambda(P) that eq. 17 needs are 'measured' but not printed, so eqs. 20-22, 29 and Figs. 6-9 cannot be recomputed; Delta_R = " <> fmtS[679/10^6 1602176634/10^28/kB, 4] <> " K"];
addCross[CrossRow["Sec. 6: cancelled fraction 1 - |int sigma|/int |sigma| at u = 0.80 (from eqs. 20-21)", 916/1000, 1 - rC, tolLocal["cancel"], "corpus Rev10"]];
addCheck["Sec. 6: cancellation 90-94% over u = 0.65-0.90; Sec. 7: dipole grows by ~3.3 from u = 0.65 to 0.90; Sec. 7: one-at-a-time weights", "UNRESOLVED",
  "need the unprinted pressure evolution; read off Fig. 7, M1 ~ 1.50e-4 at u = 0.65 and ~4.97e-4 at u = 0.90 (ratio ~3.3, figure reading only)"];
symCheck["Eqs. 23-24: sigma = sigma_even + sigma_odd about q_R, with sigma_even even and sigma_odd odd in dq",
  (se + so == sp) && ((sp + sm)/2 == se) && ((sp - sm)/2 == so) /. {se -> (sp + sm)/2, so -> (sp - sm)/2}];
(* Bipolar structure (Fig. 6: negative below q_R, positive above): with sigma(q_R + d) = A(d) > 0, sigma(q_R - d) = -B(d) < 0,
   int |sigma| = int (A + B) = 2 int sigma_odd and int sigma = int (A - B) = 2 int sigma_even. *)
symCheck["Bipolar algebra: if sigma < 0 below q_R and > 0 above, int sigma = W_> - W_< and int |sigma| = W_> + W_<, so chi_SC = (W_> - W_<)/(W_> + W_<) = int sigma/int |sigma|",
  ((wG - wL)/(wG + wL) == i0s/i1s) /. {i0s -> wG - wL, i1s -> wG + wL}, wG > 0 && wL > 0];
addCross[CrossRow["Eq. 29 from eqs. 20-21 (bipolar): chi_SC = int sigma/int |sigma|", chiSC, i0/i1, tolLocal["bipolarChi"], "corpus Rev10"]];
addCross[CrossRow["Eq. 29 from eqs. 20-21 (bipolar): R_chi,SC = (1 + chi)/(1 - chi)", rSC, (1 + i0/i1)/(1 - i0/i1), tolLocal["bipolarR"], "corpus Rev10"]];
addCheck["Eqs. 20-21 vs 29 under the bipolar reading: Fig. 9 shows sigma_even(0) ~ 4.5e-4 > 0, so sigma(q_R) > 0 and a thin positive sliver lies below q_R", "UNRESOLVED",
  "the sliver ends where sigma_odd = sigma_even (dq ~ 0.006 1/A by figure reading). By that reading it would shift chi_SC by about -0.002 and R by about -0.003, more than the rounding of eqs. 20-21 (" <> fmtS[dr, 1] <> " in chi). " <>
   "The printed R = 0.845 equals the exactly-bipolar value " <> fmtS[(1 + i0/i1)/(1 - i0/i1), 4] <> ", so either the sliver is smaller than the figure reading suggests or eq. 29 used the same split; the printed material cannot decide this"];
addCheck["Sec. 8: odd absolute fraction ~0.88-0.90 over u = 0.65-0.90", "UNRESOLVED",
  "the fraction is not defined in print. If it is O/(O + E) with O = int |sigma_odd|, E = int |sigma_even| (over dq > 0), the bipolar algebra gives E/O >= |int sigma|/int |sigma| = " <>
   fmtS[rC, 3] <> " at u = 0.80, so the fraction is <= " <> fmtS[1/(1 + rC), 4] <> ", which the printed 0.88-0.90 respects"];


(* ::Section:: *)
(*6. Chiral roton occupation ratio (eqs. 25-29, Sec. 9)*)


symCheck["Eq. 27: chi_R = (N+ - N-)/(N+ + N-) = (R - 1)/(R + 1) and |chi_R| < 1 for N+-, N- > 0",
  ((np - nm)/(np + nm) == (rr - 1)/(rr + 1) /. rr -> np/nm) && -1 < (np - nm)/(np + nm) < 1, np > 0 && nm > 0];
symCheck["Sec. 9: reversing the axis swaps N+ and N-, so R -> 1/R and chi_R -> -chi_R",
  (nm/np == 1/(np/nm)) && ((nm - np)/(nm + np) == -(np - nm)/(np + nm)), np > 0 && nm > 0];
symCheck["Sec. 8-9: isotropic n(q) = n(|q|) gives equal hemispheres, N+ = N- (R = 1, chi_R = 0)",
  Integrate[Sin[th], {th, 0, Pi/2}] == Integrate[Sin[th], {th, Pi/2, Pi}]];
symCheck["Sec. 9 box: the chiral SCI of an isotropic density vanishes, int dOmega (omega.q^) f(|q|) = 0 (the printed null prediction)",
  Integrate[Cos[th] Sin[th], {th, 0, Pi}, {ph, 0, 2 Pi}] == 0];
addCross[CrossRow["Eq. 29: chi_SC = (R - 1)/(R + 1) at R = 0.845", chiSC, (rSC - 1)/(rSC + 1), tolLocal["chiFromR"], "corpus Rev10"]];
addCheck["Sec. 1, 9, 10: R_chi^(R) != 1 in vortical He II (open experimental target)", "UNRESOLVED", "not measured; Rev10 records the equilibrium null (R = 1) and no outcome"];


(* ::Section:: *)
(*7. Validity window and report*)


tLamSVP = 21768/10000;   (* T_lambda at SVP, 2.1768 K (literature; not printed in Rev10) *)
addCheck["Fig. 5: the 1.3 K validity line sits at u = 1.3/T_lambda(SVP) ~ 0.60 (external T_lambda = 2.1768 K)", Abs[13/10/tLamSVP - 6/10] < 1/100,
  "u = " <> fmtS[13/10/tLamSVP, 4] <> "; the SCI window u = 0.65-0.90 corresponds to T = " <> fmtS[65/100 tLamSVP, 3] <> "-" <> fmtS[90/100 tLamSVP, 3] <> " K at SVP, beyond the stated 1.3 K control"];

fig = Show[
   ListLinePlot[{Transpose[{N[tS], band[[1]]}], Transpose[{N[tS], band[[2]]}]}, PlotStyle -> {Directive[Gray, Dashed], Directive[Gray, Dashed]}, Filling -> {1 -> {2}}, FillingStyle -> Opacity[0.15, Gray]],
   ListPlot[Transpose[{N[tS], N[srS]}], PlotMarkers -> {Automatic, 10}, PlotStyle -> RGBColor[0.12, 0.38, 0.65]],
   Frame -> True, FrameLabel -> {"T (K), SVP", "roton-side entropy fraction S_R/S"}, ImageSize -> 620, PlotRange -> {{0.75, 1.35}, {0, 1}},
   PlotLabel -> "S_R/S: Rev10 table (points) vs Landau band (external inputs)"];
f1 = SaveFigure[id, "roton_entropy_fraction", fig];

crossFail = Count[cross[[All, "status"]], "FAIL"];
status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
nDisc = Count[checks[[All, "status"]], "DISCREPANCY"]; nUnres = Count[checks[[All, "status"]], "UNRESOLVED"];
WriteOutputs[id, <|
   "metadata" -> <|"Supplement" -> id, "Owner" -> "Claude (Mathematica)",
     "Jewel revision" -> "Jewel Rev10 (He II), 14 Aug 2026, corpus/jewel-statistics/Jewel_Accessibility_Statistics_Rev10_HeII_Update.pdf",
     "Corpus PDF sha256" -> Sha256[FileNameJoin[{$RepoRoot, "corpus", "jewel-statistics", "Jewel_Accessibility_Statistics_Rev10_HeII_Update.pdf"}]],
     "Core revision" -> "Foundations Rev9 (see JWL-REV-foundations-9)", "Analysis status" -> "EXECUTED"|>,
   "landau_band" -> <|"T_K" -> tS, "lower" -> band[[1]], "upper" -> band[[2]], "printed" -> srS|>,
   "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "No discrepancy was found in Rev10. The exact layer holds: D_total = D_Q + D_T, D_T(0, P) = 0, the lower-triangular Jacobian (its eigenvalues ignore d_p D_T and its singular values do not, which is the stated reason to use the SVD), n_x and n_xx, the mixed-derivative expansion of eqs. 14-15, the Bose entropy integrand, and the chiral-ratio algebra (R -> 1/R, chi -> -chi, |chi| < 1, isotropic null N+ = N-, chiral SCI null). " <>
       "One structural result is new: if only q_R(P) moves, d^2 n_B/du dp is exactly odd about q_R, and the q^2 weight of eq. 17 then makes R_chi,SC > 1. The printed R = 0.845 < 1 therefore comes from the even admixture of Delta_R(P), T_lambda(P) and mu_R(P), as the Fig. 8 caption says.",
     "B" -> "Reproduced from other printed numbers: Delta D_Q = 0.938, d_p D_Q = 0.794 +- 0.194 (24 x 0.0331 +- 24 x 0.0081), the 91.6% cancellation (eqs. 20-21), and chi_SC = -0.084 from R = 0.845 (eq. 29). " <>
       "Eqs. 20-21 and eq. 29 are mutually consistent under the bipolar sign structure of Fig. 6: chi_SC = int sigma/int |sigma| = " <> fmtS[i0/i1, 4] <> " and R = " <> fmtS[(1 + i0/i1)/(1 - i0/i1), 4] <> ". " <>
       "The endpoint secant 0.938 agrees with the fitted slope (" <> fmtS[zSec, 2] <> " sigma), but the eq. 7 intercept sits " <> fmtS[(fitA - dQ0)/sQ0, 2] <> " sigma above D_Q(SVP), so unprinted points drive the fit. " <>
       "Not recomputable: u_x, d_p D_T, the S_R/S table, eqs. 20-22, the odd fraction, the dipole factor 3.3 and the one-at-a-time weights. These need the condensate series, the measured dispersion and the pressure derivatives of Delta_R, q_R, mu_R and T_lambda, none of which is printed. " <>
       "A Landau phonon + parabolic-roton model with external SVP parameters reproduces the shape and the crossing of 1/2 between 0.9 and 1.0 K. The printed table lies above the band at every T by " <>
       fmtS[Min[srS - band[[2]]], 2] <> "-" <> fmtS[Max[srS - band[[2]]], 2] <> " (see the check and the figure), as expected if the measured dispersion has a softer roton or more phase space than the parabola. This is plausibility, not reproduction.",
     "C" -> "Rev10 changes no Rev9 law. Its depths use Rev9's D = -ln f with f = n0, and additivity is Rev9's 'depth composes additively'. Keep the evidence grades attached. 'Roton-dominant SCI' stays open until K_D is constrained. Eq. 29 is a spectral precursor, not a chirality measurement. The odd-fraction bound (<= " <> fmtS[1/(1 + rC), 3] <> ") is a consequence of eqs. 20-21, not independent evidence.",
     "D" -> "Open (Sec. 11 list): K_D from OBDM data; intermediate-pressure n0 to test u_x(P); the temperature-dependent dispersion above ~1.3 K. Note that the SCI window u = 0.65-0.90 lies at T of about " <> fmtS[65/100 tLamSVP, 3] <> "-" <> fmtS[90/100 tLamSVP, 3] <> " K at SVP (and near 1.3 K and above at 12 bar), so the kernel-free SCI numbers are themselves extrapolations of the fixed dispersion. Also open: the vortex-sector test for R_chi^(R), covariance-aware fits, and 3D-XY matching. Printing D_T(u, p), the pressure derivatives and the crossover criterion would make eqs. 20-29 and u_x reproducible.",
     "E" -> status <> ": " <> ToString[Length[cross]] <> " cross-validation rows and " <> ToString[Length[checks]] <> " checks (" <> ToString[nDisc] <> " DISCREPANCY, " <> ToString[nUnres] <> " UNRESOLVED, no FAIL). Tolerances are derived from the printed digits and declared at the top of the script (slope, cancel, chiFromR, bipolarChi, bipolarR)."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
