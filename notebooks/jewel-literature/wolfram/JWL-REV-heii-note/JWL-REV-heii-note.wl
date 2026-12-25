(* ::Package:: *)

(* ::Title:: *)
(*JWL-REV-heii-note - He II accessibility-response working note (14 Aug 2026): critical endpoint, GPS response, Taylor inversion, running exponent and the internal consistency of the printed numbers*)


(* ::Text:: *)
(*Source: Superfluid He II and Condensate Accessibility-Response Diagnostics, working note of 14 August 2026 (29 pp.), corpus/jewel-statistics/Jewel_HeII_Accessibility_Response_Working_Note_Aug2026.pdf, sections 1-13. The note has no numbered equations, so equations are cited by section. It is the provenance note for Jewel Rev10 (He II), not a canonical revision.*)
(*Question: which of the note's relations are exact, which printed numbers follow from other printed numbers, and which need the paired QMC or 24-bar data that the note does not print?*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "JWL-REV-heii-note";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
cross = {}; addCross[row_] := AppendTo[cross, row];
tol = $Tolerances; $MaxExtraPrecision = 200;
srcPDF = FileNameJoin[{$RepoRoot, "corpus", "jewel-statistics", "Jewel_HeII_Accessibility_Response_Working_Note_Aug2026.pdf"}];

(* Printed inputs, exact. The section of the note is given for each. *)
beta = 3486/10000; nu = 6717/10000; sBeta = 1/10000; sNu = 1/10000;            (* Sec. 2 *)
qM = 1103/1000;                                                                 (* Sec. 3 *)
tL = {1/2, 6/10, 8/10, 1, 13/10}; fPh = {804, 337, 47, 15, 8}/1000; fRo = {196, 663, 953, 985, 992}/1000;   (* Sec. 3 table *)
f0Range = {70/1000, 76/1000}; ratR = 15/100; nuRPrinted = {47/100, 51/100};    (* Sec. 4 *)
aicG = -5575/100; aiccG = -5475/100; aicF = -6280/100; aiccF = -5880/100; nPts = 6;   (* Sec. 6 table *)
aHat6 = 227/100; aHat1 = 226/100; aHat12 = 23/10;                               (* Secs. 6, 1, 12.1 *)
gam24 = 13; sGam24 = 2; tl24 = 186/100; t24 = {1, 13/10, 15/10, 175/100}; a24 = {705, 719, 716, 679}/100;   (* Sec. 7 *)
n024 = 280/10000; sn024 = 20/10000;                                             (* Sec. 7: 2.80 +- 0.20 % *)
t9 = {14/10, 165/100, 2}; tau9 = {35685, 24201, 8122}/100000;                  (* Sec. 9 table *)
r9 = {1073, 1138, 1325}/1000; lo9 = {1044, 1104, 1260}/1000; hi9 = {1103, 1174, 1396}/1000;
n0SVP = 715/10000; sn0SVP = 6/10000; wMeanPrinted = 112/100;                   (* Sec. 9 *)
aTay = {18053, 21467, 21236, 21224}/10000; aTayExact = 21222/10000;             (* Sec. 10 table *)
a0 = 251/100; a1 = -130/100; n0Run = 7096/100000;                              (* Sec. 11 *)
t11 = {1/4, 1/2, 1, 14/10, 165/100, 2}; tau11 = {8852, 7703, 5406, 3569, 2420, 812}/10000; aT11 = {137, 152, 181, 205, 220, 240}/100;
tauP = 209/1000; tP = 1723/1000; aP = 224/100; sAP = 43/100; rho01 = -68/100;
a1CI68 = {-275/100, 110/100}; a1CI95 = {-384/100, 443/100}; a1MC = -145/100; pA1Neg = 845/1000;
pData = {779, 696, 873}/1000; pGPS = {942, 930, 957}/1000; pOrder = 966/1000;   (* Sec. 1 table, 1.65 -> 2.00 K *)
(* Rev10 Sec. 1 table (the depths the He II update built from the same sources; JWL-REV-heii-10) *)
dQ0 = 2638/1000; sQ0 = 8/1000; dQ24 = 3576/1000; sQ24 = 71/1000;

(* Local tolerances, declared before any comparison and justified by the printed digits (1% slack, as in Common.wl).
   rounded2 / rounded1 - a target printed to 2 / 1 decimals.
   n0SVP, n0P24 - n0 = exp(-D_Q) with D_Q printed to 3 decimals (|d n0| <= n0 0.0005) against a target printed to 4 decimals (fraction).
   sn0SVP, sn024 - sigma_n0 = n0 sigma_D with n0 carrying the same 0.0005 relative error, against the printed 4-decimal sigma.
   linear[t] - a0 + a1 t with a0, a1 printed to 2 decimals (0.005 (1 + t)) against a table value printed to 2 decimals.
   pivot - the same at tau_p printed to 3 decimals (|a1| 0.0005 more).
   figure / figureLog - values read off a printed figure (Figs. 14, 17): 2 units on a +-60 axis; 0.15 in log10 on a 9-decade axis. *)
tolLocal = <|"rounded2" -> {"abs", 101/100 5/1000}, "rounded1" -> {"abs", 101/100 5/100},
   "n0SVP" -> {"abs", 101/100 (715/10000 5/10000 + 5/100000)}, "n0P24" -> {"abs", 101/100 (28/1000 5/10000 + 5/100000)},
   "sn0SVP" -> {"abs", 101/100 (715/10000 5/10000 + 5/100000)}, "sn024" -> {"abs", 101/100 (28/1000 5/10000 + 5/100000)},
   "pivot" -> {"abs", 101/100 (5/1000 (1 + tauP) + 130/100 5/10000 + 5/1000)},
   "figure" -> {"abs", 2}, "figureLog" -> {"abs", 15/100}|>;
tolLinear[t_] := {"abs", 101/100 (5/1000 (1 + t) + 5/1000)};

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
ClearAll[tt, tv, tl, xx, xf, aa, as, bc, bs, bb, nn, rr, ac, sf, dc, ds, nf, kk];


(* ::Section:: *)
(*1. The 3D-XY endpoint and its exponent arithmetic (Secs. 2, 8, 9)*)


pCrit = 2 beta/nu;
addCross[CrossRow["Sec. 2: p_crit = 2 beta/nu", 103796/100000, pCrit, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Secs. 1, 2, 12.1: p_crit ~ 1.038", 1038/1000, pCrit, tol["rounded3"], "corpus note"]];
addCross[CrossRow["Sec. 9: 2 beta - nu", 255/10000, 2 beta - nu, tol["exact"], "corpus note"]];
addCross[CrossRow["Sec. 9: 1/(2 beta - nu) ~ 39.2", 392/10, 1/(2 beta - nu), tolLocal["rounded1"], "corpus note"]];
addCross[CrossRow["Sec. 8: nu - 1", -3283/10000, nu - 1, tol["exact"], "corpus note"]];
addCross[CrossRow["Sec. 8: 2 beta - 1", -3028/10000, 2 beta - 1, tol["exact"], "corpus note"]];
sigP = Sqrt[(2/nu sBeta)^2 + (2 beta/nu^2 sNu)^2];
addCheck["Sec. 2: the exponent uncertainties (beta = 0.3486(1), nu = 0.6717(1), independent) leave p_crit = 1.038 significant to three decimals",
  sigP < 5/10000, "p_crit = " <> fmtS[pCrit, 7] <> " +- " <> fmtS[sigP, 2] <> "; the fifth printed decimal (1.03796) is below the exponent uncertainty"];
symCheck["Sec. 2: n0 ~ B_c tau^(2 beta) and rho_s ~ B_s tau^nu give p_eff = d ln A_c/d ln A_s = 2 beta/nu exactly, for any amplitudes",
  D[Log[bc tt^(2 bb)], tt]/D[Log[bs tt^nn], tt] == 2 bb/nn, tt > 0 && bc > 0 && bs > 0 && nn > 0 && bb > 0];
symCheck["Sec. 8: nu - 1 < 2 beta - 1 (the negative term of a_eff diverges faster) is the same statement as 2 beta > nu, i.e. p_crit > 1",
  ((nu - 1 < 2 beta - 1) == (2 beta > nu)) && pCrit > 1];


(* ::Section:: *)
(*2. The T_lambda implied by the printed tau columns (Secs. 9, 11)*)


(* T_lambda (SVP) is not printed. Each printed tau = 1 - T/T_lambda, rounded to d decimals, confines T_lambda to an interval. *)
tauRows = Join[Transpose[{t9, tau9, ConstantArray[5, 3]}], Transpose[{t11, tau11, ConstantArray[4, 6]}]];
tlIv = ({#1/(1 - #2 + 10^-#3/2), #1/(1 - #2 - 10^-#3/2)} & @@@ tauRows);
tlLo = Max[tlIv[[All, 1]]]; tlHi = Min[tlIv[[All, 2]]]; tlC = (tlLo + tlHi)/2;
addCheck["Secs. 9, 11: a single T_lambda reproduces all nine printed tau = 1 - T/T_lambda (T_lambda itself is not printed)", tlLo <= tlHi,
  "feasible T_lambda = [" <> fmtS[tlLo, 7] <> ", " <> fmtS[tlHi, 7] <> "] K, set by the 5-decimal Sec. 9 column; the SVP literature value 2.1768 K (external) lies inside: " <>
   ToString[tlLo <= 21768/10000 <= tlHi]];
tPIv = {tlLo (1 - (tauP + 5/10000)), tlHi (1 - (tauP - 5/10000))};
addCheck["Sec. 11: tau_p ~ 0.209 and T_p ~ 1.723 K are compatible through T_lambda (T_p = T_lambda (1 - tau_p))",
  tPIv[[1]] <= 17235/10000 && 17225/10000 <= tPIv[[2]],
  "tau_p in [0.2085, 0.2095] gives T_p in [" <> fmtS[tPIv[[1]], 6] <> ", " <> fmtS[tPIv[[2]], 6] <> "] K; T_p printed 1.723 needs tau_p <= " <>
   fmtS[1 - 17225/10000/tlHi, 5] <> ", so both rounded values hold only if tau_p lies in [0.2085, " <> fmtS[1 - 17225/10000/tlHi, 5] <> "] (rounded half-up to 0.209)"];


(* ::Section:: *)
(*3. GPS, the economical deformation and the roton counting coefficient (Secs. 1, 4, 6)*)


symCheck["Sec. 1: p_eff = d ln A_c/d ln A_s = dD_c/dD_s (D = -ln A)",
  D[-Log[ac[tv]], tv]/D[-Log[sf[tv]], tv] == D[Log[ac[tv]], tv]/D[Log[sf[tv]], tv]];
symCheck["Sec. 1: if D_c and D_s depend on T only through one shared coordinate n(T), p_eff = J_c/J_s with J = dD/dn",
  D[dc[nf[tv]], tv]/D[ds[nf[tv]], tv] == dc'[nf[tv]]/ds'[nf[tv]], nf'[tv] != 0];
symCheck["Sec. 4: GPS at fixed T (A_c = 1 - t x, A_s = 1 - x): (dD_c/dx)/(dD_s/dx) = t (1 - x)/(1 - t x)",
  D[-Log[1 - tt xx], xx]/D[-Log[1 - xx], xx] == tt (1 - xx)/(1 - tt xx), 0 < tt < 1 && 0 < xx < 1];
symCheck["Sec. 4: along the trajectory x(T), t = T/T_lambda: p_eff^GPS = [(1 - x)/(1 - t x)] [t + x/(T_lambda x')]",
  D[-Log[1 - tv/tl xf[tv]], tv]/D[-Log[1 - xf[tv]], tv] == (1 - xf[tv])/(1 - tv/tl xf[tv]) (tv/tl + xf[tv]/(tl xf'[tv])),
  tl > 0 && tv > 0 && xf'[tv] != 0];
acDef[t_, s_, a_] := 1 - t^a (1 - s);
symCheck["Sec. 6: the deformation A_c = 1 - t^a (1 - A_s) is GPS at a = 1 and A_c = A_s (p_eff = 1) at a = 0",
  acDef[tt, 1 - xx, 1] == 1 - tt xx && acDef[tt, as, 0] == as];
symCheck["Sec. 6: for 0 < t < 1, a > 1 gives less condensate depletion than GPS: t^a (1 - A_s) < t (1 - A_s), i.e. t^(a-1) = e^((a-1) ln t) < 1",
  (aa - 1) Log[tt] < 0, 0 < tt < 1 && aa > 1];
(* Sec. 4 derivation: one thermal roton removes nu_R from the condensate, 1 - n0/n0(0) = (nu_R/f0)(n_R/n); Landau rho_n^(R) = p_R^2 n_R/(3 k_B T); rho = m n *)
nuRsol = nuR /. First@Solve[(nuR/f0v) (nR/nd) == (tv/tl) (pR^2 nR/(3 kB tv))/(m nd), nuR];
symCheck["Sec. 4: matching GPS gives nu_R = f0 p_R^2/(3 m k_B T_lambda), independent of T", nuRsol == f0v pR^2/(3 m kB tl) && D[nuRsol, tv] == 0];
MapThread[addCross[CrossRow["Sec. 4: nu_R = f0/0.15 at f0 = " <> fmtS[#1, 2], #2, #1/ratR, tolLocal["rounded2"], "corpus note"]] &, {f0Range, nuRPrinted}];
(* External plausibility of 3 m k_B T_lambda/p_R^2 ~ 0.15 (q_R at SVP, low T, quoted approximately; not in the note) *)
hbarSI = 1054571817/10^43; kBSI = 1380649/10^29; mHe = 66464731/10^34;
ratExt = Table[3 mHe kBSI tlC/(hbarSI q 10^10)^2, {q, {191/100, 193/100}}];
addCheck["Sec. 4: 3 m k_B T_lambda/p_R^2 ~ 0.15 is consistent with external SVP roton wavevectors q_R = 1.91-1.93 1/A (T_lambda from Sec. 2 of this script)",
  AllTrue[ratExt, Abs[# - 15/100] < 1/100 &],
  "ratio = " <> fmtS[Min[ratExt], 4] <> "-" <> fmtS[Max[ratExt], 4] <> "; with it nu_R = " <> fmtS[f0Range[[1]]/Max[ratExt], 3] <> "-" <> fmtS[f0Range[[2]]/Min[ratExt], 3] <>
   " instead of 0.47-0.51 (the note rounds the ratio up)"];


(* ::Section:: *)
(*4. Phonon-roton split of the Landau normal density (Sec. 3)*)


addCheck["Sec. 3 table: every row sums to 1", Union[fPh + fRo] === {1}, ToString[N[fPh + fRo]]];
(* Dilute Landau asymptotics: rho_n^(ph) ~ T^4 (linear phonons), rho_n^(R) ~ T^(-1/2) e^(-Delta/T) (eq. of Sec. 4),
   so ln(R/P) = c - (9/2) ln T - Delta/T. Adjacent rows then each determine Delta. *)
lg = Log[fRo/fPh]; elg = (5/10000)/(fPh fRo);
dPair = Table[(lg[[i + 1]] - lg[[i]] + 9/2 Log[tL[[i + 1]]/tL[[i]]])/(1/tL[[i]] - 1/tL[[i + 1]]), {i, 4}];
eDPair = Table[(elg[[i]] + elg[[i + 1]])/(1/tL[[i]] - 1/tL[[i + 1]]), {i, 4}];
ivD = Transpose[{dPair - eDPair, dPair + eDPair}][[1 ;; 3]];
addCheck["Sec. 3 table vs dilute Landau asymptotics: the pairs 0.5-0.6, 0.6-0.8 and 0.8-1.0 K imply one roton gap, inside the SVP range 8.6-8.75 K (external)",
  Max[ivD[[All, 1]]] <= Min[ivD[[All, 2]]] && Max[ivD[[All, 1]]] <= 875/100 && Min[ivD[[All, 2]]] >= 86/10,
  "Delta/k_B = " <> StringRiffle[MapThread[fmtS[#1, 4] <> " +- " <> fmtS[#2, 2] &, {dPair[[1 ;; 3]], eDPair[[1 ;; 3]]}], ", "] <>
   " K (errors from the 3-decimal rounding); the 1.0-1.3 K pair gives " <> fmtS[dPair[[4]], 3] <> " +- " <> fmtS[eDPair[[4]], 2] <>
   " K, where the dilute forms (and the 1-figure 0.008) no longer hold"];
cL = lg[[1]] + 9/2 Log[tL[[1]]] + dPair[[1]]/tL[[1]];
tX = tq /. FindRoot[cL - 9/2 Log[tq] - dPair[[1]]/tq == 0, {tq, 56/100}, WorkingPrecision -> 30];
addCross[CrossRow["Sec. 3: 50/50 crossover temperature (Landau-asymptotic interpolation of the 0.5 and 0.6 K rows)", 56/100, tX, tolLocal["rounded2"], "corpus note"]];
(* Absolute plausibility only: linear phonons (c = 238.3 m/s) and a parabolic roton (q_R = 1.92 1/A, Delta = 8.62-8.71 K, mu_R = 0.13-0.16 m_He),
   SVP literature values quoted approximately; the note used the measured Godfrin et al. dispersion, which it does not print. *)
ratioRP[tK_, dK_, mu_] := Module[{kT = kBSI tK, pR = hbarSI 192/100 10^10, c = 2383/10},
   (2 pR^4 Sqrt[mu mHe] Exp[-dK/tK]/(3 (2 Pi)^(3/2) Sqrt[kT])) / (2 Pi^2 kT^4/(45 c^5))];
bandRo = Table[N[ratioRP[tK, dK, mu]/(1 + ratioRP[tK, dK, mu])], {tK, tL}, {dK, {862/100, 871/100}}, {mu, {13/100, 16/100}}];
bandRo = {Min /@ Flatten /@ bandRo, Max /@ Flatten /@ bandRo};
addCheck["Sec. 3 table: reproduction from the measured Landau dispersion (Godfrin et al.)", "UNRESOLVED",
  "the dispersion is not printed. Plausibility, dilute linear-phonon + parabolic-roton model with external SVP parameters, roton-side fraction: " <>
   StringRiffle[MapThread[(fmtS[#1, 2] <> " K: " <> fmtS[#2, 3] <> "-" <> fmtS[#3, 3] <> " (printed " <> fmtS[#4, 3] <> ")") &, {tL, bandRo[[1]], bandRo[[2]], fRo}], "; "] <>
   ". The temperature dependence fixes the gap (check above); the overall phonon/roton weight depends on the dispersion the note used"];


(* ::Section:: *)
(*5. One-body density matrix bookkeeping and the smooth-null SVD test (Sec. 5)*)


symCheck["Sec. 5: C(s,T) = [n~ - n0]/[1 - n0] inverts n~ = n0 + (1 - n0) C", (n0v + (1 - n0v) cc /. cc -> (nt - n0v)/(1 - n0v)) == nt, n0v != 1];
kin = Integrate[kk^2 (n0v DiracDelta[kk] + (1 - n0v) PDF[NormalDistribution[0, sg], kk]), {kk, -Infinity, Infinity}, Assumptions -> sg > 0];
symCheck["Sec. 5: a k = 0 condensate carries no k^2 weight, so <k^2> = (1 - n0) <k^2>_* (1D Gaussian n*(k) as illustration)", kin == (1 - n0v) sg^2, sg > 0];
(* Smooth null: a smooth one-parameter family sampled at a few temperatures is numerically low rank whatever its physics. *)
sGrid = Range[0, 10, 1/5]; tSnap = Range[1, 2, 1/5];
cMat = N[Table[Exp[-s/(1/2 + tq)], {tq, tSnap}, {s, sGrid}]];
svs = SingularValueList[cMat]; frac2 = Total[svs[[1 ;; 2]]^2]/Total[svs^2];
addCheck["Sec. 5 / Fig. 7: smooth null - C(s) = exp(-s/xi(T)) sampled at six temperatures already puts > 98% of its weight in two SVD modes",
  frac2 > 98/100, "two-mode fraction " <> fmtS[frac2, 8] <> " with no helium physics, so the early '98% in two modes' could not by itself be evidence (the note's demotion stands)"];


(* ::Section:: *)
(*6. Model selection, the 24-bar strike and the Rev10 depths (Secs. 6, 7)*)


aicc[aic_, k_, n_] := aic + 2 k (k + 1)/(n - k - 1);
addCross[CrossRow["Sec. 6: AICc (GPS, k = 1: n0(0) nuisance)", aiccG, aicc[aicG, 1, nPts], tol["exact"], "corpus note"]];
addCross[CrossRow["Sec. 6: AICc (free a, k = 2)", aiccF, aicc[aicF, 2, nPts], tol["exact"], "corpus note"]];
kG = Select[Range[0, 3], aicc[aicG, #, nPts] == aiccG &]; kF = Select[Range[0, 3], aicc[aicF, #, nPts] == aiccF &];
dAICc = aiccG - aiccF; lrt = (aicG - aicF) + 2 (2 - 1);
addCheck["Sec. 6: the printed AICc fix the parameter counts uniquely (GPS k = 1, free a k = 2), and Delta AICc ~ 4",
  kG == {1} && kF == {2} && Abs[dAICc - 4] <= 1/10,
  "k = " <> ToString[kG] <> ", " <> ToString[kF] <> "; Delta AICc = " <> fmtS[dAICc, 3] <> ", Delta AIC = " <> fmtS[aicG - aicF, 3] <>
   "; implied likelihood-ratio statistic 2 Delta lnL = " <> fmtS[lrt, 3] <> " (chi^2_1 tail " <> fmtS[1 - CDF[ChiSquareDistribution[1], N[lrt, 20]], 2] <>
   ", asymptotic, not reliable at N = 6)"];
addCheck["Secs. 1, 6, 12.1: the six-point a_MLE printed as ~2.26 (Sec. 1), 2.27 (Sec. 6) and ~2.3 (Sec. 12.1)", "UNRESOLVED",
  "2.26 and 2.27 are both roundings of one value only if a_MLE = 2.265 (the shared rounding boundary); otherwise one is a typo. The MLE needs the six paired QMC points, which are not printed"];
symCheck["Sec. 7: 1 - t^gamma = 1 - t^a x  <=>  a = gamma - ln x/ln t (substitution check)", (tt^(gg - Log[xx]/Log[tt]) xx) == tt^gg, 0 < tt < 1 && xx > 0];
symCheck["Sec. 7: da/dgamma = 1, so gamma = 13 +- 2 is a common +-2 systematic on every a(T)", D[gg - Log[xx]/Log[tt], gg] == 1];
x24 = MapThread[(#1/tl24)^(gam24 - #2) &, {t24, a24}];
addCheck["Sec. 7: the four a(T) imply reference rho_n/rho values x(T) = t^(gamma - a) at 24 bar that lie in (0, 1) and rise with T",
  Less @@ x24 && 0 < First[x24] && Last[x24] < 1,
  "x = " <> StringRiffle[MapThread[fmtS[#1, 3] <> " K: " <> fmtS[#2, 3] &, {t24, x24}], ", "] <> " (Brooks-Donnelly values the note took; t = T/1.86 K)"];
addCheck["Sec. 7: raw 24-bar MLE a ~ 8, the 29% narrowing change and the per-condensate 2.83x", "UNRESOLVED",
  "need the Diallo et al. points, their n0-alpha2 fit covariance and the SVP width series, none printed (Sec. 13 tests 4-5)"];
addCross[CrossRow["Sec. 9: n0(0) at SVP from Rev10 D_Q(SVP) = 2.638 (n0 = e^-D)", n0SVP, Exp[-dQ0], tolLocal["n0SVP"], "corpus note vs Rev10"]];
addCross[CrossRow["Sec. 9: its uncertainty n0 sigma_D (sigma_D = 0.008)", sn0SVP, Exp[-dQ0] sQ0, tolLocal["sn0SVP"], "corpus note vs Rev10"]];
addCross[CrossRow["Sec. 7: n0(0) at 24 bar from Rev10 D_Q(24 bar) = 3.576", n024, Exp[-dQ24], tolLocal["n0P24"], "corpus note vs Rev10"]];
addCross[CrossRow["Sec. 7: its uncertainty n0 sigma_D (sigma_D = 0.071)", sn024, Exp[-dQ24] sQ24, tolLocal["sn024"], "corpus note vs Rev10"]];
h10 = ExternalResults["Literature/Jewel_Statistics_2026/Mathematica_Supplements/JWL-REV-heii-10/results.json"];
addCheck["The Rev10 inputs above are those validated in JWL-REV-heii-10", ! MissingQ[h10] && h10["validation_status"] === "PASS",
  If[MissingQ[h10], "JWL-REV-heii-10 results.json not found", "JWL-REV-heii-10 status " <> h10["validation_status"]]];


(* ::Section:: *)
(*7. A finite constant a cannot reach the 3D-XY endpoint; the inversion a_eff (Sec. 8)*)


sN[a_, t_, n_] := Sum[(-1)^(k + 1) Product[a - j, {j, 0, k - 1}]/k! t^k, {k, 1, n}];
symCheck["Sec. 8: (1 - tau)^a = 1 - a tau + a(a-1) tau^2/2 - a(a-1)(a-2) tau^3/6 + ..., i.e. 1 - (1 - tau)^a = S_4(a, tau) + O(tau^5)",
  Expand[Normal[Series[1 - (1 - tt)^aa, {tt, 0, 4}]] - sN[aa, tt, 4]] == 0];
symCheck["Sec. 8: A_c = A_s + a tau (1 - A_s) - [a(a-1)/2] tau^2 (1 - A_s) + O(tau^3)",
  Expand[Normal[Series[acDef[1 - tt, as, aa], {tt, 0, 2}]] - (as + aa tt (1 - as) - aa (aa - 1)/2 tt^2 (1 - as))] == 0];
symCheck["Sec. 8: the inversion a_eff = ln[(1 - A_c)/(1 - A_s)]/ln(1 - tau) returns a exactly for the deformation",
  Log[(1 - acDef[1 - tt, as, aa])/(1 - as)]/Log[1 - tt] == aa, 0 < tt < 1 && as < 1 && Element[aa, Reals]];
(* constant a with A_s = tau^nu (B_s = 1): p_eff - 1 ~ a (1 - nu)/nu tau^(1 - nu) -> 0 *)
pConstExpr = With[{asf = tt^nu}, D[Log[1 - (1 - tt)^aa (1 - asf)], tt]/D[Log[asf], tt]];
pConst = Table[N[pConstExpr /. {aa -> a, tt -> 10^-k}, 40], {a, {1, 227/100, 7}}, {k, {20, 40}}];
pLead = Table[N[a (1 - nu)/nu 10^(-k (1 - nu)), 40], {a, {1, 227/100, 7}}, {k, {20, 40}}];
addCheck["Sec. 8: for every finite constant a (1, 2.27, 7), p_eff -> 1, not 1.038, with p_eff - 1 = a (1 - nu)/nu tau^(1 - nu) to leading order",
  Max[Abs[pConst[[All, 2]] - 1]] < 10^-10 && Max[Abs[(pConst - 1)/pLead - 1][[All, 2]]] < 10^-3,
  "p_eff - 1 at tau = 1e-20: " <> StringRiffle[fmtS[#, 3] & /@ (pConst[[All, 1]] - 1), ", "] <> "; at 1e-40: " <> StringRiffle[fmtS[#, 3] & /@ (pConst[[All, 2]] - 1), ", "]];
aEffExact[t_, r_] := Log[(1 - r t^(2 beta))/(1 - t^nu)]/Log[1 - t];   (* B_s = 1, B_c = r *)
aEffLead[t_, r_] := -t^(nu - 1) + r t^(2 beta - 1);
(* ln(1 - A) = -A + O(A^2) and ln(1 - tau) = -tau + O(tau^2): the leading form is (A_c - A_s)/tau; checked symbolically on the
   first-order pieces, then numerically on the full expression *)
symCheck["Sec. 8: to first order in A_c, A_s and tau, ln[(1 - A_c)/(1 - A_s)]/ln(1 - tau) = (A_c - A_s)/tau, i.e. -B_s tau^(nu - 1) + B_c tau^(2 beta - 1)",
  (Normal[Series[Log[1 - ee ac0], {ee, 0, 1}] - Series[Log[1 - ee as0], {ee, 0, 1}]]/Normal[Series[Log[1 - ee tt], {ee, 0, 1}]] == (ac0 - as0)/tt) &&
   ((bc tt^(2 bb) - bs tt^nn)/tt == -bs tt^(nn - 1) + bc tt^(2 bb - 1)), tt > 0];
leadRel = Table[Abs[(N[aEffExact[10^-k, r], 40] - N[aEffLead[10^-k, r], 40])/N[aEffLead[10^-k, r], 40]], {r, {1/2, 1}}, {k, {6, 10, 14}}];
addCheck["Sec. 8 / Fig. 15: the leading asymptotic tracks the exact critical inversion as tau -> 0 (B_c/B_s = 0.5, 1)",
  Max[leadRel[[All, 1]]] < 10^-2 && AllTrue[leadRel, Greater @@ # &],
  "relative difference at tau = 1e-6, 1e-10, 1e-14: " <> StringRiffle[(StringRiffle[fmtS[#, 2] & /@ #, ", "]) & /@ leadRel, "; "]];
limLead = Quiet@TimeConstrained[Limit[-tt^(nu - 1) + rr tt^(2 beta - 1), tt -> 0, Direction -> "FromAbove", Assumptions -> rr > 0], 120, $Failed];
addCheck["Sec. 8: lim_(tau -> 0+) a_eff = -infinity for every finite positive B_c/B_s (symbolic Limit of the leading form; exact form at tau = 1e-60)",
  limLead === -Infinity && And @@ (N[aEffExact[10^-60, #], 40] < -10^15 & /@ {1/2, 1, 2, 10}),
  "Limit -> " <> ToString[limLead] <> "; exact a_eff(1e-60) = " <> StringRiffle[fmtS[N[aEffExact[10^-60, #], 40], 3] & /@ {1/2, 1, 2, 10}, ", "] <> " for B_c/B_s = 0.5, 1, 2, 10"];
symCheck["Sec. 9: the leading form changes sign at tau_* = (B_c/B_s)^(-1/(2 beta - nu))",
  (rr ts^(2 bb - nn) == 1) /. ts -> rr^(-1/(2 bb - nn)), rr > 0 && Element[{bb, nn}, Reals] && 2 bb != nn];
fig14 = {-60, -27, 38};   (* read off Fig. 14 at tau = 1e-6; B_s = 1 is not stated in the text *)
MapThread[addCross[CrossRow["Fig. 14: a_eff at tau = 1e-6, B_c/B_s = " <> fmtS[#1, 2] <> " (B_s = 1)", #2, aEffExact[10^-6, #1], tolLocal["figure"], "figure (read off)"]] &, {{1/2, 1, 2}, fig14}];


(* ::Section:: *)
(*8. Effective critical-amplitude ratio and the crossover scale (Sec. 9)*)


acOverAs = r9 tau9^(2 beta - nu);
addCheck["Sec. 9: the ratio is not flat - the 68% intervals at 1.40 K and 2.00 K are disjoint", hi9[[1]] < lo9[[3]],
  "[" <> fmtS[lo9[[1]], 4] <> ", " <> fmtS[hi9[[1]], 4] <> "] vs [" <> fmtS[lo9[[3]], 4] <> ", " <> fmtS[hi9[[3]], 4] <> "]; implied A_c/A_s = R tau^0.0255 = " <>
   StringRiffle[fmtS[#, 4] & /@ acOverAs, ", "]];
sig9 = (hi9 - lo9)/2; wMean = Total[r9/sig9^2]/Total[1/sig9^2];
addCross[CrossRow["Sec. 9: weighted mean ~1.12 (inverse-variance, sigma = half of each 68% interval)", wMeanPrinted, wMean, tolLocal["rounded2"], "corpus note"]];
tauStar = r9^(-1/(2 beta - nu));
tauStarIv = Transpose[{hi9^(-1/(2 beta - nu)), lo9^(-1/(2 beta - nu))}];
MapThread[addCross[CrossRow["Fig. 17: log10 tau_* at B_c/B_s = " <> fmtS[#1, 4], #2, Log10[#3], tolLocal["figureLog"], "figure (read off)"]] &,
  {r9, {-12/10, -22/10, -48/10}, tauStar}];
addCheck["Sec. 9: 'wildly different tau_*' - the three medians give tau_* spread over more than three decades", Log10[Max[tauStar]/Min[tauStar]] > 3,
  StringRiffle[MapThread[("R = " <> fmtS[#1, 4] <> ": tau_* = " <> fmtS[#2, 3] <> " [" <> fmtS[#3[[1]], 2] <> ", " <> fmtS[#3[[2]], 2] <> "]") &, {r9, tauStar, tauStarIv}], "; "] <>
   "; one 68% interval spans " <> fmtS[Log10[tauStarIv[[3, 2]]/tauStarIv[[3, 1]]], 2] <> " decades (warning, not prediction, as printed)"];


(* ::Section:: *)
(*9. Taylor minimisation (Sec. 10)*)


symCheck["Sec. 10: S_a = dS/da = tau - (2a - 1) tau^2/2 + (3a^2 - 6a + 2) tau^3/6 (third order)",
  Expand[D[sN[aa, tt, 3], aa] - (tt - (2 aa - 1) tt^2/2 + (3 aa^2 - 6 aa + 2) tt^3/6)] == 0];
ptsSym = Table[{Symbol["acs" <> ToString[i]], Symbol["ass" <> ToString[i]], Symbol["ws" <> ToString[i]], Symbol["ts" <> ToString[i]]}, {i, 3}];
resid[n_] := (#1 - #2 - (1 - #2) sN[aa, #4, n]) & @@@ ptsSym;
lossN[n_] := 1/2 Total[ptsSym[[All, 3]] resid[n]^2];
symCheck["Sec. 10: dL/da = -sum w_i r_i (1 - A_s,i) S_a,i (three generic points, fourth order)",
  Expand[D[lossN[4], aa] + Total[ptsSym[[All, 3]] resid[4] (1 - ptsSym[[All, 2]]) (D[sN[aa, #, 4], aa] & /@ ptsSym[[All, 4]])]] == 0];
a1Star = aa /. First@Solve[D[lossN[1], aa] == 0, aa];
symCheck["Sec. 10: at first order the stationary point is a_1* = sum w (1 - A_s) tau (A_c - A_s)/sum w (1 - A_s)^2 tau^2",
  a1Star == Total[(#3 (1 - #2) #4 (#1 - #2)) & @@@ ptsSym]/Total[(#3 (1 - #2)^2 #4^2) & @@@ ptsSym]];
addCross[CrossRow["Sec. 10: third order within 'about 0.07%' of the exact minimiser (percent)", 7/100, 100 (aTay[[3]] - aTayExact)/aTayExact, tolLocal["rounded2"], "corpus note"]];
errTay = Abs[aTay - aTayExact];
addCheck["Sec. 10 table: the Taylor minimisers converge monotonically to the exact one from second order on", Greater @@ errTay[[2 ;; 4]],
  "|a_k - a_exact| = " <> StringRiffle[fmtS[#, 3] & /@ errTay, ", "]];
addCheck["Sec. 10 table: the minimisers 1.8053, 2.1467, 2.1236, 2.1224, 2.1222 themselves", "UNRESOLVED",
  "need A_c,i, A_s,i and w_i at 1.40, 1.65, 2.00 K (paired QMC, not printed); Sec. 9 prints only A_c/A_s = " <> StringRiffle[fmtS[#, 4] & /@ acOverAs, ", "] <>
   ". The three-point exact minimiser (2.1222) and the six-point likelihood MLE (2.27) are different estimators on different point sets"];


(* ::Section:: *)
(*10. Running exponent a(tau) = a0 + a1 tau (Sec. 11)*)


MapThread[addCross[CrossRow["Sec. 11 table: a_MLE at T = " <> fmtS[#1, 3] <> " K (tau = " <> fmtS[#2, 4] <> ")", #3, a0 + a1 #2, tolLinear[#2], "corpus note"]] &, {t11, tau11, aT11}];
(* Joint test: a straight line must pass within +-0.005 of all six rounded table entries. *)
tabCons = Thread[aT11 - 5/1000 <= av0 + av1 tau11 <= aT11 + 5/1000];
boxCons = {a0 - 5/1000 <= av0 <= a0 + 5/1000, a1 - 5/1000 <= av1 <= a1 + 5/1000};
pivCons = {2085/10000 <= tpv <= 2095/10000, aP - 5/1000 <= av0 + av1 tpv <= aP + 5/1000};
a1Tab = {First@Minimize[{av1, tabCons}, {av0, av1}], First@Maximize[{av1, tabCons}, {av0, av1}]};
a0Tab = {First@Minimize[{av0, tabCons}, {av0, av1}], First@Maximize[{av0, tabCons}, {av0, av1}]};
feasPrinted = FindInstance[Join[tabCons, boxCons], {av0, av1}, Reals];
feasPivot = FindInstance[Join[tabCons, pivCons], {av0, av1, tpv}, Reals];
a1Need = (aT11[[6]] + 5/1000 - (aT11[[1]] - 5/1000))/(tau11[[6]] - tau11[[1]]);   (* steepest slope rows 0.25 K and 2.00 K allow *)
If[feasPrinted === {},
  addCheck["Sec. 11 (and Sec. 1 table): a(tau) = 2.51 - 1.30 tau vs the six tabulated a_MLE(tau)", "DISCREPANCY",
   "printed a0 = 2.51, a1 = -1.30 and a table it is said to generate; recomputed: the six rounded entries lie on one line only for a1 in [" <> fmtS[a1Tab[[1]], 4] <> ", " <>
    fmtS[a1Tab[[2]], 4] <> "] (a0 in [" <> fmtS[a0Tab[[1]], 4] <> ", " <> fmtS[a0Tab[[2]], 4] <> "]); the 0.25 K (1.37) and 2.00 K (2.40) rows alone need a1 >= " <> fmtS[a1Need, 5] <>
    ", outside -1.30 +- 0.005. The printed coefficients give " <> StringRiffle[fmtS[#, 4] & /@ (a0 + a1 tau11), ", "] <> " (table 1.37, 1.52, 1.81, 2.05, 2.20, 2.40). " <>
    "Reason: the table and the quoted coefficients are not the same line; the table's slope is about -1.28. The note writes the line as 'approximately a(tau) = 2.51 - 1.30 tau', " <>
    "but no unrounded a0, a1 that round to 2.51, -1.30 reproduce the table, so the table was produced from a different (likely unrounded or refitted) line; minor, a1 is far inside its 68% interval"],
  addCheck["Sec. 11: one (a0, a1) inside the printed rounding reproduces all six tabulated a_MLE", True,
   "e.g. a0 = " <> fmtS[av0 /. First[feasPrinted], 5] <> ", a1 = " <> fmtS[av1 /. First[feasPrinted], 5]]];
addCheck["Sec. 11: the tabulated line and a_p = 2.24 at tau_p ~ 0.209 are jointly consistent", feasPivot =!= {},
  If[feasPivot === {}, "no line through the table gives a_p", "e.g. a0 = " <> fmtS[av0 /. First[feasPivot], 5] <> ", a1 = " <> fmtS[av1 /. First[feasPivot], 5] <> ", tau_p = " <> fmtS[tpv /. First[feasPivot], 4]]];
addCross[CrossRow["Sec. 11: a_p = a0 + a1 tau_p", aP, a0 + a1 tauP, tolLocal["pivot"], "corpus note"]];
(* For a linear model the decorrelation pivot is tau_p = -rho sigma_a0/sigma_a1 and sigma(a_p) = sigma_a0 sqrt(1 - rho^2),
   so (rho, tau_p, sigma_ap) fix sigma_a1 = sigma_ap |rho|/(tau_p sqrt(1 - rho^2)); compare the half-width of the 68% profile interval of a1. *)
sA1[s_, r_, t_] := s Abs[r]/(t Sqrt[1 - r^2]);
corners = Flatten[Table[sA1[s, r, t], {s, {425/1000, 435/1000}}, {r, {-685/1000, -675/1000}}, {t, {2085/10000, 2095/10000}}]];
hw68 = (a1CI68[[2]] - a1CI68[[1]])/2;
addCheck["Sec. 11: the pivot (tau_p ~ 0.209, a_p = 2.24 +- 0.43) and the correlation (~-0.68) imply the 68% width of a1 that the profile prints",
  Min[corners] <= hw68 + 5/1000 && hw68 - 5/1000 <= Max[corners],
  "implied sigma_a1 = " <> fmtS[sA1[sAP, rho01, tauP], 4] <> " (rounding range " <> fmtS[Min[corners], 4] <> "-" <> fmtS[Max[corners], 4] <> ") vs half-width " <> fmtS[hw68, 4] <>
   " of [-2.75, 1.10]; implied sigma_a0 = " <> fmtS[tauP sA1[sAP, rho01, tauP]/Abs[rho01], 3] <> ". The 95% interval [-3.84, 4.43] is far from Gaussian (upper half-width " <> fmtS[a1CI95[[2]] - a1, 3] <> ")"];
pGauss = Table[CDF[NormalDistribution[0, 1], N[-c/sA1[sAP, rho01, tauP], 20]], {c, {a1, a1MC}}];
pProf = CDF[NormalDistribution[0, 1], N[-a1/(a1CI68[[2]] - a1), 20]];
addCheck["Sec. 11: Monte Carlo P(a1 < 0) ~ 0.845 and median -1.45", "UNRESOLVED",
  "needs the Monte Carlo itself. For comparison: a Gaussian with sigma " <> fmtS[sA1[sAP, rho01, tauP], 3] <> " centred on -1.30 or -1.45 gives " <> fmtS[pGauss[[1]], 3] <> " or " <> fmtS[pGauss[[2]], 3] <>
   "; the upper half of the profile interval gives " <> fmtS[pProf, 3] <> ". The printed 0.845 needs a sampling distribution narrower on its upper side than the profile likelihood"];


(* ::Section:: *)
(*11. Headline local response, 1.65 -> 2.00 K (Secs. 1, 12.1)*)


zOrd = Function[{sd, sg}, CDF[NormalDistribution[0, 1], N[(pGPS[[1]] - pData[[1]])/Sqrt[sd^2 + sg^2], 20]]];
pOrdSym = zOrd[(pData[[3]] - pData[[2]])/2, (pGPS[[3]] - pGPS[[2]])/2];
pOrdUp = zOrd[pData[[3]] - pData[[1]], pGPS[[1]] - pGPS[[2]]];
addCheck["Sec. 1: P(p_data < p_GPS) = 0.966 agrees with an independent-Gaussian reading of the two printed 68% intervals",
  Min[pOrdSym, pOrdUp] - 5/10000 <= pOrder <= Max[pOrdSym, pOrdUp] + 5/10000,
  "symmetric half-widths: " <> fmtS[pOrdSym, 4] <> "; facing half-widths (data upper, GPS lower): " <> fmtS[pOrdUp, 4] <> ". The paired draws are correlated, so this is a plausibility check only"];
(* Sec. 9 medians fix A_c/A_s at 1.65 and 2.00 K; with p_data this fixes A_s(2.00)/A_s(1.65); GPS p = 0.942 then fixes A_s(1.65).
   n0(0) cancels from both p_eff. Composing medians is approximate. *)
lnRatioAs = (Log[r9[[3]]/r9[[2]]] + (2 beta - nu) Log[tau9[[3]]/tau9[[2]]])/(pData[[1]] - 1);
sSolve[pg_] := s1 /. FindRoot[Log[(1 - t9[[3]]/tlC (1 - s1 Exp[lnRatioAs]))/(1 - t9[[2]]/tlC (1 - s1))] == pg lnRatioAs, {s1, 8/10}, WorkingPrecision -> 30];
s165 = sSolve[pGPS[[1]]]; s165Iv = sSolve /@ pGPS[[2 ;; 3]];
addCheck["Secs. 1, 9: the printed medians (p_data, p_GPS, B_c/B_s at 1.65 and 2.00 K) are jointly consistent with one superfluid-fraction pair in (0, 1)",
  0 < s165 Exp[lnRatioAs] < s165 < 1,
  "implied rho_s/rho = " <> fmtS[s165, 3] <> " (1.65 K) and " <> fmtS[s165 Exp[lnRatioAs], 3] <> " (2.00 K); A_s ratio " <> fmtS[Exp[lnRatioAs], 3] <>
   "; p_GPS over its 68% interval moves rho_s/rho(1.65 K) over " <> fmtS[Min[s165Iv], 3] <> "-" <> fmtS[Max[s165Iv], 3] <> " (medians composed: approximate)"];
addCheck["Secs. 1, 12.1: the local response 0.779 [0.696, 0.873] and GPS 0.942 [0.930, 0.957] themselves", "UNRESOLVED",
  "need the same-run 2026 QMC n0(T), rho_s(T) and their draws (Ref. 1), not printed"];


(* ::Section:: *)
(*12. Figures and report*)


tGrid = 10^Range[-6, -1, 1/20];
fA = Show[
   ListLogLinearPlot[Table[Transpose[{N[tGrid], N[aEffExact[#, r] & /@ tGrid]}], {r, {1/2, 1, 2}}], Joined -> True,
    PlotStyle -> {RGBColor[0.12, 0.38, 0.65], RGBColor[0.85, 0.45, 0.1], RGBColor[0.2, 0.6, 0.3]}, PlotLegends -> {"B_c/B_s = 0.5", "B_c/B_s = 1", "B_c/B_s = 2"}],
   ListLogLinearPlot[Table[Transpose[{N[tGrid], N[aEffLead[#, r] & /@ tGrid]}], {r, {1/2, 1, 2}}], Joined -> True, PlotStyle -> Directive[Black, Dashed, Thin]],
   Frame -> True, FrameLabel -> {"tau = 1 - T/T_lambda", "a_eff(tau)"}, ImageSize -> 620, PlotRange -> {-65, 42},
   PlotLabel -> "Sec. 8: exact inversion (solid) vs leading asymptotic (dashed), B_s = 1", GridLines -> {None, {0}}];
fB = Show[
   Plot[a0 + a1 x, {x, 0, 1}, PlotStyle -> Gray],
   ListPlot[Transpose[{N[tau11], N[aT11]}], PlotMarkers -> {Automatic, 9}, PlotStyle -> RGBColor[0.12, 0.38, 0.65]],
   Graphics[{RGBColor[0.85, 0.45, 0.1], PointSize[0.018], Point[N[{tauP, aP}]], Line[N[{{tauP, aP - sAP}, {tauP, aP + sAP}}]]}],
   Frame -> True, FrameLabel -> {"tau", "a_MLE(tau)"}, ImageSize -> 620, PlotRange -> {{0, 1}, {1, 3}},
   PlotLabel -> "Sec. 11: a = 2.51 - 1.30 tau, tabulated points and the pivot a_p = 2.24 +- 0.43"];
rGrid = Range[101/100, 16/10, 1/100];
fC = Show[
   ListLogPlot[Transpose[{N[rGrid], N[rGrid^(-1/(2 beta - nu))]}], Joined -> True, PlotStyle -> Gray],
   ListLogPlot[Transpose[{N[r9], N[tauStar]}], PlotMarkers -> {Automatic, 9}, PlotStyle -> RGBColor[0.12, 0.38, 0.65]],
   Graphics[{RGBColor[0.12, 0.38, 0.65], MapThread[Line[{{#1, Log[#3]}, {#2, Log[#4]}}] &, N@{lo9, hi9, tauStarIv[[All, 2]], tauStarIv[[All, 1]]}]}],
   Frame -> True, FrameLabel -> {"B_c/B_s", "tau_* = (B_c/B_s)^(-1/(2 beta - nu))"}, ImageSize -> 620,
   PlotLabel -> "Sec. 9: crossover scale for the three effective ratios (bars: 68% intervals)"];
f1 = SaveFigure[id, "a_eff_critical_inversion", fA];
f2 = SaveFigure[id, "running_exponent", fB];
f3 = SaveFigure[id, "tau_star_hypersensitivity", fC];

crossFail = Count[cross[[All, "status"]], "FAIL"];
status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
nDisc = Count[checks[[All, "status"]], "DISCREPANCY"]; nUnres = Count[checks[[All, "status"]], "UNRESOLVED"];
WriteOutputs[id, <|
   "metadata" -> <|"Supplement" -> id, "Owner" -> "Claude (Mathematica)",
     "Jewel revision" -> "He II accessibility-response working note, 14 Aug 2026 (provenance for Jewel Rev10)",
     "Corpus PDF" -> "corpus/jewel-statistics/Jewel_HeII_Accessibility_Response_Working_Note_Aug2026.pdf", "Corpus PDF sha256" -> Sha256[srcPDF],
     "Related supplements" -> "JWL-REV-heii-10 (Rev10 depths), JWL-REV-foundations-9 (core)", "Analysis status" -> "EXECUTED"|>,
   "t_lambda_interval_K" -> {tlLo, tlHi}, "landau_gap_pairs_K" -> dPair, "landau_gap_errors_K" -> eDPair, "crossover_T_K" -> tX,
   "roton_fraction_band" -> <|"T_K" -> tL, "lower" -> bandRo[[1]], "upper" -> bandRo[[2]], "printed" -> fRo|>,
   "x24_implied" -> x24, "Ac_over_As_sec9" -> acOverAs, "weighted_mean_sec9" -> wMean, "tau_star" -> tauStar, "tau_star_68" -> tauStarIv,
   "sigma_a1_implied" -> sA1[sAP, rho01, tauP], "rho_s_implied_165_200" -> {s165, s165 Exp[lnRatioAs]},
   "figures" -> {f1, f2, f3}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> If[nDisc > 0, "One discrepancy, minor, for the author: the Sec. 11 table a_MLE(tau) is not the line a = 2.51 - 1.30 tau printed with it. The six entries need a slope in [" <> fmtS[a1Tab[[1]], 4] <> ", " <> fmtS[a1Tab[[2]], 4] <> "], and -1.30 +- 0.005 is excluded by the 0.25 K and 2.00 K rows together. a1 is far inside its own 68% interval, so no physics conclusion changes. ", "No discrepancy was found. "] <>
       "The exact layer holds. 3D-XY power laws give p_eff = 2 beta/nu for any amplitudes. The GPS fixed-T ratio and the full trajectory formula for p_eff^GPS are exact. " <>
       "The deformation A_c = 1 - t^a (1 - A_s) is GPS at a = 1 and gives A_c = A_s at a = 0. The inversion a_eff returns a exactly. The truncations S_N and their a-derivatives S_a match the Taylor series. The first-order minimiser a_1* is the stationary point, " <>
       "and nu_R = f0 p_R^2/(3 m k_B T_lambda) follows from GPS and is T-independent. The Sec. 8 theorem was confirmed in both directions. For constant a = 1, 2.27 and 7, p_eff - 1 = a (1 - nu)/nu tau^(1 - nu) -> 0. The leading form of a_eff tends to -infinity, and the exact form is below -1e15 at tau = 1e-60. " <>
       "Two consistency results are new. (i) The Sec. 3 table follows dilute Landau asymptotics: its three low-T pairs each imply a roton gap of " <> fmtS[dPair[[1]], 3] <> ", " <> fmtS[dPair[[2]], 3] <> " and " <> fmtS[dPair[[3]], 3] <> " K. " <>
       "(ii) The pivot, the correlation and a_p's error imply sigma_a1 = " <> fmtS[sA1[sAP, rho01, tauP], 3] <> ", which matches the printed 68% profile half-width " <> fmtS[hw68, 4] <> ".",
     "B" -> "Reproduced from other printed numbers: p_crit = 1.03796, 2 beta - nu = 0.0255, 1/(2 beta - nu) = 39.2, nu - 1 and 2 beta - 1, nu_R = 0.47 and 0.51, the 0.56 K crossover, both AICc values (they fix k = 1 and k = 2), " <>
       "the weighted mean 1.12 (inverse-variance from the 68% half-widths), the 0.07% Taylor convergence, each a_MLE(tau) row separately (within the rounding of a0 and a1) and a_p = 2.24, and the Fig. 14 and Fig. 17 values. " <>
       "One T_lambda (" <> fmtS[tlLo, 7] <> "-" <> fmtS[tlHi, 7] <> " K, i.e. the SVP 2.1768 K) reproduces all nine tau. tau_p ~ 0.209 and T_p ~ 1.723 agree only if tau_p is in [0.2085, " <> fmtS[1 - 17225/10000/tlHi, 5] <> "]. " <>
       "Against Rev10: n0(0) = e^-D_Q gives 0.0715 +- 0.0006 at SVP and 2.80 +- 0.20% at 24 bar, as the note prints. Jointly, though, the six table rows fit one line only with slope " <> fmtS[a1Tab[[1]], 4] <> " to " <> fmtS[a1Tab[[2]], 4] <> ", not -1.30 (the discrepancy above). The table line and a_p = 2.24 at tau_p ~ 0.209 are consistent. " <>
       "Plausibility only: the independent-Gaussian reading of the two 68% intervals gives P(p_data < p_GPS) = " <> fmtS[pOrdUp, 3] <> "-" <> fmtS[pOrdSym, 3] <> ", against 0.966. The Sec. 1 and Sec. 9 medians together imply rho_s/rho ~ " <> fmtS[s165, 2] <> " and " <> fmtS[s165 Exp[lnRatioAs], 2] <> " at 1.65 and 2.00 K. " <>
       "Not recomputable (data not printed): the Sec. 3 fractions themselves, the Sec. 6 fits, the 24-bar raw MLE and the narrowing numbers, the Sec. 10 minimisers, the Sec. 11 Monte Carlo, and the headline p_eff values. A Gaussian with the implied sigma_a1 gives P(a1 < 0) = " <> fmtS[pGauss[[1]], 2] <> "-" <> fmtS[pGauss[[2]], 2] <> ", not 0.845, so the MC distribution is not Gaussian. " <>
       "The six-point a_MLE is printed as 2.26 and as 2.27; both are possible only at 2.265.",
     "C" -> "The note adds no Jewel law, and its grades stand: the 0.966 ordering is a hint, a ~ 2.3 is a compression, a1 < 0 is not required, and a ~ 7 at 24 bar is a heterogeneous construction. The checks here make the hard constraint concrete. " <>
       "No constant deformation exponent can survive to T_lambda: p_eff -> 1 at rate tau^0.328, while 3D-XY needs 1.038. The sign change of a_eff is set by tau_* = (B_c/B_s)^-39.2, so it cannot be located from non-asymptotic ratios. A single 68% interval of B_c/B_s moves tau_* by " <> fmtS[Log10[tauStarIv[[3, 2]]/tauStarIv[[3, 1]]], 2] <> " decades. " <>
       "p_eff = J_c/J_s is exact only under a shared occupation coordinate, which is an assumption (Sec. 12.3). The Jewel reading therefore rests on that assumption and on the GPS gap, not on a fitted exponent.",
     "D" -> "Open (Sec. 13 order): dense paired n0, rho_s from 1.7 to 2.15 K (sign and curvature of a1); correction-to-scaling fits for A_c and A_s; intermediate pressures; the n0-alpha2 covariance at 24 bar; and raw-sample OBDM tests. " <>
       "Printing the six paired QMC points, T_lambda, the weights w_i and the 24-bar inputs would make Secs. 6, 10 and 11 reproducible. The one-line roton check (Delta ~ 8.7 K from the Sec. 3 table) is a cheap guard on any re-digitised dispersion. " <>
       "Note that the plateau window (1.4-2.0 K) lies above 1.3 K, where the dilute Landau forms already fail (the 1.0-1.3 K pair gives " <> fmtS[dPair[[4]], 3] <> " K).",
     "E" -> status <> ": " <> ToString[Length[cross]] <> " cross-validation rows and " <> ToString[Length[checks]] <> " checks (" <> ToString[nDisc] <> " DISCREPANCY, " <> ToString[nUnres] <>
       " UNRESOLVED, no FAIL). Tolerances follow the printed digits and are declared at the top of the script (rounded1/2, n0 from D_Q, linear and pivot for a(tau), figure readings). Cross-checks: Rev10 depths (JWL-REV-heii-10). analysis/jewel/results.json and JWL-REF-000 have no He II quantities, so they do not overlap."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
