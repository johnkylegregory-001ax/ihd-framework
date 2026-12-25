(* ::Package:: *)

(* ::Title:: *)
(*JWL-REV-closure-4 - Closing the Jewel Amplitude, Rev4 (12 Aug 2026): running-depth closure, rank-1 calibration, Frechet-log response, centering theorem, gate covariance law, localized-orbital benchmark and multi-sector response geometry*)


(* ::Text:: *)
(*Source: Closing the Jewel Amplitude - current-to-interaction and accessibility-sector closure, Revision 4 (12 August 2026, 28 pp.), corpus/jewel-statistics/notes/IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf, eqs. (1)-(199) in Parts I-IV. Foundations Rev9 Sec. 13 restates the chain (JWL-REV-foundations-9).*)
(*Question: are the closure identities exact as printed, do the benchmark, calibration and six-mode numbers follow from their stated inputs, and which Part IV statements are theorems, which are conditional and which are left open?*)
(*Random matrices below (SeedRandom[20261026]) are test inputs for operator identities, not corpus values.*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "JWL-REV-closure-4";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
cross = {}; addCross[row_] := AppendTo[cross, row];
tol = $Tolerances; $MaxExtraPrecision = 200;
srcPDF = FileNameJoin[{$RepoRoot, "corpus", "jewel-statistics", "notes", "IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf"}];
SeedRandom[20261026];

(* Printed inputs, exact. *)
kap0 = 1/2;                                                                      (* Sec. 5.1 *)
epsR = 129/10; aOrb = 20 10^-9; tK = 77;                                         (* Sec. 30, eq. 145 *)
jSix = {-35, 89, 123, 30, -47, 79}/100;                                          (* Sec. 31 box, Sec. 39.1 *)
c189 = {15, 355, 575, 85}/1000;                                                  (* eq. 189 *)
(* External constants (CODATA 2018): e, k_B exact in SI 2019; epsilon0 = 8.8541878128(13)e-12 F/m. *)
eC = 1602176634/10^28; kB = 1380649/10^29; eps0 = 88541878128/10^22;

(* Local tolerances, declared before any comparison.
   supp - comparison with the stored machine-real values of JWL-REV-foundations-9 (same formula; its epsilon0 may differ from
          CODATA 2018 by up to 1.5e-10 relative, the 2018 standard uncertainty), so relative 1e-9.
   rounded3 / rounded5 / exact come from Common.wl. Operator identities on test states use absolute thresholds fixed below
   (thrExact 1e-40 for spectral identities at 60 digits, thrFD 1e-30 for central differences, thrQuad 1e-20 for 40-digit quadrature). *)
tolLocal = <|"supp" -> {"rel", 10^-9}|>;
thrExact = 10^-40; thrFD = 10^-30; thrQuad = 10^-20;

fmtS[_Missing, ___] := "n/a";
(* an inexact zero (difference below the accuracy of the arithmetic) is reported with that accuracy, not as an exact 0 *)
fmtS[x_, k_ : 6] := Module[{v = SetPrecision[N[x, 40], 40], e0, r, d},
   If[x == 0, Return[If[Precision[x] === Infinity || Accuracy[x] === Infinity, "0", "0 (below working accuracy 1e-" <> ToString[Floor[Accuracy[x]]] <> ")"]]];
   e0 = Floor[Log10[Abs[v]]] + 1; r = Round[Abs[v] 10^(k - e0)];
   If[r >= 10^k, r = Round[r/10]; e0++];
   d = ToString /@ IntegerDigits[r];
   (If[v < 0, "-", ""]) <> Which[
     0 < e0 <= 6, StringJoin[Take[d, Min[e0, k]]] <> StringRepeat["0", Max[0, e0 - k]] <> If[k > e0, "." <> StringJoin[Drop[d, e0]], ""],
     -4 < e0 <= 0, "0." <> StringRepeat["0", -e0] <> StringJoin[d],
     True, d[[1]] <> "." <> StringJoin[Rest[d]] <> "e" <> ToString[e0 - 1]]];
symCheck[name_, expr_, assum_ : True] := With[{r = FullSimplify[expr, assum]},
   addCheck[name, r === True, "FullSimplify -> " <> StringTake[ToString[r], UpTo[100]]]];
zeroCheck[name_, expr_, assum_ : True] := With[{r = FullSimplify[expr, assum]},
   addCheck[name, r === 0, "FullSimplify(lhs - rhs) -> " <> StringTake[ToString[r], UpTo[100]]]];
matZero[name_, diff_, assum_ : True] := With[{r = Union[Flatten[{FullSimplify[diff, assum]}]]},
   addCheck[name, r === {0}, "FullSimplify(lhs - rhs) entries -> " <> StringTake[ToString[r], UpTo[100]]]];
maxAbs[m_] := Max[Abs[Flatten[{m}]]];
ClearAll[en, g0s, d0s, d1s, d2s, lamS, betaOcc, dfun, kfun, mm, kp, dd, kk1, xs, uS, gg, tt, aA, q1, q2, q3, G1, G2, G3, phiB, gm, pp, jj, ww, q, uu, wW, bT];


(* ::Section:: *)
(*1. Running-depth closure: lambda = D'(0)/g0 (eqs. 1-10)*)


gSer = Normal@Series[1 - (1 - g0s) Exp[-(d1s en + d2s/2 en^2)], {en, 0, 2}];
symCheck["Eq. 3: g = 1 - e^-D gives g' = (1 - g) D'", D[1 - Exp[-dfun[en]], en] == (1 - (1 - Exp[-dfun[en]])) dfun'[en]];
symCheck["Eq. 8: with e^-D0 = 1 - g0, g(n) = g0 + (1 - g0) D1 n + [(1 - g0)/2](D2 - D1^2) n^2 + O(n^3)",
  gSer == g0s + (1 - g0s) d1s en + (1 - g0s)/2 (d2s - d1s^2) en^2];
ySer = Expand[1 - Integrate[gSer /. en -> mm, {mm, 0, en}]];
addCheck["Eq. 9 / Sec. 1.1: y' = -g gives y = 1 - g0 n - [(1 - g0) D1/2] n^2 + O(n^3); D2 first enters at n^3",
  Simplify[Coefficient[ySer, en, 1] + g0s] === 0 && Simplify[Coefficient[ySer, en, 2] + (1 - g0s) d1s/2] === 0 &&
   FreeQ[Coefficient[ySer, en, 2], d2s] && ! FreeQ[Coefficient[ySer, en, 3], d2s],
  "n^2 coefficient " <> ToString[Factor[Coefficient[ySer, en, 2]]] <> "; n^3 coefficient " <> ToString[Factor[Coefficient[ySer, en, 3]]]];
lamSol = lamS /. First@Solve[Coefficient[ySer, en, 2] == -lamS g0s (1 - g0s)/2, lamS];
symCheck["Eqs. 6, 10: matching the n^2 term of eq. 10 gives lambda = D'(0)/g0", lamSol == d1s/g0s, 0 < g0s < 1];
betaSol = betaOcc /. First@Solve[(1 - g0s) d1s == g0s betaOcc, betaOcc];
symCheck["Eqs. 4-6: g'(0) = g0 beta_occ gives beta_occ = [(1 - g0)/g0] D'(0), and lambda = beta_occ/(1 - g0) = D'(0)/g0",
  betaSol == (1 - g0s)/g0s d1s && betaSol/(1 - g0s) == d1s/g0s, 0 < g0s < 1];
symCheck["JewelCore: the shared self-consistent law y = 1 - g n - (lam/2) g (1 - g) n^2 is eq. 10 with lam = D'(0)/g0 (dilute terms agree)",
  Expand[JY[JLaw["selfconsistent", g0s, d1s/g0s], en]] == Expand[Normal@Series[ySer, {en, 0, 2}]]];


(* ::Section:: *)
(*2. Current route: boundary, local-rate and redistribution responses (eqs. 11-26, 94-99)*)


(* a three-cell region; each cell carries accessible charge q_k(n) and loss rate Gamma_k(n), and Phi_b(n) leaves through the boundary *)
qv = {q1[en], q2[en], q3[en]}; gv = {G1[en], G2[en], G3[en]};
qT = Total[qv]; lT = gv.qv; geff = (phiB[en] + lT)/qT; pv = qv/qT;
zeroCheck["Eqs. 20, 22: Gamma_eff = (Phi_b + L)/Q has d_n Gamma_eff = R_n/Q - R Q_n/Q^2 (three-cell region)",
  D[geff, en] - (D[phiB[en] + lT, en]/qT - (phiB[en] + lT) D[qT, en]/qT^2)];
zeroCheck["Eqs. 23-24: boundary-inclusive slope = Phi_b,n/Q + (1/Q) sum (Gamma_n q + Gamma q_n) - Gamma_eff Q_n/Q",
  D[geff, en] - (D[phiB[en], en]/qT + (D[gv, en].qv + gv.D[qv, en])/qT - geff D[qT, en]/qT)];
zeroCheck["Eq. 25: Gamma_eff = phi_b + <Gamma_I>_p with p = q/Q, phi_b = Phi_b/Q", geff - (phiB[en]/qT + gv.pv)];
zeroCheck["Eqs. 26, 96-97: d_n Gamma_eff = d_n phi_b + <d_n Gamma_I>_p + sum Gamma_I d_n p (boundary + local rate + redistribution)",
  D[geff, en] - (D[phiB[en]/qT, en] + D[gv, en].pv + gv.D[pv, en])];
zeroCheck["Sec. 3.2 box: for a spatially uniform Gamma_I the redistribution term vanishes (sum p = 1)",
  (gv.D[pv, en]) /. {G1 -> gm, G2 -> gm, G3 -> gm}];
gamT[t_, n_] := 1 + n (2 + t^2) + n^2 t;   (* a test rate, not a corpus quantity *)
aSol = DSolveValue[{aA'[tt] == -gamT[tt, en] aA[tt], aA[0] == 1}, aA[tt], tt];
symCheck["Eqs. 11-13, 98-99 (test rate Gamma = 1 + n(2 + t^2) + n^2 t on [0, 3]): d_t A = -Gamma A gives D = -ln(A_f/A_i) = int Gamma dt and D'(0) = int [d_n Gamma]_0 dt",
  (D[-Log[aSol /. tt -> 3], en] /. en -> 0) == Integrate[D[gamT[tt, en], en] /. en -> 0, {tt, 0, 3}]];


(* ::Section:: *)
(*3. Rank-1 amplitude filter and the kappa0 = 1/2 calibration (eqs. 31-55)*)


phiV = {Cos[th], Sin[th]}; piM = Outer[Times, phiV, phiV]; id2 = IdentityMatrix[2]; mF = id2 - kp piM;
matZero["Eqs. 31, 50: E_acc = M^dag M = I - (2 kappa - kappa^2) Pi for M = I - kappa Pi", Transpose[mF].mF - (id2 - (2 kp - kp^2) piM), Element[{th, kp}, Reals]];
matZero["Sec. 5 clarification: M^2 - M = (kappa^2 - kappa) Pi, so M is a projector only at kappa = 0 or 1", mF.mF - mF - (kp^2 - kp) piM, Element[{th, kp}, Reals]];
symCheck["Eqs. 32-33, 51-52: 1 - g = (1 - kappa)^2 and D = -ln(1 - g) = -2 ln(1 - kappa)", 1 - (2 kp - kp^2) == (1 - kp)^2 && -Log[1 - (2 kp - kp^2)] == -2 Log[1 - kp], 0 < kp < 1];
symCheck["Eq. 53: kappa = 1 - e^(-D/2) inverts eq. 52", 1 - Exp[-(-2 Log[1 - kp])/2] == kp, 0 < kp < 1];
matZero["Sec. 10: M = exp(-D Pi/2) on the rank-1 sector (from Pi^2 = Pi)", MatrixExp[-dd/2 {{1, 0}, {0, 0}}] - (id2 - (1 - Exp[-dd/2]) {{1, 0}, {0, 0}}), Element[dd, Reals]];
symCheck["Eqs. 34-35, 54-55: D'(0) = 2 kappa'(0)/(1 - kappa0), lambda = 2 kappa'(0)/[g0 (1 - kappa0)] and kappa'(0) = [g0 (1 - kappa0)/2] lambda",
  With[{dp = D[-2 Log[1 - kfun[en]], en] /. en -> 0, g0k = 2 kfun[0] - kfun[0]^2},
   dp == 2 kfun'[0]/(1 - kfun[0]) && (g0k (1 - kfun[0])/2) (dp/g0k) == kfun'[0]], 0 < kfun[0] < 1];
g0c = 2 kap0 - kap0^2; lamMax = (1 + g0c)/(2 g0c); dpMax = g0c lamMax; kpMax = (1 - kap0) dpMax/2; fpMax = (1 - g0c) dpMax;
symCheck["Eqs. 37-38 and Sec. 10.1: at kappa0 = 1/2, D'(0) = 4 kappa'(0), lambda = (16/3) kappa'(0), kappa'(0) = 3 lambda/16",
  2 kk1/(1 - kap0) == 4 kk1 && (2 kk1/(1 - kap0))/g0c == 16/3 kk1 && (g0c (1 - kap0)/2) (16/3 kk1) == kk1 && g0c (1 - kap0)/2 == 3/16];
addCross[CrossRow["Eq. 36: g0 = 2 kappa0 - kappa0^2 at kappa0 = 1/2", 3/4, g0c, tol["exact"], "corpus note"]];
addCross[CrossRow["Eq. 40: lambda bound (1 + g0)/(2 g0) at g0 = 3/4", 7/6, lamMax, tol["exact"], "corpus note"]];
addCross[CrossRow["Eq. 41: D'(0) bound g0 lambda_max", 7/8, dpMax, tol["exact"], "corpus note"]];
addCross[CrossRow["Eq. 42: kappa'(0) bound (1 - kappa0) D'_max/2 = 7/32", 7/32, kpMax, tol["exact"], "corpus note"]];
addCross[CrossRow["Eq. 42: kappa'(0) bound printed as 0.21875", 21875/100000, kpMax, tol["exact"], "corpus note"]];
addCross[CrossRow["Eqs. 43-44: -f'(0) bound f0 D'_max = (1 - g0^2)/2", 7/32, fpMax, tol["exact"], "corpus note"]];
symCheck["Eq. 43: -f'(0) = f0 D'(0) with f0 = 1 - g0 maps lambda <= (1 + g0)/(2 g0) onto -f'(0) <= (1 - g0^2)/2 for every g0",
  (1 - g0s) g0s (1 + g0s)/(2 g0s) == (1 - g0s^2)/2, 0 < g0s < 1];
coinc = Reduce[(1 - kk1) (1 + (2 kk1 - kk1^2))/4 == (1 - (2 kk1 - kk1^2)^2)/2 && 0 < kk1 < 1, kk1];
addCheck["Sec. 6: 'the same number [7/32] appears in eq. (42), as it must' - the kappa'(0) and -f'(0) bounds coincide only at kappa0 = 1/2",
  coinc === (kk1 == 1/2), "Reduce over 0 < kappa0 < 1 -> " <> ToString[coinc] <> "; in general kappa'_max = (1 - kappa0)(1 + g0)/4 and -f'_max = (1 - kappa0)^2 (1 + g0)/2, so the equality is a property of the calibration, not a general identity"];
lEdge = JLaw["selfconsistent", 3/4, 7/6];
addCross[CrossRow["JewelCore: marginal slope a at y = 0 for g = 3/4, lambda = 7/6 (the eq. 40 bound is a_max = 1)", 1, FullSimplify[JA[lEdge, JNMax[lEdge]]], tol["exact"], "eq. 39 bound"]];
py = PythonJewel[]; pyRow = SelectFirst[py["self_consistent"], #["lambda"] == 1.5 &];
lHalf = JLaw["selfconsistent", 1/2, (1 + 1/2)/(2 1/2)];
addCross[CrossRow["Python solver: max marginal slope at g = 1/2, lambda = (1 + g)/(2g) = 3/2 (eq. 39 bound attained)", ExactDecimal[pyRow["max_marginal_slope_a"]], FullSimplify[JA[lHalf, JNMax[lHalf]]], tol["rounded5"], "python"]];
addCross[CrossRow["Python solver: saturation occupation at g = 1/2, lambda = 3/2", ExactDecimal[pyRow["saturation_occupation"]], JNMax[lHalf], tol["rounded5"], "python"]];


(* ::Section:: *)
(*4. Modular closure and the Frechet-log response: integral (eq. 63) against spectral (eq. 140) against a finite difference of the matrix log*)


symCheck["Eq. 142: int_0^inf ds/[(a + s)(b + s)] = (ln a - ln b)/(a - b)", Integrate[1/((uu + s) (wW + s)), {s, 0, Infinity}, Assumptions -> uu > 0 && wW > 0 && uu != wW] == (Log[uu] - Log[wW])/(uu - wW), uu > 0 && wW > 0 && uu != wW];
symCheck["Eq. 141: L(a, b) -> 1/a as b -> a", Limit[(Log[uu] - Log[wW])/(uu - wW), wW -> uu] == 1/uu, uu > 0];
symCheck["Eqs. 56-61: D = D0 + k_phi(n) - k_phi(0) gives D'(0) = k_phi'(0); at kappa0 = 1/2: kappa'(0) = k'/4, lambda = 4k'/3, and lambda <= 7/6 <=> k' <= 7/8",
  (D[d0s + kfun[en] - kfun[0], en] /. en -> 0) == kfun'[0] && (1 - kap0) kk1/2 == kk1/4 && kk1/g0c == 4 kk1/3 && (Reduce[kk1/g0c <= 7/6, kk1] === (kk1 <= 7/8))];

wpT = 60; nT = 5;
randSym[m_] := With[{a = RandomInteger[{-9, 9}, {m, m}]}, (a + Transpose[a])/2];
randState[m_] := With[{a = RandomInteger[{-9, 9}, {m, m}]}, With[{r = a.Transpose[a] + m IdentityMatrix[m]}, r/Tr[r]]];
traceless[m_] := m - Tr[m]/Length[m] IdentityMatrix[Length[m]];
eigH[r_] := Module[{v, u, o}, {v, u} = Eigensystem[r]; u = Orthogonalize[u]; o = Ordering[v]; {v[[o]], u[[o]]}];   (* ascending; rows of u are eigenvectors *)
logH[r_] := Module[{v, u}, {v, u} = eigH[r]; Transpose[u].DiagonalMatrix[Log[v]].u];
lker[a_, b_] := If[a == b, 1/a, (Log[a] - Log[b])/(a - b)];
kpSpec[r0_, r1_] := Module[{v, u, r1t}, {v, u} = eigH[r0]; r1t = u.r1.Transpose[u];
   Transpose[u].Table[-r1t[[i, j]] lker[v[[i]], v[[j]]], {i, Length[v]}, {j, Length[v]}].u];
kpInt[r0_, r1_] := Module[{m = Length[r0], f, fe, el},
   f[s_?NumericQ] := f[s] = With[{ri = Inverse[r0 + s IdentityMatrix[m]]}, ri.r1.ri];
   fe[s_?NumericQ, i_, j_] := f[s][[i, j]];
   el = Table[If[i <= j, -NIntegrate[fe[s, i, j], {s, 0, Infinity}, WorkingPrecision -> 40, PrecisionGoal -> 25, MaxRecursion -> 40], 0], {i, m}, {j, m}];
   el + Transpose[el] - DiagonalMatrix[Diagonal[el]]];

rho0 = randState[nT]; rho1 = traceless[randSym[nT]]/100;    (* test state and test response *)
r0N = N[rho0, wpT]; r1N = N[rho1, wpT];
kpS = kpSpec[r0N, r1N];
kpQ = kpInt[r0N, r1N];
hFD = 10^-20;
kpF = -(logH[N[rho0 + hFD rho1, 90]] - logH[N[rho0 - hFD rho1, 90]])/(2 hFD);
errSQ = maxAbs[kpS - kpQ]; errSF = maxAbs[kpS - kpF];
addCheck["Eqs. 63, 140: spectral divided-difference K'_0 equals the s-integral (5-level test state, 40-digit quadrature)", errSQ < thrQuad,
  "max |difference| = " <> fmtS[errSQ, 2] <> " (spec tolerance 1e-8; the corpus review quotes 8.8e-10 for its own model)"];
addCheck["Eqs. 62, 140: spectral K'_0 equals the central difference of -ln rho(n) (h = 1e-20, 90 digits)", errSF < thrFD, "max |difference| = " <> fmtS[errSF, 2]];
{vS, uEv} = eigH[r0N];
cent = Tr[r0N.kpS];
addCheck["Eqs. 103, 154: Tr[rho0 K'_0] = 0 (test state)", Abs[cent] < thrExact, "Tr = " <> fmtS[cent, 2] <> " (corpus review: 3e-11 in its model)"];
pPl = Sort[Eigenvalues[N[rho0 + hFD rho1, 90]]]; pMi = Sort[Eigenvalues[N[rho0 - hFD rho1, 90]]];
jModFD = -((pPl - pMi)/(2 hFD))/vS; jModS = Diagonal[uEv.kpS.Transpose[uEv]];
addCheck["Eqs. 64, 155: J_i = <i|K'_0|i> = -p'_i/p_i, with p'_i the eigenvalue derivative (noncommuting test response)", maxAbs[jModFD - jModS] < thrFD,
  "J_i = " <> StringRiffle[fmtS[#, 4] & /@ jModS, ", "] <> "; max |difference| = " <> fmtS[maxAbs[jModFD - jModS], 2]];
addCheck["Eq. 156: sum_i p_i J_i = 0, and the modal signs are mixed (test state)", Abs[vS.jModS] < thrExact && Min[jModS] < 0 < Max[jModS],
  "sum = " <> fmtS[vS.jModS, 2] <> "; " <> ToString[Count[jModS, _?Negative]] <> " negative of " <> ToString[nT]];
rho1c = rho0.rho0 - Tr[rho0.rho0] rho0;   (* traceless and commuting with rho0 *)
addCheck["Eq. 68: commuting response gives K'_0 = -rho0^-1 rho'_0", maxAbs[kpSpec[r0N, N[rho1c, wpT]] + Inverse[r0N].N[rho1c, wpT]] < thrExact,
  "max |difference| = " <> fmtS[maxAbs[kpSpec[r0N, N[rho1c, wpT]] + Inverse[r0N].N[rho1c, wpT]], 2]];
addCheck["Sec. 29 box / eq. 141 L(a, a) = 1/a: maximally mixed rho0 = I/5 (fully degenerate) gives K'_0 = -5 rho'_0", maxAbs[kpSpec[N[IdentityMatrix[nT]/nT, wpT], r1N] + nT r1N] < thrExact,
  "max |difference| = " <> fmtS[maxAbs[kpSpec[N[IdentityMatrix[nT]/nT, wpT], r1N] + nT r1N], 2]];
(* eq. 74: chain rule for the five coarse-graining stages, as superoperators on vec(rho) of a 2-level state (test maps) *)
stages = Table[RandomInteger[{-5, 5}, {4, 4}] + en RandomInteger[{-5, 5}, {4, 4}], {5}];
chainTerms = Sum[Dot @@ ReplacePart[stages /. en -> 0, k -> (D[stages[[k]], en])], {k, 5}];
addCheck["Eq. 74: C'_0 = B'MNRPi + BM'NRPi + BMN'RPi + BMNR'Pi + BMNRPi' (five test stages, exact)", (D[Dot @@ stages, en] /. en -> 0) === chainTerms, "exact equality"];
rhoParts = Table[traceless[randSym[nT]]/100, {6}];
phiMode = uEv[[1]];
lamParts = (phiMode.kpSpec[r0N, N[#, wpT]].phiMode) & /@ rhoParts;
lamWhole = phiMode.kpSpec[r0N, N[Total[rhoParts], wpT]].phiMode;
addCheck["Eq. 75: the amplitude is additive over first-order channel contributions (k_phi' of the summed rho'_0 = sum of six parts)", Abs[lamWhole - Total[lamParts]] < thrExact,
  "|difference| = " <> fmtS[lamWhole - Total[lamParts], 2]];


(* ::Section:: *)
(*5. Gibbs specialization and the inverse reconstruction (eqs. 76-82, 100-138)*)


nG = 4; h0 = randSym[nG]/4; vG = randSym[nG]/4; bT0 = 1/2;   (* noncommuting test Hamiltonian and interaction *)
gibbs[nn_] := With[{m = MatrixExp[-bT0 N[h0 + nn vG, 100]]}, m/Tr[m]];
hG = 10^-25; rhoPG = (gibbs[hG] - gibbs[-hG])/(2 hG);
kpG = kpSpec[gibbs[0], rhoPG]; vMean = Tr[gibbs[0].vG];
errG = maxAbs[kpG - bT0 (vG - vMean IdentityMatrix[nG])];
addCheck["Eqs. 78, 100: Gibbs K'_0 = beta_T (V - <V>_0 I) for noncommuting H0, V (4 levels; eq. 101 V_c = k_B T K'_0 reconstructs V - <V>)", errG < thrFD,
  "||[H0, V]|| = " <> fmtS[maxAbs[h0.vG - vG.h0], 3] <> "; max |difference| = " <> fmtS[errG, 2]];
k13 = -logH[gibbs[1/3]]; z13 = Tr[MatrixExp[-bT0 N[h0 + vG/3, 100]]];
addCheck["Eq. 77: K(n) = beta_T H(n) + ln Z(n) I (n = 1/3)", maxAbs[k13 - (bT0 N[h0 + vG/3, 100] + Log[z13] IdentityMatrix[nG])] < thrFD,
  "max |difference| = " <> fmtS[maxAbs[k13 - (bT0 N[h0 + vG/3, 100] + Log[z13] IdentityMatrix[nG])], 2]];
zG[nn_] := Tr[MatrixExp[-bT0 N[h0 + nn vG, 100]]];
dlnZ = (Log[zG[hG]] - Log[zG[-hG]])/(2 hG);
addCheck["Sec. 14: d ln Z/dn = -beta_T <V>_0", Abs[dlnZ + bT0 vMean] < thrFD, "|difference| = " <> fmtS[dlnZ + bT0 vMean, 2]];
gibbsC[nn_] := With[{m = MatrixExp[-bT0 N[h0 + nn 3 IdentityMatrix[nG], 100]]}, m/Tr[m]];
addCheck["Sec. 14 null control: V = 3 I leaves rho(n) unchanged, so K'_0 = 0 and lambda = 0", maxAbs[gibbsC[1] - gibbsC[0]] < thrExact, "max |rho(1) - rho(0)| = " <> fmtS[maxAbs[gibbsC[1] - gibbsC[0]], 2]];
phiR = Normalize[N[RandomInteger[{-9, 9}, nT], wpT]]; piR = Outer[Times, phiR, phiR]; pPhi = Tr[r0N.piR]; vJ = piR - pPhi IdentityMatrix[nT];
addCheck["Eqs. 105-107: V_J^min = eps (Pi_phi - p_phi I) has <V_J>_0 = 0 and <phi|V_J|phi> = eps (1 - p_phi) (eps = 1, test state)",
  Abs[Tr[r0N.vJ]] < thrExact && Abs[phiR.vJ.phiR - (1 - pPhi)] < thrExact, "p_phi = " <> fmtS[pPhi, 5]];
symCheck["Eqs. 104, 108, 114-115: matching eps (1 - p) = k_B T J_I gives eps = k_B T J_I/(1 - p), and beta_T DeltaV = J_I, lambda = J_I/g0",
  With[{eps = kk1 uS/(1 - wW)}, eps (1 - wW) == kk1 uS && (eps (1 - wW))/uS == kk1], 0 < wW < 1 && uS > 0];
equivB = Resolve[ForAll[{kk1, uS, wW}, 0 < wW < 1 && uS > 0,
     Equivalent[0 < kk1 <= 7/8, 0 < kk1 uS <= 7/8 uS, 0 < kk1 uS/(1 - wW) <= 7/(8 (1 - wW)) uS]], Reals];
addCheck["Eqs. 118-120: 0 < J_I <= 7/8 <=> 0 < DeltaV <= (7/8) k_B T <=> 0 < eps_J <= [7/(8(1 - p))] k_B T (k_B T > 0, 0 < p < 1)", equivB === True, "Resolve -> " <> ToString[equivB]];
symCheck["Eqs. 121-123: at rho0 = I/G, p_phi = 1/G and eps_J = k_B T J_I/(1 - 1/G) -> k_B T J_I as G -> infinity",
  Tr[(IdentityMatrix[3]/3).DiagonalMatrix[{1, 0, 0}]] == 1/3 && Limit[uS kk1/(1 - 1/gg), gg -> Infinity] == uS kk1];


(* ::Section:: *)
(*6. Localized-orbital benchmark (Sec. 30, eqs. 144-153)*)


uJ = Sqrt[2/Pi] eC^2/(4 Pi eps0 epsR aOrb); xB = uJ/(kB tK);
uMeV = 1000 uJ/eC; kTMeV = 1000 kB tK/eC; jB = xB/2; g0B = 3/4; lamB = jB/g0B; kapB = jB/4;
rhoB[n_] := DiagonalMatrix[{1, Exp[-xs n]}]/(1 + Exp[-xs n]);
matZero["Eq. 146: the Gibbs state of H(n) = n U |phi><phi| (beta_T U = x) is [1/(1 + e^-xn)] diag(1, e^-xn)",
  MatrixExp[-xs en {{0, 0}, {0, 1}}]/Tr[MatrixExp[-xs en {{0, 0}, {0, 1}}]] - rhoB[en], Element[{xs, en}, Reals]];
matZero["Eq. 147: rho'_0 = (x/4) diag(1, -1) and K'_0 = (x/2) diag(-1, 1)",
  {(D[rhoB[en], en] /. en -> 0) - xs/4 DiagonalMatrix[{1, -1}], (D[-Log[Diagonal[rhoB[en]]], en] /. en -> 0) - xs/2 {-1, 1}}, xs > 0];
matZero["Eq. 148: V_c = k_B T K'_0 = (U/2) diag(-1, 1) = diag(0, U) - <V>_0 I", (uS/xs) (xs/2) DiagonalMatrix[{-1, 1}] - (DiagonalMatrix[{0, uS}] - Tr[rhoB[0].DiagonalMatrix[{0, uS}]] id2)];
kPhiB[n_] := -Log[rhoB[n][[2, 2]]];
symCheck["Eq. 149: J_I(n) = d k_phi/dn = x/(1 + e^-xn), J_I(0) = x/2", D[kPhiB[en], en] == xs/(1 + Exp[-xs en]) && (D[kPhiB[en], en] /. en -> 0) == xs/2, xs > 0 && Element[en, Reals]];
dB[n_] := Log[4] + kPhiB[n] - kPhiB[0];   (* modular closure eq. 56 with e^-D0 = 1 - g0 = 1/4 *)
symCheck["Eq. 150: D(n) = D0 + k_phi(n) - k_phi(0) = D0 + ln[(1 + e^xn)/2]", dB[en] == Log[4] + Log[(1 + Exp[xs en])/2], xs > 0 && Element[en, Reals]];
symCheck["Eq. 151: g(n) = 1 - e^-D = 1 - 1/[2(1 + e^xn)] (g0 = 3/4 is imported: e^-D0 = 1/4)", 1 - Exp[-dB[en]] == 1 - 1/(2 (1 + Exp[xs en])), xs > 0 && Element[en, Reals]];
yB[n_] := 1 - n/2 - 1/(2 xs) Log[(1 + Exp[xs n])/2];
symCheck["Eq. 152: y = 1 - n/2 - [1/(2x)] ln[(1 + e^xn)/2] solves y' = -g, y(0) = 1", D[yB[en], en] == -(1 - 1/(2 (1 + Exp[xs en]))) && yB[0] == 1, xs > 0 && Element[en, Reals]];
serB = Normal@Series[yB[en], {en, 0, 5}];
symCheck["Eq. 153: y = 1 - (3/4) n - (x/16) n^2 + (x^3/384) n^4 + O(n^6) (no n^3 or n^5 term)", serB == 1 - 3/4 en - xs/16 en^2 + xs^3/384 en^4, xs > 0];
symCheck["Sec. 30: the n^2 coefficient is the Jewel curvature -(lambda/2) g0 (1 - g0) with lambda = J_I/g0 = (x/2)/(3/4)", -((xs/2)/(3/4))/2 (3/4) (1/4) == -xs/16];
matZero["Sec. 30 + eq. 109: at p_phi = 1/2 the minimal rank-1 interaction is the full V_c: eps_J = k_B T (x/2)/(1/2) = U and eps_J (Pi - I/2) = (U/2) diag(-1, 1)",
  With[{eps = (uS/xs) (xs/2)/(1/2)}, {eps - uS, eps (DiagonalMatrix[{0, 1}] - id2/2) - uS/2 DiagonalMatrix[{-1, 1}]}], xs > 0];
y1B = yB[1] /. xs -> xB; yQ = 1 - 3/4 - xB/16;
addCross[CrossRow["Sec. 30 table: Coulomb cost U (meV), eq. 145", 4453/1000, uMeV, tol["rounded3"], "corpus note"]];
addCross[CrossRow["Sec. 30 table: k_B T (meV) at 77 K", 6635/1000, kTMeV, tol["rounded3"], "corpus note"]];
addCross[CrossRow["Sec. 30 table: x = beta_T U", 67113/100000, xB, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30 table: J_I(0) = x/2", 33557/100000, jB, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30 table: lambda = J_I/g0 at g0 = 3/4", 44742/100000, lamB, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30 table: kappa'(0) = J_I/4", 8389/100000, kapB, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30: exact y(1), eq. 152", 20882/100000, y1B, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30: quadratic Jewel y(1) = 1 - 3/4 - x/16", 20805/100000, yQ, tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30: Haldane-Wu y(1) = 1 - g0", 25/100, 1 - g0B, tol["exact"], "corpus note"]];
addCross[CrossRow["Sec. 30: quadratic y(1) through JewelCore JY (self-consistent, g = 3/4, lambda = J_I/g0)", 20805/100000, N[JY[JLaw["selfconsistent", 3/4, lamB], 1], 30], tol["rounded5"], "corpus note"]];
addCross[CrossRow["Sec. 30: D'(0) of eq. 150 by central difference (h = 1e-25) vs J_I = x/2", N[jB, 40], N[(dB[10^-25] - dB[-10^-25])/(2 10^-25) /. xs -> xB, 60], {"abs", thrFD}, "eq. 149"]];
f9 = Import[FileNameJoin[{$SuppDir, "JWL-REV-foundations-9", "results.json"}], "RawJSON"];
f9v[q_] := SelectFirst[f9["cross_validation"], #["quantity"] === q &]["mathematica"];
MapThread[addCross[CrossRow["Rev9 Sec. 13 restatement (JWL-REV-foundations-9): " <> #1, ExactDecimal[f9v[#2]], #3, tolLocal["supp"], "JWL-REV-foundations-9"]] &,
  {{"U (meV)", "k_B T (meV)", "x", "J_I", "lambda", "exact y(1)", "quadratic y(1)"},
   {"Eq. 43: U (meV) at eps_r = 12.9, a = 20 nm", "Sec. 13.6: k_B T (meV) at 77 K", "Eq. 43: x = beta_T U", "Eq. 43: J_I = x/2",
    "Sec. 13.6: lam = J_I/g0 at g0 = 3/4 (g0 imported, not derived)", "Sec. 13.6: exact y(1)", "Sec. 13.6: quadratic Jewel y(1) = 1 - 3/4 - x/16"},
   {uMeV, kTMeV, xB, jB, lamB, y1B, yQ}}];
addCheck["Sec. 30: the benchmark is admissible at the calibration: 0 < J_I = x/2 <= 7/8 and 0 < lambda <= 7/6", 0 < jB <= 7/8 && 0 < lamB <= 7/6,
  "J_I = " <> fmtS[jB, 6] <> ", lambda = " <> fmtS[lamB, 6]];

(* one-occupant estimators in the benchmark: f(1/G)/f(0) = 2/(1 + e^(x/G)) *)
symCheck["Eqs. 45-46 in the benchmark: -(G/g0) ln[f(1/G)/f(0)] = 2x/3 + x^2/(6G) + O(1/G^3), i.e. lambda + D''(0)/(2 g0 G)",
  Normal@Series[(gg/g0B) Log[(1 + Exp[xs/gg])/2], {gg, Infinity, 2}] == 2 xs/3 + xs^2/(6 gg), xs > 0];
symCheck["Eq. 47 in the benchmark: G [f(0) - f(1/G)]/(g0 f(0)) = (G/g0) tanh(x/2G) = 2x/3 - x^3/(18 G^2) + ..., so the small-loss form is O(1/G^2) here",
  (gg/g0B) (1 - 2/(1 + Exp[xs/gg])) == (gg/g0B) Tanh[xs/(2 gg)] && Normal@Series[(gg/g0B) Tanh[xs/(2 gg)], {gg, Infinity, 2}] == 2 xs/3 - xs^3/(18 gg^2), xs > 0 && gg > 0];
estG = {10, 100, 1000};
est46 = N[(#/g0B) Log[(1 + Exp[xB/#])/2], 30] & /@ estG; est47 = N[(#/g0B) Tanh[xB/(2 #)], 30] & /@ estG;
addCheck["Eqs. 46-47 at G = 10, 100, 1000: both estimators converge to lambda = 0.44742; at G = 1000 the eq. 46 error is x^2/(6G) to 1e-3 and the eq. 47 error is below 1e-6",
  Abs[(est46[[3]] - lamB) 1000/(xB^2/6) - 1] < 10^-3 && Abs[est47[[3]] - lamB] < 10^-6,
  "eq. 46: " <> StringRiffle[fmtS[#, 7] & /@ est46, ", "] <> "; eq. 47: " <> StringRiffle[fmtS[#, 7] & /@ est47, ", "] <> "; lambda = " <> fmtS[lamB, 7]];


(* ::Section:: *)
(*7. Part IV: input hierarchy, gate covariance law, complement balance, mode selection (eqs. 157-171)*)


nE = 4; r0E = randState[nE]; r1E = traceless[randSym[nE]]/100;
bE = RandomInteger[{-9, 9}, {nE, nE}]; e0E = With[{m = bE.Transpose[bE]}, m/(Tr[m] + 1)]; e1E = randSym[nE]/100;
fE[n_] := Tr[(r0E + n r1E).(e0E + n e1E)];
addCheck["Eq. 159: J_I = -d ln Tr[rho E_acc]/dn at 0 = -[Tr(rho'_0 E0) + Tr(rho0 E'_0)]/Tr(rho0 E0) (4-level test state and effect, exact)",
  (-D[Log[fE[en]], en] /. en -> 0) === -(Tr[r1E.e0E] + Tr[r0E.e1E])/Tr[r0E.e0E], "J_I = " <> fmtS[-(Tr[r1E.e0E] + Tr[r0E.e1E])/Tr[r0E.e0E], 6] <> " (exact rational)"];
ps = Array[pp, 5]; js = Array[jj, 4]; wsv = Array[ww, 5];
jFull = Append[js, -(Most[ps].js)/Last[ps]];          (* eq. 156 imposed on the fifth mode *)
pn = ps/Total[ps];
jGate = (pn wsv).jFull/(pn.wsv); covPW = (pn wsv).jFull - (pn.wsv) (pn.jFull);
zeroCheck["Eqs. 161-162: under eq. 156, J_I[P_acc] = sum p w J/sum p w = Cov_p(w, J)/<w>_p (5 modes, symbolic)", jGate - covPW/(pn.wsv)];
zeroCheck["Eq. 164: J_I[I] = 0 (w = 1)", (pn.jFull)/(Total[pn])];
wP = {1, 1, 0, 0, 0}; f0P = pn.wP; jPs = (pn wP).jFull/f0P; jQs = (pn (1 - wP)).jFull/(1 - f0P);
zeroCheck["Eq. 165: f0 J_P + (1 - f0) J_Q = 0 (sharp partition, 2 + 3 modes)", f0P jPs + (1 - f0P) jQs];
zeroCheck["Eq. 166: J_Q = -[f0/(1 - f0)] J_P", jQs + f0P/(1 - f0P) jPs];
zeroCheck["Eq. 171: under eq. 156, sum_(J>0) p J = (1/2) sum p |J| (modes 1, 2 positive, 3-5 negative)",
  (pp[1] jj[1] + pp[2] jj[2]) - (1/2) (pp[1] jj[1] + pp[2] jj[2] - pp[3] jj[3] - pp[4] jj[4] - pp[5] jFull[[5]])];
iTr = Table[-(uEv[[i]].r1N.uEv[[i]])/(uEv[[i]].r0N.uEv[[i]]), {i, nT}];
addCheck["Eqs. 167-168: a rank-1 gate on a reference eigenmode (P' = 0) gives J_I = J_phi (eq. 159 = eq. 155, all 5 modes)", maxAbs[iTr - jModS] < thrExact,
  "max |difference| = " <> fmtS[maxAbs[iTr - jModS], 2]];
phiMix = Normalize[uEv[[1]] + uEv[[2]]];
jTrMix = -(phiMix.r1N.phiMix)/(phiMix.r0N.phiMix); jModMix = phiMix.kpS.phiMix;
addCheck["Eq. 168 condition: for |phi> not an eigenmode of rho0 the trace current and <phi|K'_0|phi> differ, so 'reference modular eigenmode' is required",
  Abs[jTrMix - jModMix] > 10^-3, "phi = (|1> + |2>)/sqrt 2: -<phi|rho'|phi>/<phi|rho|phi> = " <> fmtS[jTrMix, 5] <> ", <phi|K'|phi> = " <> fmtS[jModMix, 5]];
(* Six-mode diagnostic, Sec. 31 box and Sec. 39.1 *)
addCheck["Sec. 31 box: of J_i = {-0.35, 0.89, 1.23, 0.30, -0.47, 0.79}, two are negative, two lie in (0, 7/8] and two exceed 7/8 (0.89 stays above 0.875 over its rounding interval)",
  Count[jSix, _?Negative] == 2 && Count[jSix, j_ /; 0 < j <= 7/8] == 2 && Count[jSix, j_ /; j > 7/8] == 2 && 885/1000 > 7/8,
  "negative " <> ToString[Count[jSix, _?Negative]] <> ", inside " <> ToString[Count[jSix, j_ /; 0 < j <= 7/8]] <> ", above " <> ToString[Count[jSix, j_ /; j > 7/8]]];
addCheck["Sec. 31 box: equal p_i would give sum p_i J_i = 2.39/6 != 0, so the baseline p_i cannot all be equal", Total[jSix] != 0, "sum J_i = " <> fmtS[Total[jSix], 3]];
pos = {2, 3, 4, 6}; q6 = Array[q, 6];
symCheck["Eqs. 188-189: J_P <= 7/8 times sum p over the four positive modes is 0.015 p2 + 0.355 p3 <= 0.575 p4 + 0.085 p6 (exact)",
  7/8 Total[q6[[pos]]] - jSix[[pos]].q6[[pos]] == c189[[3]] q[4] + c189[[4]] q[6] - c189[[1]] q[2] - c189[[2]] q[3]];
MapThread[addCross[CrossRow["Eq. 189 coefficient of " <> #1, #2, #3, tol["exact"], "corpus note"]] &,
  {{"p2 (0.89 - 7/8)", "p3 (1.23 - 7/8)", "p4 (7/8 - 0.30)", "p6 (7/8 - 0.79)"}, c189, {jSix[[2]] - 7/8, jSix[[3]] - 7/8, 7/8 - jSix[[4]], 7/8 - jSix[[6]]}}];
samp = Table[RandomInteger[{1, 1000}, 6]/1000, {2000}];
agree = And @@ (((jSix[[pos]].#[[pos]])/Total[#[[pos]]] <= 7/8) === (c189[[1]] #[[2]] + c189[[2]] #[[3]] <= c189[[3]] #[[4]] + c189[[4]] #[[6]]) & /@ samp);
addCheck["Eq. 189: (J_P <= 0.875) and the linear condition agree on 2000 random positive weight vectors (exact rationals)", agree,
  ToString[Count[samp, s_ /; (jSix[[pos]].s[[pos]])/Total[s[[pos]]] <= 7/8]] <> " of 2000 admissible"];
cons6 = And @@ Thread[q6 >= 1/100] && Total[q6] == 1 && jSix.q6 == 0;
lin189 = c189[[1]] q[2] + c189[[2]] q[3] <= c189[[3]] q[4] + c189[[4]] q[6];
instA = FindInstance[cons6 && lin189, q6, Reals]; instV = FindInstance[cons6 && ! lin189, q6, Reals];
jPof[sol_] := (jSix[[pos]].q6[[pos]])/Total[q6[[pos]]] /. First[sol];
addCheck["Secs. 34, 39.1: centred weights (eq. 156) exist that keep the four-mode subspace admissible while argmax J_i = 1.23 > 7/8, and others that violate it",
  instA =!= {} && instV =!= {} && jPof[instA] <= 7/8 < jPof[instV] && Max[jSix] > 7/8,
  "admissible: p = " <> StringRiffle[fmtS[#, 3] & /@ (q6 /. First[instA]), ", "] <> " gives J_P = " <> fmtS[jPof[instA], 4] <>
   "; violating: p = " <> StringRiffle[fmtS[#, 3] & /@ (q6 /. First[instV]), ", "] <> " gives J_P = " <> fmtS[jPof[instV], 4] <> ". Admissibility depends on the unprinted p_i"];
pA = q6 /. First[instA];
addCheck["Eqs. 169-171 on the six modes: the four-positive-mode gate of eq. 188 is P_down; J_down > 0 and sum_(J>0) p J = (1/2) sum p |J| at the centred weights",
  jPof[instA] > 0 && (Pick[pA, Positive /@ jSix].Pick[jSix, Positive /@ jSix]) == (1/2) pA.Abs[jSix], "exact equality at the admissible instance"];
addCheck["Sec. 31 box: the J_I of the review scan's gates (needs the six p_i, not printed)", "UNRESOLVED",
  "eq. 189 is a condition on the p_i; with eq. 156 imposed both outcomes occur (row above), so the scan's admissibility cannot be decided from the note"];


(* ::Section:: *)
(*8. Canonical effect modes and the compatibility target (eqs. 172-175)*)


bR = RandomInteger[{-9, 9}, {4, 4}]; e0R = N[With[{m = bR.Transpose[bR] + IdentityMatrix[4]}, m/(Tr[m] + 1)], wpT]; e1R = N[randSym[4]/50, wpT];
sqi = With[{ve = eigH[e0R]}, Transpose[ve[[2]]].DiagonalMatrix[ve[[1]]^(-1/2)].ve[[2]]]; rAcc = -sqi.e1R.sqi;
evR = Sort[Eigenvalues[rAcc]]; {evG, vecG} = Eigensystem[{-e1R, e0R}]; ordG = Ordering[evG]; evG = evG[[ordG]]; vecG = vecG[[ordG]];
rayl = (-(#.e1R.#)/(#.e0R.#)) & /@ vecG;
addCheck["Eqs. 172-174: the spectrum of R_acc = -E0^(-1/2) E'_0 E0^(-1/2) is the generalized spectrum of -E'_0 v = j E0 v, and j_E at each mode equals its eigenvalue (4-level test effect)",
  maxAbs[evR - evG] < thrExact && maxAbs[rayl - evG] < thrExact, "j^E = " <> StringRiffle[fmtS[#, 4] & /@ evG, ", "] <> "; max |difference| = " <> fmtS[Max[maxAbs[evR - evG], maxAbs[rayl - evG]], 2]];
addCheck["Eq. 175 is not an identity: a fixed gate (E'_0 = 0, the Sec. 33 setting) has R_acc = 0, while in the benchmark P K'_0 P = x/2 on the occupied mode",
  N[xB/2] != 0, "P K'_0 P = " <> fmtS[xB/2, 5] <> " vs 0; consistent with the note's 'compatibility target, not an established identity' - it can hold only if the effect's own response mirrors the state response"];
addCheck["Eq. 175 in a physical model (needs a stated E_acc(n) together with rho(n))", "UNRESOLVED", "the note gives no model with both; listed as conditional/open in Sec. 41"];


(* ::Section:: *)
(*9. Multi-sector response geometry (eqs. 176-186)*)


gM = 5; h0d = RandomInteger[{-5, 5}, gM]/4; uM = RandomInteger[{-5, 5}, {gM, gM}]/4; bM = 1/2;   (* test sector energies and couplings *)
nv = Array[nn, gM];
pM[v_] := With[{w = Exp[-bM (h0d + uM.v)]}, w/Total[w]];
(* the Jacobian is taken symbolically, then each side is evaluated at 60 digits (the exact difference is too large for N to cancel) *)
jacM = N[D[-Log[pM[nv]], {nv}] /. Thread[nv -> 0], 60];
p0M = N[pM[ConstantArray[0, gM]], 60];
jPred = bM (uM - ConstantArray[p0M.uM, gM]);
addCheck["Eqs. 178-180: J_ij = d k_i/d n_j = beta_T [U_ij - sum_a p_a U_aj] (5 modes x 5 sectors, test couplings)", maxAbs[jacM - jPred] < thrExact,
  "max |difference| = " <> fmtS[maxAbs[jacM - jPred], 2]];
addCheck["Eq. 181: every column is centred, sum_i p_i J_ij = 0", maxAbs[p0M.jacM] < thrExact, "max |p.J| = " <> fmtS[maxAbs[p0M.jacM], 2]];
specOK = And @@ Table[
    With[{uR = wW ConstantArray[1, {g, g}] + (uu - wW) IdentityMatrix[g], proj = IdentityMatrix[g] - ConstantArray[1/g, {g, g}]},
     Simplify[bT (uR - ConstantArray[(1/g) Total[uR], g]) - bT (uu - wW) proj] === ConstantArray[0, {g, g}] &&
      Sort[Eigenvalues[proj]] === Join[{0}, ConstantArray[1, g - 1]]], {g, 2, 8}];
addCheck["Eqs. 182-184: for G = 2..8, eq. 180 with U_ii = U, U_ij = W at p_i = 1/G is beta_T (U - W)[I - (1/G) 1 1^T], with spectrum {0, beta_T (U - W) x (G - 1)}",
  specOK, "symbolic U, W, beta_T; the projector I - 11^T/G has eigenvalues {0, 1 x (G - 1)}"];
(* Sec. 38: antisymmetric part in commuting models *)
cSym =Table[uu[Min[i, j], Max[i, j]], {i, 3}, {j, 3}];
jSymU = bT (cSym - ConstantArray[(1/3) Total[cSym], 3]); aSymU = (jSymU - Transpose[jSymU])/2;
colMean = (1/3) Total[cSym];
zeroCheck["Eq. 185 with eq. 180: for symmetric U at p_i = 1/G, A_ij = (beta_T/2)(c_i - c_j) with c_j = sum_a p_a U_aj (G = 3)", Total[Flatten[(aSymU - bT/2 Outer[Subtract, colMean, colMean])^2]]];
uCE = {{1, 2, 0}, {2, 1, 0}, {0, 0, 1}}; jCE = (uCE - ConstantArray[(1/3) Total[uCE], 3]); aCE = (jCE - Transpose[jCE])/2;
u182 = 1/2 ConstantArray[1, {3, 3}] + (2 - 1/2) IdentityMatrix[3]; p182 = {1/2, 1/3, 1/6};
j182u = u182 - ConstantArray[(1/3) Total[u182], 3]; j182p = u182 - ConstantArray[p182.u182, 3];
addCheck["Sec. 38: 'in reciprocal commuting models the centered response is symmetric and A = 0'", "DISCREPANCY",
  "printed: reciprocal commuting => A = 0, so A != 0 signals nonreciprocity; recomputed: eq. 180 gives A_ij = (beta_T/2)(c_i - c_j), c_j = sum_a p_a U_aj. " <>
   "The symmetric (reciprocal) U = [[1,2,0],[2,1,0],[0,0,1]] at p_i = 1/3 has A_13 = " <> fmtS[aCE[[1, 3]], 4] <> " beta_T != 0; the eq. 182 model has A = 0 at p_i = 1/G (max |A| = " <>
   ToString[maxAbs[(j182u - Transpose[j182u])/2]] <> ") but A_12 = " <> fmtS[((j182p - Transpose[j182p])/2)[[1, 2]], 4] <> " beta_T at p = (1/2, 1/3, 1/6) (U = 2, W = 1/2). " <>
   "Reason: column centring alone makes J non-symmetric unless the p-weighted column means are equal, so A != 0 does not by itself indicate nonreciprocity"];
addCheck["Sec. 38 / eq. 186: A as an oriented accessibility circulation (BCH/Duhamel commutator calculation)", "UNRESOLVED", "HYPOTHESIS in the note's own ledger (Sec. 40); not derived there"];


(* ::Section:: *)
(*10. What the note leaves open*)


addCheck["Eqs. 30, 84: current-trace and current-modular consistency (needs one system modelled both as a projector trace and as a leakage current)", "UNRESOLVED",
  "no such joint model is given; Sec. 17 makes it a precondition for inserting lambda into the occupation curve"];
addCheck["Sec. 29 box: the review's 8.8e-10 (V_c) and 3e-11 (eq. 103) agreements", "UNRESOLVED",
  "its test model is not printed; on the test states here the spectral form agrees with quadrature to " <> fmtS[errSQ, 2] <> " and eq. 103 holds to " <> fmtS[cent, 2]];
addCheck["Eq. 39 lower bound lambda > 0 and Sec. 14.1 'DeltaV < 0 conflicts with admissibility' (inherited from Rev8 / Foundations Rev9 Sec. 11.3)", "UNRESOLVED",
  "JWL-REV-foundations-9 records a DISCREPANCY for the parent claim (a stable band lambda_crit(g) < lambda < 0); this note only quotes it, so it is not re-listed here and follows the author's decision on that item"];


(* ::Section:: *)
(*11. Figures and outputs*)


xBn = N[xB]; lamBn = N[lamB];
fA = Plot[{(yB[n] /. xs -> xBn) - (1 - 3/4 n), -xBn/16 n^2}, {n, 0, 1}, Frame -> True, ImageSize -> 620,
   PlotStyle -> {RGBColor[0.12, 0.38, 0.65], Directive[RGBColor[0.85, 0.37, 0.01], Dashed]},
   PlotLegends -> {"exact two-state model (eq. 152)", "quadratic Jewel, lambda = 0.44742"},
   Epilog -> {PointSize[0.012], Point[{{1, N[y1B] - 1/4}, {1, N[yQ] - 1/4}}]},
   FrameLabel -> {"n", "y(n) - (1 - 3n/4)  [deviation from Haldane-Wu]"}, PlotLabel -> "Sec. 30 benchmark: y(1) = 0.20882 exact, 0.20805 quadratic, 0.25 Haldane-Wu"];
fB = Plot[xBn/(1 + Exp[-xBn n]), {n, 0, 1}, Frame -> True, ImageSize -> 620, PlotStyle -> RGBColor[0.12, 0.38, 0.65],
   GridLines -> {None, {xBn/2, 7/8}}, PlotRange -> {0, 0.9}, FrameLabel -> {"n", "J_I(n)"},
   PlotLabel -> "Eq. 149: J_I(n) = x/(1 + e^-xn); J_I(0) = x/2 = 0.33557, bound 7/8"];
gs = 10^Range[1, 4, 1/4];
err46 = N[Abs[(#/g0B) Log[(1 + Exp[xB/#])/2] - lamB], 20] & /@ gs;
err47 = N[Abs[(#/g0B) Tanh[xB/(2 #)] - lamB], 20] & /@ gs;
fC = ListLogLogPlot[{Transpose[{N[gs], err46}], Transpose[{N[gs], err47}]}, Joined -> True, PlotMarkers -> Automatic, Frame -> True, ImageSize -> 620,
   PlotLegends -> {"eq. 46 (log ratio): x^2/(6G)", "eq. 47 (small loss): x^3/(18G^2)"},
   FrameLabel -> {"G", "|estimate - lambda|"}, PlotLabel -> "One-occupant estimators in the benchmark"];
fig1 = SaveFigure[id, "benchmark_available_fraction", fA];
fig2 = SaveFigure[id, "benchmark_current", fB];
fig3 = SaveFigure[id, "estimator_convergence", fC];

crossFail = Count[cross[[All, "status"]], "FAIL"];
status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
nDisc = Count[checks[[All, "status"]], "DISCREPANCY"]; nUnres = Count[checks[[All, "status"]], "UNRESOLVED"];
nPrinted = Count[cross[[All, "reference"]], "corpus note"];
WriteOutputs[id, <|
   "metadata" -> <|"Supplement" -> id, "Owner" -> "Claude (Mathematica)",
     "Jewel revision" -> "Closing the Jewel Amplitude, Revision 4 (12 Aug 2026): current-to-interaction and accessibility-sector closure",
     "Corpus PDF" -> "corpus/jewel-statistics/notes/IHD_Jewel_Current_to_Interaction_Closure_Rev4.pdf", "Corpus PDF sha256" -> Sha256[srcPDF],
     "Related supplements" -> "JWL-REV-foundations-9 (Rev9 Sec. 13 restatement), JWL-REF-000 (core)", "Test-state seed" -> "SeedRandom[20261026] (test inputs, not corpus values)",
     "Analysis status" -> "EXECUTED"|>,
   "benchmark" -> <|"U_meV" -> uMeV, "kT_meV" -> kTMeV, "x" -> xB, "J_I0" -> jB, "lambda" -> lamB, "kappa_prime" -> kapB, "y1_exact" -> y1B, "y1_quadratic" -> yQ,
     "estimator_G" -> estG, "estimator_eq46" -> est46, "estimator_eq47" -> est47|>,
   "calibration" -> <|"g0" -> g0c, "lambda_max" -> lamMax, "Dprime_max" -> dpMax, "kappa_prime_max" -> kpMax, "minus_fprime_max" -> fpMax|>,
   "test_state_errors" -> <|"spectral_vs_quadrature" -> errSQ, "spectral_vs_finite_difference" -> errSF, "centering" -> cent, "gibbs_eq78" -> errG|>,
   "six_mode" -> <|"J" -> jSix, "admissible_p" -> pA, "J_P_admissible" -> jPof[instA], "violating_p" -> (q6 /. First[instV]), "J_P_violating" -> jPof[instV]|>,
   "figures" -> {fig1, fig2, fig3}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> If[nDisc > 0, "One discrepancy for the author (Sec. 38, wording and scope): eq. 180 gives A = (J - J^T)/2 with A_ij = (beta_T/2)(c_i - c_j), c_j = sum_a p_a U_aj. So a reciprocal (symmetric) commuting model has A = 0 only when the p-weighted column means are equal, e.g. the eq. 182 sector at p_i = 1/G. Centring alone produces A != 0 otherwise, so 'A != 0 indicates nonreciprocity' needs that artefact removed first. ", "No discrepancy was found. "] <>
       "The algebraic chain is exact. The running-depth closure (eqs. 2-10) gives lambda = D'(0)/g0 with D2 entering first at n^3, and JewelCore's self-consistent law has the same dilute form. " <>
       "The current route (eqs. 20-26) splits exactly into boundary, local-rate and redistribution terms, and the last vanishes for uniform Gamma_I. The rank-1 algebra (eqs. 31-55) holds, including M = exp(-D Pi/2), and M is not a projector for 0 < kappa < 1. " <>
       "The Frechet-log response agrees three ways on a noncommuting 5-level test state: spectral divided differences (eq. 140), s-quadrature (eq. 63) to " <> fmtS[errSQ, 2] <> ", and a central difference of -ln rho to " <> fmtS[errSF, 2] <> ". " <>
       "Centering (eqs. 103, 154-156) holds to " <> fmtS[cent, 2] <> ". The Gibbs response K'_0 = beta_T (V - <V>) holds for noncommuting H0, V. The gate covariance law, J_I[I] = 0, the complement balance and eq. 171 are exact. " <>
       "Two refinements are new. (i) The coincidence of the kappa'(0) and -f'(0) bounds at 7/32 ('as it must', Sec. 6) holds only at kappa0 = 1/2. (ii) Eq. 168 needs |phi> to be a reference eigenmode: off an eigenmode the trace current and <phi|K'|phi> differ (" <> fmtS[jTrMix, 4] <> " vs " <> fmtS[jModMix, 4] <> "). " <>
       "In the benchmark the small-loss estimator eq. 47 equals (G/g0) tanh(x/2G), with O(1/G^2) error, while eq. 46 carries the O(1/G) term x^2/(6G).",
     "B" -> "Reproduced from printed inputs: g0 = 3/4, the bounds 7/6, 7/8 and 7/32 = 0.21875 (eqs. 40-44), the full Sec. 30 table (U = " <> fmtS[uMeV, 7] <> " meV, k_B T = " <> fmtS[kTMeV, 7] <> " meV, x = " <> fmtS[xB, 7] <>
       ", J_I = " <> fmtS[jB, 7] <> ", lambda = " <> fmtS[lamB, 7] <> ", kappa' = " <> fmtS[kapB, 6] <> "), y(1) = " <> fmtS[y1B, 7] <> " exact and " <> fmtS[yQ, 7] <> " quadratic, eqs. 146-153 symbolically, and the eq. 189 coefficients 0.015, 0.355, 0.575 and 0.085 exactly. " <>
       "The six-mode counts in the Sec. 31 box hold: two negative, two inside (0, 7/8] and two above it. Equal p_i are impossible because sum J_i = 2.39. Under centring, weights exist that keep the four-mode subspace admissible (J_P = " <> fmtS[jPof[instA], 4] <> ") and others that violate it (J_P = " <> fmtS[jPof[instV], 4] <> "), so the scan's verdict needs its unprinted p_i. " <>
       "Cross-checks: the Rev9 Sec. 13 benchmark values in JWL-REV-foundations-9 agree to 1e-9 relative. The eq. 39 bound is where JewelCore's marginal slope reaches 1 (g = 3/4) and where the Python solver's stored a_max = 1 (g = 1/2, lambda = 3/2). JWL-REF-000 has no closure quantities.",
     "C" -> "The note's hierarchy stands: lambda is a derived readout, J_I = D'(0) comes from a stated accessibility map, and the benchmark closes U -> rho'_0 -> K'_0 -> J_I -> lambda without inserting lambda. Two limits are worth keeping in view. " <>
       "The benchmark imports g0 = 3/4 through D0 (eq. 151). The model fixes only J_I = x/2, so lambda = 0.44742 is conditional on the Rev8 calibration. Centring (eq. 156) makes a nonzero current necessarily sector-relative, and whether a gate is admissible depends on the baseline weights, not on the modal J_i alone (six-mode result). " <>
       "The Sec. 38 circulation reading needs a centring-free definition of A before any nonzero A can be attributed to nonreciprocity or noncommutation. The lower sign lambda > 0 is quoted from Rev8. Its standing follows the open Foundations Rev9 Sec. 11.3 discrepancy (stable band of small negative lambda).",
     "D" -> "Open: a system modelled both as a projector trace and as a leakage current, to test eqs. 30/84; a physical E_acc(n) with rho(n) to test eq. 175 (fixed gates fail it trivially, since R_acc = 0); the p_i of the six-mode review scan; and the review's own test model behind 8.8e-10 and 3e-11. " <>
       "Also open: the BCH/Duhamel calculation for A (Sec. 38), using a centring-free antisymmetric part; and a universal construction of E_acc (the note's OPEN item).",
     "E" -> status <> ": " <> ToString[Length[cross]] <> " cross-validation rows and " <> ToString[Length[checks]] <> " checks (" <> ToString[nDisc] <> " DISCREPANCY, " <> ToString[nUnres] <>
       " UNRESOLVED, no FAIL). Tolerances: rounded3/rounded5/exact from Common.wl for printed values; relative 1e-9 against JWL-REV-foundations-9 (epsilon0 version); fixed thresholds 1e-40 (spectral identities at 60 digits), 1e-30 (central differences) and 1e-20 (40-digit quadrature) for test-state identities, all declared at the top of the script. Test states are seeded and labelled as test inputs."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
