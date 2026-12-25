(* ::Package:: *)

(* ::Title:: *)
(*JWL-REV-foundations-9 - Jewel Foundations Rev9 reproduced at 30 digits: kernels, admissibility, onset table, self-consistent branch, amplitude closure*)


(* ::Text:: *)
(*Source: Jewel Accessibility Statistics - Foundations, Origins, and Applications, Revision 9 (14 August 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Foundations_Rev9.pdf, sections 1-16 (pp. 3-21).*)
(*Question: does every equation and every recomputable number printed in Rev9 hold under an independent extended-precision recomputation, and where does the corpus disagree with itself?*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "JWL-REV-foundations-9";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
cross = {}; addCross[row_] := AppendTo[cross, row];
py = PythonJewel[]; tol = $Tolerances;
ref0 = Import[FileNameJoin[{$here, "..", "JWL-REF-000", "results.json"}], "RawJSON"];

(* Local tolerances, declared before any comparison and justified by the printed precision (1% slack, as in Common.wl):
   rounded2   - printed to 2 decimals (0.35, 0.28, 0.54, 1.37, 0.86, 0.17, 0.55): |true - printed| <= 0.005.
   oneSigPct  - a percentage printed as "~30%": the trailing zero carries no digit, so |true - 0.30| <= 0.05.
   row1Lambda - Sec. 11.2 implied lambda = 2c/[g(1-g)] at g = 3/4 from c printed to 3 decimals and lambda printed
                to 2 decimals: 0.005 (output rounding) + 2 (0.0005)/(3/16) (input rounding). *)
tolLocal = <|"rounded2" -> {"abs", 505/100 10^-3}, "oneSigPct" -> {"abs", 505/100 10^-2},
   "row1Lambda" -> {"abs", 101/100 (5/1000 + 2 (5/10000)/(3/16))}|>;

(* k significant digits as a plain string *)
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
ClearAll[n, g, lam, mu, s, x, u, f, f1, f2, eps];
assumG = 0 < g < 1 && 0 < n < 1/g && lam > 0;


(* ::Section:: *)
(*1. Primitives and the accessibility flow (eqs. 1-11)*)


symCheck["Eqs. 2-3: g_I = 1 - e^-D with D = -ln f equals 1 - f, and depth adds over multiplied fractions",
  (1 - Exp[-(-Log[f])]) == 1 - f && -Log[f1 f2] == -Log[f1] - Log[f2], f > 0 && f1 > 0 && f2 > 0];
symCheck["Eq. 9: K = -d ln(1 - g n)/dn = g/(1 - g n) (Haldane-Wu pole kernel)", -D[Log[1 - g n], n] == g/(1 - g n), assumG];
chiMin = lam (1 - g)/g (-Log[1 - g n] - g n);
yMin = (1 - g n) Exp[-chiMin];
kMin = (g + lam g (1 - g) n)/(1 - g n);
symCheck["Eq. 10: minimal kernel minus the pole kernel is K^J = lam g (1 - g) n/(1 - g n)", kMin - g/(1 - g n) == lam g (1 - g) n/(1 - g n), assumG];
symCheck["Eqs. 8, 11: y_g = (1 - g n) e^-chi solves dy/dn = -K_g y with y(0) = 1", D[yMin, n] == -kMin yMin && (yMin /. n -> 0) == 1, assumG];
symCheck["Eq. 11 endpoint clamps: chi = 0 at g = 1 and chi -> 0 as g -> 0 (fixed n)",
  (chiMin /. g -> 1) == 0 && Limit[chiMin, g -> 0, Assumptions -> n > 0 && lam > 0] == 0];
symCheck["Eq. 16 table row: Fermi-Dirac kernel is K = 1/(1 - n) (pole kernel at g = 1)", (g/(1 - g n) /. g -> 1) == 1/(1 - n)];


(* ::Section:: *)
(*2. Deviation map and the location of the largest deficit (eqs. 12-14, Sec. 7)*)


symCheck["Eq. 12: chi = lam Lambda(g) h(g n), Lambda = (1 - g)/g, h(x) = -ln(1 - x) - x", chiMin == lam (1 - g)/g ((-Log[1 - x] - x) /. x -> g n), assumG];
symCheck["Eq. 13: (y_HW - y_g)/y_HW = 1 - e^-chi", ((1 - g n) - yMin)/(1 - g n) == 1 - Exp[-chiMin], assumG];
symCheck["Eq. 14: chi = (lam/2) g (1 - g) n^2 + O(n^3)", Normal[Series[chiMin, {n, 0, 2}]] == lam/2 g (1 - g) n^2, assumG];
symCheck["Sign (Sec. 21.1): h(0) = 0 and h'(x) = x/(1 - x) > 0 on (0, 1), so chi > 0 for lam > 0",
  ((-Log[1 - x] - x) /. x -> 0) == 0 && D[-Log[1 - x] - x, x] == x/(1 - x) && x/(1 - x) > 0, 0 < x < 1];
symCheck["Sec. 7.1: at low filling the deficit peaks at g = 1/2 (stationary point of g (1 - g))", Solve[D[g (1 - g), g] == 0, g] == {{g -> 1/2}}];
peakRows = {{1/10, 509/1000, 13/10000, "rounded4"}, {1/2, 554/1000, 38/1000, "rounded3"}, {9/10, 639/1000, 159/1000, "rounded3"}, {99/100, 678/1000, 210/1000, "rounded3"}};
peaks = Table[Module[{nv = r[[1]], res, gs},
    res = FindMaximum[{(1 - gg)/gg (-Log[1 - gg nv] - gg nv), 0 < gg < Min[1, 1/nv]}, {gg, 1/2}, WorkingPrecision -> 30];
    gs = gg /. res[[2]];
    addCross[CrossRow["Sec. 7.1 peak location g* at n = " <> ToString[N[nv]], r[[2]], gs, tol["rounded3"], "corpus Rev9"]];
    addCross[CrossRow["Sec. 7.1 chi at the peak (lam = 1), n = " <> ToString[N[nv]], r[[3]], res[[1]], tol[r[[4]]], "corpus Rev9"]];
    {nv, gs, res[[1]]}], {r, peakRows}];
addCheck["Sec. 7.1: the peak drifts monotonically toward Fermi with filling", Less @@ peaks[[All, 2]], StringRiffle[fmtS[#, 5] & /@ peaks[[All, 2]], " < "]];
With[{d1 = 1 - Exp[-peaks[[1, 3]]], d9 = 1 - Exp[-peaks[[3, 3]]]},
  addCheck["Sec. 7.2 design rule: deficit at the peak (lam = 1) is ~0.1% at n = 0.1 and ~14% at n = 0.9 (printed with '~'; checked to within a factor 1.5)",
   1/15 10^-2 <= d1 <= 15/100 10^-2 && 14/150 <= d9 <= 21/100,
   "1 - e^-chi* = " <> fmtS[100 d1, 3] <> "% and " <> fmtS[100 d9, 3] <> "%; the linear-in-lam slope chi*/lam is " <> fmtS[100 peaks[[1, 3]], 3] <> "% and " <> fmtS[100 peaks[[3, 3]], 3] <> "%"]];


(* ::Section:: *)
(*3. The thermodynamic shell and the marginal-slope theorem (eqs. 15-19, Secs. 8-9.5)*)


ClearAll[NN, GG, yf, a, w, yy];
dlnW = D[LogGamma[NN + GG yf[NN/GG]] - LogGamma[NN + 1] - LogGamma[GG yf[NN/GG]], NN];
symCheck["Sec. 8: d ln W/dN = (1 - a) psi(N + d) - psi(N + 1) + a psi(d), with d = G y(N/G) and a = -y'",
  dlnW == ((1 - aa) PolyGamma[NN + dd] - PolyGamma[NN + 1] + aa PolyGamma[dd] /. {aa -> -yf'[NN/GG], dd -> GG yf[NN/GG]})];
symCheck["Sec. 8: with psi(z) -> ln z the ln G terms cancel and the shell Phi = a ln(y/n) + (1 - a) ln(1 + y/n) remains (eq. 15)",
  (1 - aa) Log[GG (n + yv)] - Log[GG n] + aa Log[GG yv] == aa Log[yv/n] + (1 - aa) Log[1 + yv/n], GG > 0 && n > 0 && yv > 0 && Element[aa, Reals]];
symCheck["Eq. 17 (Lemma 1): a_g = -y_g' = [g + lam g (1 - g) n] e^-chi (conditioning denominator cancels)", -D[yMin, n] == (g + lam g (1 - g) n) Exp[-chiMin], assumG];
symCheck["Eq. 18 (Lemma 2): dPhi/dn = a' ln[w/(1 + w)] + w' [a/w + (1 - a)/(1 + w)]",
  D[a[n] Log[w[n]] + (1 - a[n]) Log[1 + w[n]], n] == a'[n] Log[w[n]/(1 + w[n])] + w'[n] (a[n]/w[n] + (1 - a[n])/(1 + w[n])), w[n] > 0];
symCheck["Lemma 2: w = y/n has w' = -(a n + y)/n^2 with a = -y'", D[yy[n]/n, n] == -((-yy'[n]) n + yy[n])/n^2, n > 0];
symCheck["Lemma 2 signs: L = ln[w/(1 + w)] < 0 and B = a/w + (1 - a)/(1 + w) > 0 for w > 0, 0 <= a <= 1",
  Log[wv/(1 + wv)] < 0 && av/wv + (1 - av)/(1 + wv) > 0, wv > 0 && 0 <= av <= 1];
(* edge variables: eps = 1 - g n, mu = lam (1 - g)/g *)
aEdge = g (1 + mu (1 - eps)) eps^mu Exp[mu (1 - eps)];
symCheck["Lemma 3 / proof sketch: at n = (1 - eps)/g, a_g = g [1 + mu (1 - eps)] eps^mu e^(mu (1 - eps)) and y_g = eps^(1 + mu) e^(mu (1 - eps))",
  PowerExpand[((g + lam g (1 - g) n) Exp[-chiMin] /. n -> (1 - eps)/g) /. lam -> mu g/(1 - g)] == aEdge &&
   PowerExpand[(yMin /. n -> (1 - eps)/g) /. lam -> mu g/(1 - g)] == eps^(1 + mu) Exp[mu (1 - eps)], 0 < g < 1 && mu > 0 && 0 < eps < 1];
symCheck["Eq. 19 (Lemma 3): a_g -> 0 as n -> 1/g for every lam > 0", Limit[aEdge, eps -> 0, Direction -> "FromAbove", Assumptions -> mu > 0 && 0 < g < 1] == 0];
symCheck["Theorem proof sketch: a' = da/dn ~ -C eps^(mu - 1) with C = g^2 mu (1 + mu) e^mu > 0",
  Limit[(-g D[aEdge, eps])/eps^(mu - 1), eps -> 0, Direction -> "FromAbove", Assumptions -> mu > 0 && 0 < g < 1] == -g^2 mu (1 + mu) Exp[mu], mu > 0 && 0 < g < 1];

(* Onset solver parametrised by eps = 1 - g n, so the Fermi edge is resolved at any depth (some onsets lie at eps ~ 1e-79).
   dPhi/dn = g dPhi/ds with s = g n = 1 - eps; the grid brackets the first sign change, Brent polishes in ln eps. *)
ClearAll[ee, gs, ms];
chiE = ms (-Log[ee] - (1 - ee));
aE = gs (1 + ms (1 - ee)) Exp[-chiE];
wE = gs ee Exp[-chiE]/(1 - ee);
dPhiF = Function @@ {{gs, ms, ee}, -D[aE Log[wE] + (1 - aE) Log[1 + wE], ee]};
chiEF = Function @@ {{ms, ee}, chiE};
epsGrid[tmax_] := Join[Range[399/400, 1/100, -1/400], 10^-Range[21/10, Min[tmax, 30], 1/10], If[tmax > 30, 10^-Range[61/2, tmax, 1/2], {}]];
onsetEps[g0_, mu0_, prec_ : 40] := Module[{gx = SetPrecision[g0, prec], mx = SetPrecision[mu0, prec], try},
   try[tmax_] := Module[{grid = SetPrecision[epsGrid[tmax], prec], d, i, lt},
     d = Quiet[dPhiF[gx, mx, #] & /@ grid];
     i = SelectFirst[Range[Length[grid] - 1], d[[#]] < 0 && d[[# + 1]] >= 0 &];
     If[MissingQ[i], i, Exp[lt /. FindRoot[dPhiF[gx, mx, Exp[lt]], {lt, Log[grid[[i + 1]]], Log[grid[[i]]]}, Method -> "Brent", WorkingPrecision -> prec - 5]]]];
   Replace[try[30], _Missing :> Replace[try[400], _Missing :> try[4000]]]];
chic[g0_, mu0_] := chiEF[SetPrecision[mu0, 40], onsetEps[g0, mu0]];

(* Sec. 9.4 numerical confirmation: g in {0.3, 0.5, 0.8}, lam in {0.1, 0.5, 2.0}, eps down to 1e-6 *)
edgeCases = Flatten[Table[Module[{mu0 = lam0 (1 - g0)/g0, ec},
     ec = onsetEps[g0, mu0];
     <|"g" -> g0, "lam" -> lam0, "eps_onset" -> ec, "dPhidn_at_1e-6" -> g0 dPhiF[SetPrecision[g0, 40], SetPrecision[mu0, 40], 10^-6],
       "dPhidn_at_1e-40" -> g0 dPhiF[SetPrecision[g0, 60], SetPrecision[mu0, 60], 10^-40]|>], {g0, {3/10, 1/2, 4/5}}, {lam0, {1/10, 1/2, 2}}], 1];
addCheck["Theorem (Sec. 9.4): every lam > 0 case turns unstable at the edge (dPhi/dn > 0 at eps = 1e-40, all 9 cases)",
  AllTrue[edgeCases, #["dPhidn_at_1e-40"] > 0 &], "min dPhi/dn at eps = 1e-40: " <> fmtS[Min[#["dPhidn_at_1e-40"] & /@ edgeCases], 4]];
With[{h3 = Table[g0 dPhiF[SetPrecision[g0, 40], 0, SetPrecision[10^-k, 40]], {g0, {3/10, 1/2, 4/5}}, {k, {3, 6}}]},
  addCheck["Sec. 9.4: at lam = 0 dPhi/dn < 0 and grows more negative as eps -> 0 (eps = 1e-3 -> 1e-6)",
   AllTrue[h3, #[[2]] < #[[1]] < 0 &], StringRiffle[(fmtS[#[[1]], 4] <> " -> " <> fmtS[#[[2]], 4]) & /@ h3, "; "]]];
coreCheck = JDPhi[JLaw["minimal", 4/5, 1/10], SetPrecision[(1 - 10^-6) 5/4, 40]];
addCheck["Two implementations agree: JewelCore JDPhi and the eps-parametrised dPhi/dn at g = 0.8, lam = 0.1, eps = 1e-6",
  Abs[coreCheck/edgeCases[[7]]["dPhidn_at_1e-6"] - 1] < 10^-15, "JewelCore " <> fmtS[coreCheck, 8] <> ", eps form " <> fmtS[edgeCases[[7]]["dPhidn_at_1e-6"], 8]];
lateEdge = Select[edgeCases, #["eps_onset"] < 10^-6 &];
If[lateEdge === {},
  addCheck["Sec. 9.4: every lam > 0 case is already unstable at eps = 1e-6", True, "all onsets at eps >= 1e-6"],
  addCheck["Sec. 9.4: 'at eps down to 1e-6 every lam > 0 turns positive'", "DISCREPANCY",
   "printed: every lam > 0 case (g in {0.3, 0.5, 0.8}, lam in {0.1, 0.5, 2}) turns positive by eps = 1e-6; recomputed: " <>
    StringRiffle[("g = " <> fmtS[#["g"], 2] <> ", lam = " <> fmtS[#["lam"], 2] <> " has its onset at eps = " <> fmtS[#["eps_onset"], 4] <>
        " and dPhi/dn = " <> fmtS[#["dPhidn_at_1e-6"], 4] <> " < 0 at eps = 1e-6") & /@ lateEdge, "; "] <>
    "; reason: onset depth scales like exp(-c/mu) with mu = lam (1 - g)/g = 0.025 here; the theorem itself is unaffected (dPhi/dn > 0 at eps = 1e-40)"]];

(* Revision 3 statement, eq. 16: onset chi ~ 0.8, observed range 0.54-1.37, over g in [0.1, 0.9], lam in [0.05, 5] *)
rectGrid = Flatten[Table[{g0, lam0}, {g0, Range[1, 9]/10}, {lam0, {1/20, 1/10, 1/5, 1/2, 1, 2, 5}}], 1];
rect = {#[[1]], #[[2]], chic[#[[1]], #[[2]] (1 - #[[1]])/#[[1]]]} & /@ rectGrid;
rectMin = MinimalBy[rect, Last][[1]]; rectMax = MaximalBy[rect, Last][[1]];
addCross[CrossRow["Eq. 16 (Rev3) lowest onset chi over g in [0.1,0.9], lam in [0.05,5] (corner g = 0.1, lam = 0.05)", 54/100, rectMin[[3]], tolLocal["rounded2"], "corpus Rev9"]];
addCross[CrossRow["Eq. 16 (Rev3) highest onset chi on the 9 x 7 grid (g = " <> fmtS[rectMax[[1]], 1] <> ", lam = 5)", 137/100, rectMax[[3]], tolLocal["rounded2"], "corpus Rev9"]];
(* golden-section minimiser on [a0, b0] (used here and in Sec. 4) *)
golden[fun_, a0_, b0_, iters_] := Module[{a = N[a0, 30], b = N[b0, 30], r = N[(Sqrt[5] - 1)/2, 30], c, d, fc, fd},
   c = b - r (b - a); d = a + r (b - a); fc = fun[c]; fd = fun[d];
   Do[If[fc < fd, b = d; d = c; fd = fc; c = b - r (b - a); fc = fun[c], a = c; c = d; fc = fd; d = a + r (b - a); fd = fun[d]], {iters}];
   {(a + b)/2, Min[fc, fd]}];
lam5edge = golden[-chic[#, 5 (1 - #)/#] &, 1/10, 3/10, 30];
addCheck["Eq. 16: the continuous maximum on the lam = 5 edge also rounds to 1.37 (the range does not depend on the unprinted grid)",
  Abs[-lam5edge[[2]] - 137/100] <= 505/100 10^-3, "max chi_c = " <> fmtS[-lam5edge[[2]], 5] <> " at g = " <> fmtS[lam5edge[[1]], 4]];
rectMedian = Median[rect[[All, 3]]];
addCheck["Eq. 16: the Rev3 'chi_c ~ 0.8' was the median of an unprinted scan grid", "UNRESOLVED",
  "median on the 9 x 7 grid g = 0.1..0.9, lam = {0.05, 0.1, 0.2, 0.5, 1, 2, 5} is " <> fmtS[rectMedian, 3] <> "; the grid is not printed, so the median cannot be reproduced; " <>
   "the deepest onset on this grid lies at eps = " <> fmtS[onsetEps[9/10, 1/20 (1/10)/(9/10)], 3] <> " (g = 0.9, lam = 0.05)"];
addCross[CrossRow["Sec. 8 arithmetic: 1 - e^-0.8 (superseded Rev3 ceiling)", 55/100, 1 - Exp[-8/10], tolLocal["rounded2"], "corpus Rev9"]];


(* ::Section:: *)
(*4. Closed-form safe domain and the onset table (eqs. 20-23, Secs. 9.6-9.7)*)


sStar = 1/(1 + Sqrt[1 + mu]);
chiS = mu (-Log[1 - s] - s);
chiSafe = mu (Log[1 + 1/uu] - 1/(1 + uu)) /. uu -> Sqrt[1 + mu];
symCheck["Sec. 9.6: d/ds[(1 + mu s) e^-chi] = mu e^-chi [1 - (1 + mu s) s/(1 - s)]",
  D[(1 + mu s) Exp[-chiS], s] == mu Exp[-chiS] (1 - (1 + mu s) s/(1 - s)), mu > 0 && 0 < s < 1];
symCheck["Eq. 21: s* = (sqrt(1 + mu) - 1)/mu = 1/(1 + sqrt(1 + mu)) solves mu s^2 + 2 s - 1 = 0",
  (Sqrt[1 + mu] - 1)/mu == sStar && (mu s^2 + 2 s - 1 /. s -> sStar) == 0, mu > 0];
symCheck["Eq. 21: s* -> 1/2 as mu -> 0 and s* sqrt(mu) -> 1 as mu -> infinity", Limit[sStar, mu -> 0] == 1/2 && Limit[sStar Sqrt[mu], mu -> Infinity] == 1];
symCheck["Eq. 22: chi(s*) = mu [ln(1 + 1/u) - 1/(1 + u)], u = sqrt(1 + mu)", (chiS /. s -> sStar) == chiSafe, mu > 0];
symCheck["Eq. 22: chi_safe/mu -> ln 2 - 1/2 as mu -> 0", Limit[chiSafe/mu, mu -> 0] == Log[2] - 1/2];
addCross[CrossRow["Eq. 22: ln 2 - 1/2", 1931/10000, Log[2] - 1/2, tol["rounded4"], "corpus Rev9"]];
symCheck["Sec. 9.6 box: chi is strictly increasing in s (dchi/ds = mu s/(1 - s) > 0)", D[chiS, s] == mu s/(1 - s) && mu s/(1 - s) > 0, mu > 0 && 0 < s < 1];
chiSafeF = Function @@ {{mu}, chiSafe};

gTab = {10^-1, 10^-2, 10^-3, 10^-4, 10^-6, 10^-12};
printedTab = <|1/2 -> {546, 378, 292, 243, 191, 136}/1000, 2 -> {750, 537, 432, 374, 312, 248}/1000|>;
tab = Association[Table[mu0 -> Table[chic[gTab[[k]], mu0], {k, 6}], {mu0, {1/2, 2}}]];
Do[addCross[CrossRow["Sec. 9.7 chi_c (g = 1e" <> ToString[Log10[gTab[[k]]]] <> ", mu = " <> ToString[N[mu0]] <> ")", printedTab[mu0][[k]], tab[mu0][[k]], tol["rounded3"], "corpus Rev9"]], {mu0, {1/2, 2}}, {k, 6}];
Do[Module[{gg0 = ExactDecimal[r["g"]], mu0 = ExactDecimal[r["mu"]]},
   addCross[CrossRow["Sec. 9.7 chi_c (g = " <> ToString[r["g"]] <> ", mu = " <> ToString[r["mu"]] <> ")", ExactDecimal[r["recomputed"]], chic[gg0, mu0], tol["rounded4"], "python"]]],
  {r, py["checks"]["minimal_kernel_onset_chi_c"]}];
coreAgree = Max[Table[Module[{L = JLaw["minimal", gTab[[k]], mu0 gTab[[k]]/(1 - gTab[[k]])]}, Abs[JChi[L, JInstabilityOnset[L]] - tab[mu0][[k]]]], {mu0, {1/2, 2}}, {k, 3}]];
addCheck["Two implementations agree: JewelCore JInstabilityOnset and the eps-parametrised solver (g = 1e-1..1e-3, both mu)", coreAgree < 10^-20, "max |difference| " <> fmtS[coreAgree, 3]];
ratios = Flatten[Table[tab[mu0][[k]]/chiSafeF[mu0], {mu0, {1/2, 2}}, {k, 6}]];
rectRatios = (#[[3]]/chiSafeF[#[[2]] (1 - #[[1]])/#[[1]]]) & /@ rect;
addCheck["Sec. 9.6: the true onset always exceeds chi_safe (12 table entries and the 63-point Rev3 grid)", Min[Join[ratios, rectRatios]] > 1,
  "min chi_c/chi_safe = " <> fmtS[Min[Join[ratios, rectRatios]], 4]];
addCheck["Sec. 9.6: 'conservative ... typically by a factor of 3-8'", "DISCREPANCY",
  "printed: chi_c exceeds chi_safe typically by a factor 3-8; recomputed: on the Sec. 9.7 table the ratio runs " <> fmtS[Min[ratios], 3] <> "-" <> fmtS[Max[ratios], 3] <>
   " with " <> ToString[Count[ratios, r_ /; r < 3]] <> " of 12 entries below 3, and on the Rev3 grid it reaches " <> fmtS[Max[rectRatios], 3] <>
   " (small mu, where chi_safe ~ 0.19 mu); reason: wording; the proved guarantee chi <= chi_safe => stable is unaffected"];
(* decrement per decade, fitted against the decade index k = -log10 g at the interval midpoint *)
decay = Table[Module[{v = tab[mu0], ks = {1, 2, 3, 4, 6, 12}, d, km},
    d = Table[(v[[i]] - v[[i + 1]])/(ks[[i + 1]] - ks[[i]]), {i, 5}]; km = Table[(ks[[i]] + ks[[i + 1]])/2, {i, 5}];
    -Coefficient[Fit[Transpose[{Log[N[km]], Log[N[d]]}], {1, t}, t], t]], {mu0, {1/2, 2}}];
addCheck["Sec. 9.7: decrement per decade falls off 'roughly as k^-3/2' (log-log slope within [1, 2])", AllTrue[decay, 1 <= # <= 2 &],
  "fitted exponents " <> StringRiffle[fmtS[#, 3] & /@ decay, ", "] <> " for mu = 0.5, 2"];
deepG = Table[{mu0, chic[10^-24, mu0], chic[10^-48, mu0]}, {mu0, {1/2, 2}}];
addCheck["Sec. 9.7: infimum of chi_c as g -> 0 (positive near 0.1, or zero)", "UNRESOLVED",
  "left open by Rev9; continuing the table: chi_c(1e-24), chi_c(1e-48) = " <> StringRiffle[(fmtS[#[[2]], 4] <> ", " <> fmtS[#[[3]], 4] <> " (mu = " <> fmtS[#[[1]], 2] <> ")") & /@ deepG, "; "] <> " - still decreasing"];

minG01 = golden[chic[1/100, Exp[#]] &, Log[1/20], Log[3/2], 45];
muMin = Exp[minG01[[1]]];
addCross[CrossRow["Eq. 23: min chi_c over mu at g = 0.01", 35/100, minG01[[2]], tolLocal["rounded2"], "corpus Rev9"]];
chiAt028 = chic[1/100, 28/100];
If[Abs[muMin - 28/100] <= 505/100 10^-3,
  addCross[CrossRow["Eq. 23: location mu of the minimum at g = 0.01", 28/100, muMin, tolLocal["rounded2"], "corpus Rev9"]],
  addCheck["Eq. 23: location of the minimum 'mu ~ 0.28'", "DISCREPANCY",
   "printed: min chi_c ~ 0.35 at g = 0.01, mu ~ 0.28; recomputed: minimum " <> fmtS[minG01[[2]], 5] <> " at mu = " <> fmtS[muMin, 4] <>
    " (chi_c(0.01, 0.28) = " <> fmtS[chiAt028, 5] <> "); reason: the minimum is flat (both values round to 0.35), so the printed location is that of an imprecise optimiser; the 0.35 threshold is unaffected"]];
gScan = {1/100, 2/100, 5/100, 1/10, 2/10, 3/10, 1/2, 7/10, 9/10, 99/100};
muScan = 10^Range[-13/10, 17/10, 1/5];
gMins = Table[Min[chic[g0, #] & /@ muScan], {g0, gScan}];
addCheck["Eq. 23: over g in [0.01, 0.99], mu in [0.05, 50] the minimum sits at the g = 0.01 boundary (grid minima increase with g)",
  Less @@ gMins && minG01[[2]] <= gMins[[1]], "per-g grid minima " <> StringRiffle[fmtS[#, 3] & /@ gMins, ", "]];
ceil01 = 1 - Exp[-minG01[[2]]];
addCross[CrossRow["Sec. 14 / 21.1: deficit ceiling on g >= 0.01, 1 - e^-min chi_c ('~30%')", 30/100, ceil01, tolLocal["oneSigPct"], "corpus Rev9"]];
minG05 = golden[chic[1/2, Exp[#]] &, Log[1/20], Log[50], 40];
addCheck["Sec. 14 / 21.1: the ceiling rises toward 55% near g ~ 0.5 (g-dependent, between the g = 0.01 value and 55%)",
  ceil01 < 1 - Exp[-minG05[[2]]] < 55/100, "ceiling at g = 0.5: 1 - e^-" <> fmtS[minG05[[2]], 4] <> " = " <> fmtS[100 (1 - Exp[-minG05[[2]]]), 3] <> "% (mu = " <> fmtS[Exp[minG05[[1]]], 3] <> "); at g = 0.01: " <> fmtS[100 ceil01, 3] <> "%"];
addCheck["Rev3 residue: 'admissible domain chi <~ 0.8' and '~55% ceiling' (Sec. 8 eq. 16, C4 in Sec. 9.5, Sec. 19 table, Sec. 21.1 box)", "DISCREPANCY",
  "printed: the minimal kernel is admissible for chi <~ 0.8 and the deficit cannot exceed ~55%; recomputed: chi_c = " <> fmtS[tab[1/2][[1]], 4] <> " at g = 0.1, mu = 0.5, and " <>
   fmtS[minG01[[2]], 4] <> " at g = 0.01, so the law is already unstable below 0.8; ceiling " <> fmtS[100 ceil01, 3] <> "% on g >= 0.01; reason: Sec. 9.7 supersedes the Rev3 figure but these passages were not updated (known; steering file)"];


(* ::Section:: *)
(*5. The self-consistent kernel and the sign of lambda (eqs. 24-32, Secs. 10-11.4)*)


ySC = 1 - g n - lam/2 g (1 - g) n^2;
symCheck["Eq. 25: K = g/y gives y = 1 - g n (Haldane-Wu is the fixed point)", (yv[n] /. First@DSolve[{yv'[n] == -(g/yv[n]) yv[n], yv[0] == 1}, yv, n]) == 1 - g n];
symCheck["Eqs. 26-27: dy/dn = -[g + lam g (1 - g) n], y(0) = 1 integrates to y = 1 - g n - (lam/2) g (1 - g) n^2",
  (yv[n] /. First@DSolve[{yv'[n] == -(g + lam g (1 - g) n), yv[0] == 1}, yv, n]) == ySC];
symCheck["Sec. 10.3: Bose (y = 1 at g = 0), Fermi (y = 1 - n at g = 1), dilute O(n^2), sign y < 1 - g n",
  (ySC /. g -> 0) == 1 && (ySC /. g -> 1) == 1 - n && (Normal[Series[ySC, {n, 0, 1}]] == 1 - g n) && (1 - g n) - ySC > 0, assumG];
symCheck["Eq. 28: a = g + lam g (1 - g) n and a' = lam g (1 - g) > 0", -D[ySC, n] == g + lam g (1 - g) n && D[-D[ySC, n], n] == lam g (1 - g) && lam g (1 - g) > 0, assumG];
nMaxSC = (Sqrt[g^2 + 2 bb] - g)/bb;
symCheck["Eq. 29: y vanishes at n_max = (sqrt(g^2 + 2B) - g)/B and a_max = g + B n_max = sqrt(g^2 + 2 lam g (1 - g))",
  ((1 - g n - bb/2 n^2) /. n -> nMaxSC) == 0 && g + bb nMaxSC == Sqrt[g^2 + 2 bb], g > 0 && bb > 0];
symCheck["Eq. 30: 1 - a_max^2 = 2 g (1 - g) [(1 + g)/(2g) - lam], so a_max <= 1 iff lam <= (1 + g)/(2g)",
  1 - (g^2 + 2 lam g (1 - g)) == 2 g (1 - g) ((1 + g)/(2 g) - lam)];
addCross[CrossRow["Sec. 10.5: lambda bound at the Fermi end g = 1", 1, (1 + g)/(2 g) /. g -> 1, tol["exact"], "corpus Rev9"]];
addCross[CrossRow["Sec. 10.5: lambda bound at g = 1/2", 3/2, (1 + g)/(2 g) /. g -> 1/2, tol["exact"], "corpus Rev9"]];
symCheck["Eqs. 31-32: g(u) = g0 (1 + beta u) integrates to 1 - g0 n - (g0 beta/2) n^2, which is eq. 27 with lam = beta/(1 - g0)",
  (1 - Integrate[g0 (1 + beta u), {u, 0, n}] == 1 - g0 n - g0 beta/2 n^2) && ((lam/2 g0 (1 - g0) /. lam -> beta/(1 - g0)) == g0 beta/2), 0 < g0 < 1];

(* Sec. 11.3: lambda < 0. The domain is where y > 0. y = 0 has a real root iff g^2 + 2 lam g (1 - g) >= 0, i.e. |lam| <= g/[2(1 - g)];
   a = 0 at n0 = 1/(|lam| (1 - g)). *)
symCheck["Sec. 11.3: for lam < 0, a = 0 at n0 = 1/(|lam|(1 - g)) and y(n0) = 1 - g/[2 |lam| (1 - g)], so a vanishes inside the domain only if |lam| >= g/[2(1 - g)]",
  (g + lam g (1 - g) n /. n -> -1/(lam (1 - g))) == 0 && (ySC /. n -> -1/(lam (1 - g))) == 1 + g/(2 lam (1 - g)), 0 < g < 1 && lam < 0];
scMaxDPhi[g0_, lam0_] := Module[{L = JLaw["selfconsistent", g0, lam0], b = lam0 g0 (1 - g0), nEnd, grid},
   nEnd = If[g0^2 + 2 b >= 0, (g0 - Sqrt[g0^2 + 2 b])/(-b), Missing[]];
   grid = If[MissingQ[nEnd], 3/(Abs[lam0] (1 - g0)) Range[1, 600]/600,
     Join[nEnd (1 - 10^-8) Range[1, 500]/500, nEnd (1 - 10^-Range[3, 14])]];
   {nEnd, Max[N[JDPhi[L, #], 20] & /@ SetPrecision[grid, 30]]}];
negCases = Flatten[Table[Module[{r = scMaxDPhi[g0, lam0]}, <|"g" -> g0, "lam" -> lam0, "n_end" -> r[[1]], "a_zero_at" -> 1/(Abs[lam0] (1 - g0)), "max_dPhidn" -> r[[2]]|>],
    {g0, {3/10, 1/2, 7/10}}, {lam0, {-1/2, -1, -5}}], 1];
(* independent evaluation of one case, built from y(n) here rather than through JewelCore *)
indep = Module[{yv0 = 1 - 7/10 nn + 1/4 (7/10) (3/10) nn^2, av, wv0, dphi, nEnd},
   av = -D[yv0, nn]; wv0 = yv0/nn; dphi = D[av Log[wv0] + (1 - av) Log[1 + wv0], nn];
   nEnd = Min[nn /. NSolve[yv0 == 0, nn, WorkingPrecision -> 30]];
   (* the same n-grid as scMaxDPhi, so the two grid maxima are comparable point for point *)
   Max[N[dphi /. nn -> #, 20] & /@ SetPrecision[Join[nEnd (1 - 10^-8) Range[1, 500]/500, nEnd (1 - 10^-Range[3, 14])], 30]]];
addCheck["Two implementations agree on max dPhi/dn for g = 0.7, lam = -0.5 (JewelCore vs y(n) built here, same grid)",
  Abs[indep - negCases[[7]]["max_dPhidn"]] < 10^-15, fmtS[indep, 12] <> " vs " <> fmtS[negCases[[7]]["max_dPhidn"], 12]];
(* the grid maximum is polished to the true supremum for the two stable cases (margin to zero, not grid luck) *)
supNeg = Table[Module[{L = JLaw["selfconsistent", 7/10, lam0], b = lam0 (7/10) (3/10), nEnd, r},
    nEnd = (7/10 - Sqrt[49/100 + 2 b])/(-b);
    r = FindMaximum[{JDPhi[L, nv], nEnd/100 <= nv <= nEnd (1 - 10^-6)}, {nv, nEnd/2}, WorkingPrecision -> 30];
    r[[1]]], {lam0, {-1/2, -1}}];
addCheck["Sec. 11.3: polished supremum of dPhi/dn on the domain for g = 0.7, lam = -0.5, -1 is negative", AllTrue[supNeg, # < 0 &],
  "sup dPhi/dn = " <> StringRiffle[fmtS[#, 6] & /@ supNeg, ", "]];
stableNeg = Select[negCases, #["max_dPhidn"] < 0 &];
lamCrit = Table[Module[{lo = -g0/(2 (1 - g0)), hi = -1/1000},
    (* bracket: unstable at lo (a = 0 at the domain end), stable at hi *)
    If[scMaxDPhi[g0, lo][[2]] < 0 || scMaxDPhi[g0, hi][[2]] >= 0, Missing["NoBracket"],
     Do[With[{mid = (lo + hi)/2}, If[scMaxDPhi[g0, mid][[2]] < 0, hi = mid, lo = mid]], {28}]; (lo + hi)/2]], {g0, {3/10, 1/2, 7/10}}];
addCheck["Sec. 11.3: small negative lam is stable (lam = -0.001 at g = 0.3, 0.5, 0.7)", AllTrue[{3/10, 1/2, 7/10}, scMaxDPhi[#, -1/1000][[2]] < 0 &],
  "max dPhi/dn " <> StringRiffle[fmtS[scMaxDPhi[#, -1/1000][[2]], 4] & /@ {3/10, 1/2, 7/10}, ", "]];
If[stableNeg === {},
  addCheck["Sec. 11.3: stability fails throughout lam in [-5, -0.5], g in {0.3, 0.5, 0.7}", True, "all 9 tested cases unstable"],
  addCheck["Sec. 11.3: 'lambda < 0 is thermodynamically inadmissible ... stability fails throughout lam in [-5, -0.5], g in {0.3, 0.5, 0.7}'", "DISCREPANCY",
   "printed: for lam < 0 the slope reaches zero before the domain ends and stability fails throughout the tested range, so 0 < lam is forced; recomputed: " <>
    StringRiffle[("g = " <> fmtS[#["g"], 2] <> ", lam = " <> fmtS[#["lam"], 2] <> ": y = 0 at n = " <> fmtS[#["n_end"], 5] <> " before a = 0 at n = " <> fmtS[#["a_zero_at"], 4] <>
        ", max dPhi/dn = " <> fmtS[#["max_dPhidn"], 4] <> " < 0 on the whole domain") & /@ stableNeg, "; "] <>
    "; the stable interval is lam_crit < lam < 0 with lam_crit = " <> StringRiffle[MapThread[(fmtS[#2, 4] <> " (g = " <> fmtS[#1, 2] <> ")") &, {{3/10, 1/2, 7/10}, lamCrit}], ", "] <>
    "; reason: Lemma 2 makes a' < 0 necessary for instability, not sufficient, and a reaches zero inside the domain only when |lam| >= g/[2(1 - g)]; the lower bound 0 < lam and the in-branch sign argument (Secs. 11.3, 13.5, 14, 21.1) need this restriction"]];


(* ::Section:: *)
(*6. The projector experiment and its controls (Secs. 11.1-11.2, 11.5)*)


kv = {1, 2, 3 + I}; proj[v_] := Outer[Times, v, Conjugate[v]]/(Conjugate[v] . v);
symCheck["Sec. 11.1: P = 1 - kappa Pi gives P^dag P = 1 - (2 kappa - kappa^2) Pi for a rank-1 projector (so one filter removes g = 2 kappa - kappa^2)",
  ConjugateTranspose[IdentityMatrix[3] - kap proj[kv]] . (IdentityMatrix[3] - kap proj[kv]) == IdentityMatrix[3] - (2 kap - kap^2) proj[kv], Element[kap, Reals]];
addCross[CrossRow["Sec. 11.1 calibration: analytic g = 2 kappa - kappa^2 at kappa = 1/2", 3/4, 2 kap - kap^2 /. kap -> 1/2, tol["exact"], "corpus Rev9"]];
addCheck["Sec. 11.1 calibration: fitted g = 0.7504 at negligible overlap", "UNRESOLVED", "G, N range and fit window are not printed; the analytic value 3/4 is reproduced exactly above"];
(* Sec. 11.2: the table is consistent only if 'n^2 coefficient' c means y = 1 - g n - c n^2, so that lam = 2c/[g(1 - g)] has the sign of c
   and c < 0 means y > 1 - g n (weaker exclusion), as the text says. *)
addCross[CrossRow["Sec. 11.2 row sigma^2 = 0.0063: implied lam = 2c/[g(1 - g)] at g = 3/4, c = -0.243", -259/100, 2 (-243/1000)/(3/4 (1/4)), tolLocal["row1Lambda"], "corpus Rev9"]];
backG[c_, l_] := (1 + Sqrt[1 - 4 (2 c/l)])/2;
addCheck["Sec. 11.2 rows sigma^2 = 0.025, 0.1: implied lam from the n^2 coefficient", "UNRESOLVED",
  "at g = 3/4 the rows give lam = " <> fmtS[2 (-1015/1000)/(3/16), 4] <> " and " <> fmtS[2 (-2660/1000)/(3/16), 4] <> " against printed -11.1 and -25.7; the fitted linear coefficient is not printed. " <>
   "Back-solving gives g = " <> fmtS[backG[-1015/1000, -111/10], 4] <> " and " <> fmtS[backG[-2660/1000, -257/10], 4] <>
   " (row 2 needs g > 0.7504, the zero-overlap calibration, even with all rounding allowed); c/sigma^2 = " <> StringRiffle[fmtS[#, 3] & /@ {243/1000/(63/10000), 1015/1000/(250/10000), 2660/1000/(1/10)}, ", "]];
(* ordering control: exact rational filters in C^4 *)
vs = {{1, 2, 0, 1 + I}, {2, -1, 1, 3}, {1, 1, 1, -I}, {0, 3, 1 + 2 I, 1}};
pf = IdentityMatrix[4] - 1/2 proj[#] & /@ vs;
trSS[m_] := Tr[ConjugateTranspose[m] . m];
sFwd = Dot @@ Reverse[pf]; sRev = Dot @@ pf; sSwap = pf[[4]] . pf[[3]] . pf[[1]] . pf[[2]];
addCheck["Sec. 11.5 ordering control: reversing the filter order leaves Tr(S^dag S) exactly unchanged (S_rev = S^dag for Hermitian filters)",
  Simplify[trSS[sRev] - trSS[sFwd]] === 0, "exact difference " <> ToString[Simplify[trSS[sRev] - trSS[sFwd]]] <> "; printed 2e-14 is round-off of this identity"];
addCheck["Sec. 11.5: a non-reversal reordering does change Tr(S^dag S) (the reversal control cannot probe noncommutativity)",
  Simplify[trSS[sSwap] - trSS[sFwd]] =!= 0, "exact difference " <> fmtS[trSS[sSwap] - trSS[sFwd], 6]];
(* phase: two filters are phase-blind; three are not *)
v2a = {1, 0}; v2b = {Cos[th], Sin[th] Exp[I ph]};
symCheck["Sec. 11.5: for N = 2, Tr(S^dag S) = G - 2g + g^2 |<1|2>|^2 depends on the overlap modulus only",
  ComplexExpand[trSS[(IdentityMatrix[2] - kap proj[v2b]) . (IdentityMatrix[2] - kap proj[v2a])]] == 2 - 2 (2 kap - kap^2) + (2 kap - kap^2)^2 Cos[th]^2, Element[{th, ph, kap}, Reals]];
fam[psi_] := Module[{a1 = 1/2, b1 = Sqrt[3]/2, c1 = 1/2, r1 = 2/5, z, f0},
   z = (r1 Exp[I psi] - a1 c1)/b1; f0 = Sqrt[1 - c1^2 - ComplexExpand[Abs[z]^2]];
   {{1, 0, 0}, {a1, b1, 0}, {c1, z, f0}}];
trFam[psi_] := Module[{v = fam[psi], p}, p = IdentityMatrix[3] - 1/2 Outer[Times, #, Conjugate[#]] & /@ v; trSS[p[[3]] . p[[2]] . p[[1]]]];
trPsi = FullSimplify[ComplexExpand[trFam[psi]], Element[psi, Reals]];
modPsi = FullSimplify[ComplexExpand[Abs[Conjugate[#[[1]]] . #[[2]]]] & /@ Subsets[fam[psi], {2}], Element[psi, Reals]];
barg = FullSimplify[ComplexExpand[With[{v = fam[psi]}, (Conjugate[v[[1]]] . v[[2]]) (Conjugate[v[[2]]] . v[[3]]) (Conjugate[v[[3]]] . v[[1]])]], Element[psi, Reals]];
addCheck["Sec. 11.5 / Sec. 14 'dimension observable is phase-blind: Tr(S^dag S) depends on |<phi_i|phi_j>|^2 only' (graded proved)", "DISCREPANCY",
  "printed: Tr(S^dag S) depends on |<phi_i|phi_j>|^2 only, so phases cannot enter; recomputed: three kappa = 1/2 filters in C^3 with all pairwise moduli fixed at " <>
   ToString[modPsi] <> " give Tr(S^dag S) = " <> ToString[trPsi, InputForm] <> " while the Bargmann invariant <1|2><2|3><3|1> = " <> ToString[barg, InputForm] <>
   " (values " <> fmtS[trPsi /. psi -> 0, 6] <> " at psi = 0 and " <> fmtS[trPsi /. psi -> Pi, 6] <> " at psi = pi); reason: for N >= 3 the trace contains Re of triple products, a geometric phase; N = 2 is phase-blind (check above). The negative numerical result may stand; the structural reason, and the Sec. 12 relocation argument built on it, need restating"];


(* ::Section:: *)
(*7. The conjugate-pair kernel (eqs. 33-35, Sec. 12)*)


y34 = 1 - g n - g (1 - g) lm (n Sin[om n + ph]/om + (Cos[om n + ph] - Cos[ph])/om^2);
symCheck["Eq. 34: y solves dy/dn = -[g + Re(lam e^(i om n)) g (1 - g) n], lam = |lam| e^(i phi), with y(0) = 1",
  D[y34, n] == -(g + lm Cos[om n + ph] g (1 - g) n) && (y34 /. n -> 0) == 1, om > 0];
symCheck["Sec. 12.1: endpoints survive (y = 1 at g = 0, y = 1 - n at g = 1)", (y34 /. g -> 0) == 1 && (y34 /. g -> 1) == 1 - n];
symCheck["Sec. 12.1: dilute limit y = 1 - g n - (|lam| cos phi/2) g (1 - g) n^2", Normal[Series[y34, {n, 0, 2}]] == 1 - g n - lm Cos[ph]/2 g (1 - g) n^2, om > 0];
symCheck["Sec. 12.1: omega -> 0 recovers eq. 27 with lam -> |lam| cos phi", Limit[y34, om -> 0] == (ySC /. lam -> lm Cos[ph])];
symCheck["Eq. 35: a' = g (1 - g) |lam| [cos(om n + phi) - om n sin(om n + phi)]", D[-D[y34, n], n] == g (1 - g) lm (Cos[om n + ph] - om n Sin[om n + ph])];
tStar = tt /. FindRoot[Cos[tt] - tt Sin[tt], {tt, 0, 3/2}, Method -> "Brent", WorkingPrecision -> 30];
addCross[CrossRow["Sec. 12.2: a' turns negative at n = t*/omega, omega = 1 (phi = 0)", 86/100, tStar, tolLocal["rounded2"], "corpus Rev9"]];
addCross[CrossRow["Sec. 12.2: a' turns negative at n = t*/omega, omega = 5 (phi = 0)", 17/100, tStar/5, tolLocal["rounded2"], "corpus Rev9"]];
addCheck["Sec. 12.2: the turnover n = t*/omega (t* = root of cos t = t sin t) is independent of g and |lam|; phi = 0 is implied, not stated", "UNRESOLVED",
  "t* = " <> fmtS[tStar, 10] <> "; with phi != 0 the turnover moves (phi is not printed for the quoted values)"];
smallOm = Table[Module[{yo = y34 /. {g -> 1/2, lm -> 1, ph -> 0, om -> om0}, nEnd, av, wv0, dphi, aMin, dMax, grid},
    nEnd = n /. FindRoot[yo, {n, 1, 2}, Method -> "Brent", WorkingPrecision -> 30];
    av = -D[yo, n]; wv0 = yo/n; dphi = D[av Log[wv0] + (1 - av) Log[1 + wv0], n];
    grid = SetPrecision[nEnd Join[Range[1, 400]/401, 1 - 10^-Range[3, 12]], 30];
    dMax = Max[N[dphi /. n -> #, 20] & /@ grid]; aMin = Min[N[D[av, n] /. n -> #, 20] & /@ grid];
    <|"omega" -> om0, "n_end" -> nEnd, "turnover" -> tStar/om0, "min_aprime" -> aMin, "max_dPhidn" -> dMax|>], {om0, {1/5, 1/2}}];
addCheck["Sec. 12.2 / Sec. 14: 'omega = 0 is the only case with a' > 0 throughout the domain' (graded proved)", "DISCREPANCY",
  "printed: any oscillatory kernel forfeits unconditional stability; recomputed at g = 1/2, |lam| = 1, phi = 0: " <>
   StringRiffle[("omega = " <> fmtS[#["omega"], 2] <> ": domain ends at n = " <> fmtS[#["n_end"], 5] <> " before the turnover n = " <> fmtS[#["turnover"], 4] <>
       ", min a' = " <> fmtS[#["min_aprime"], 4] <> " > 0, max dPhi/dn = " <> fmtS[#["max_dPhidn"], 4]) & /@ smallOm, "; "] <>
   "; reason: a' < 0 needs omega n ~ t* inside the domain, so the occupation-sector condition is omega < t*/n_max, not omega = 0"];


(* ::Section:: *)
(*8. Amplitude closure on an exact Gibbs model (eqs. 36-42, Secs. 13.1-13.4)*)


symCheck["Eq. 36: g = 1 - e^-D gives g' = (1 - g) D'", D[1 - Exp[-dd[n]], n] == (1 - (1 - Exp[-dd[n]])) dd'[n]];
symCheck["Eqs. 36-37: g(n) = g0 (1 + beta n) + O(n^2) gives D'(0) = g0 beta/(1 - g0), i.e. lam = beta/(1 - g0) = D'(0)/g0",
  (D[-Log[1 - g0 (1 + beta n)], n] /. n -> 0) == g0 beta/(1 - g0), 0 < g0 < 1];
(* four-level model, beta_T = 1 (energies in units of k_B T), exact rational inputs *)
eH = {0, 1/3, 1, 2};
vM = {{1, 1/2, 0, -1/3}, {1/2, -1, 1/4, 0}, {0, 1/4, 2, 1/2}, {-1/3, 0, 1/2, 1/2}};
phiV = {1, 2, -1, 1/2}; phiV = phiV/Sqrt[phiV . phiV];
fB = Exp[-eH]; zB = Total[fB]; pB = fB/zB;
dF = Table[If[i == j, -fB[[i]] vM[[i, i]], vM[[i, j]] (fB[[i]] - fB[[j]])/(eH[[i]] - eH[[j]])], {i, 4}, {j, 4}];
rhoP = dF/zB - Tr[dF]/zB^2 DiagonalMatrix[fB];
lK[a0_, b0_] := If[a0 == b0, 1/a0, (Log[a0] - Log[b0])/(a0 - b0)];
kP = N[Table[-rhoP[[i, j]] lK[pB[[i]], pB[[j]]], {i, 4}, {j, 4}], 40];
vC = vM - (pB . Diagonal[vM]) IdentityMatrix[4];
recErr = Max[Abs[kP - N[vC, 40]]];
addCheck["Sec. 13.2: spectral evaluation K0' = -rho0' L(p_i, p_j) reconstructs V_c = k_B T K0' (4-level Gibbs model, 30 digits; corpus 8.8e-10 in its own model)",
  recErr < 10^-25, "max |K0' - beta (V - <V>0)| = " <> fmtS[recErr, 3]];
lamQuad = -NIntegrate[phiV . Inverse[DiagonalMatrix[pB] + sv IdentityMatrix[4]] . rhoP . Inverse[DiagonalMatrix[pB] + sv IdentityMatrix[4]] . phiV, {sv, 0, Infinity}, WorkingPrecision -> 30, PrecisionGoal -> 20];
lamSpec = phiV . kP . phiV; lamGibbs = phiV . vM . phiV - pB . Diagonal[vM];
addCheck["Eqs. 38-39: g0 lam from the s-integral, from the spectral kernel and from the interaction contrast agree", Abs[lamQuad - lamSpec] < 10^-18 && Abs[lamSpec - lamGibbs] < 10^-25,
  "s-quadrature " <> fmtS[lamQuad, 12] <> ", spectral " <> fmtS[lamSpec, 12] <> ", Gibbs contrast " <> fmtS[lamGibbs, 12]];
jM = -Diagonal[rhoP]/pB;
addCheck["Eq. 40 (centering): sum_i p_i J_i = 0 exactly", PossibleZeroQ[pB . jM], "exact zero: " <> ToString[PossibleZeroQ[pB . jM]]];
wG = {1, 3/4, 1/4, 0}; f0 = pB . wG;
jI = Total[pB wG jM]/f0;
covJ = (Total[pB wG jM] - f0 (pB . jM))/f0;
jP = Total[pB wG jM]/f0; jQ = Total[pB (1 - wG) jM]/(1 - f0);
addCheck["Eqs. 41-42: J_I = Cov_p(w, J)/<w>_p, complement balance f0 J_P + (1 - f0) J_Q = 0, and J_I = 0 for w = 1 (all exact)",
  PossibleZeroQ[jI - covJ] && PossibleZeroQ[f0 jP + (1 - f0) jQ] && PossibleZeroQ[Total[pB jM]/Total[pB]], "J_I = " <> fmtS[jI, 8] <> " for gate w = {1, 3/4, 1/4, 0}"];


(* ::Section:: *)
(*9. Benchmark: localized orbital (eqs. 43-44, Sec. 13.6)*)


(* SI exact: e, k_B; epsilon_0 = 8.8541878188e-12 F/m (CODATA 2022; its 1.6e-10 relative uncertainty is far below the printed digits) *)
qe = 1602176634/10^28; kB = 1380649/10^29; eps0 = 88541878188/10^22;
uEV = Sqrt[2/Pi] qe/(4 Pi eps0 129/10 (20 10^-9));   (* e^2/(4 pi eps0 eps_r a) in J, divided by e -> eV *)
kTeV = kB 77/qe;
xB = uEV/kTeV;
addCross[CrossRow["Eq. 43: U (meV) at eps_r = 12.9, a = 20 nm", 4453/1000, 1000 uEV, tol["rounded3"], "corpus Rev9"]];
addCross[CrossRow["Sec. 13.6: k_B T (meV) at 77 K", 6635/1000, 1000 kTeV, tol["rounded3"], "corpus Rev9"]];
addCross[CrossRow["Eq. 43: x = beta_T U", 67113/100000, xB, tol["rounded5"], "corpus Rev9"]];
addCross[CrossRow["Eq. 43: J_I = x/2", 33557/100000, xB/2, tol["rounded5"], "corpus Rev9"]];
addCross[CrossRow["Sec. 13.6: lam = J_I/g0 at g0 = 3/4 (g0 imported, not derived)", 44742/100000, xB/2/(3/4), tol["rounded5"], "corpus Rev9"]];
pPhi = 1/(1 + Exp[xx n]);   (* two degenerate states, phi pays n U: p_phi(0) = 1/2 *)
symCheck["Eq. 43: J_I(0) = x/2, both as the modular response -p_phi'/p_phi and as the Gibbs contrast x [1 - p_phi(0)] (eq. 39)",
  (-D[Log[pPhi], n] /. n -> 0) == xx/2 && xx (1 - (pPhi /. n -> 0)) == xx/2];
(* e^-(k_phi(n) - k_phi(0)) = p_phi(n)/p_phi(0) with k_phi = -ln p_phi (Sec. 13.2 closure D = D0 + k_phi(n) - k_phi(0), g = 1 - e^-D, e^-D0 = 1 - g0) *)
gRun = 1 - (1 - g0) pPhi/(pPhi /. n -> 0);
symCheck["Sec. 13.2 closure: 1 - e^-(D0 + k_phi(n) - k_phi(0)) with e^-D0 = 1 - g0 equals 1 - (1 - g0) p_phi(n)/p_phi(0)",
  1 - Exp[-(-Log[1 - g0] + (-Log[pPhi]) - (-Log[pPhi /. n -> 0]))] == gRun, xx > 0 && n > 0 && 0 < g0 < 1];
yRun = 1 - Integrate[gRun /. n -> uu, {uu, 0, n}, Assumptions -> xx > 0 && n > 0];
y44 = 1 - n/2 - 1/(2 xx) Log[(1 + Exp[xx n])/2];
symCheck["Eq. 44: integrating the running burden g(n) = 1 - (1 - g0) e^-(k_phi(n) - k_phi(0)), k_phi = -ln p_phi, gives eq. 44 at g0 = 3/4",
  (yRun /. g0 -> 3/4) == y44, xx > 0 && n > 0];
symCheck["Eq. 44: series 1 - (3/4) n - (x/16) n^2 + (x^3/384) n^4 (no n^3 term)", Normal[Series[y44, {n, 0, 4}]] == 1 - 3/4 n - xx/16 n^2 + xx^3/384 n^4];
symCheck["Sec. 13.6: for any g0 the n^2 coefficient equals the Jewel curvature -(lam/2) g0 (1 - g0) with lam g0 = x/2 (so only J_I is closed, not g0)",
  Coefficient[Normal[Series[yRun, {n, 0, 2}]], n, 2] == -(lamv/2) g0 (1 - g0) /. lamv -> xx/(2 g0), xx > 0 && 0 < g0 < 1];
addCross[CrossRow["Sec. 13.6: exact y(1)", 20882/100000, y44 /. {xx -> xB, n -> 1}, tol["rounded5"], "corpus Rev9"]];
addCross[CrossRow["Sec. 13.6: quadratic Jewel y(1) = 1 - 3/4 - x/16", 20805/100000, 1 - 3/4 - xB/16, tol["rounded5"], "corpus Rev9"]];
addCross[CrossRow["Sec. 13.6: Haldane-Wu y(1) = 1 - g0", 1/4, 1 - 3/4, tol["exact"], "corpus Rev9"]];


(* ::Section:: *)
(*10. Overlap with the Python reference and JWL-REF-000; repository-only findings*)


Do[Module[{lam0 = ExactDecimal[r["lambda"]]},
   addCross[CrossRow["eq. 29 a_max at g = 1/2, lam = " <> ToString[r["lambda"]], ExactDecimal[r["max_marginal_slope_a"]], Sqrt[1/4 + 2 lam0 (1/4)], tol["rounded5"], "python"]]],
  {r, py["self_consistent"]}];
addCheck["Eq. 30 bound is attained in the Python table: a_max = 1 exactly at lam = 3/2, g = 1/2", Sqrt[1/4 + 2 (3/2) (1/4)] == 1, "sqrt(1/4 + 3/4) = 1"];
Do[Module[{lam0 = ExactDecimal[r["lambda"]], ec, nc},
   ec = onsetEps[1/2, lam0]; nc = 2 (1 - ec);
   addCross[CrossRow["minimal kernel g = 1/2, lam = " <> ToString[r["lambda"]] <> ": chi at onset", ExactDecimal[r["chi_at_onset"]], chiEF[SetPrecision[lam0, 40], ec], tol["rounded4"], "python"]];
   addCross[CrossRow["minimal kernel g = 1/2, lam = " <> ToString[r["lambda"]] <> ": onset n_c", ExactDecimal[(First@Select[ref0["minimal_kernel_exact_jumps"], ExactDecimal[#["lambda"]] == lam0 &])["n_c"]], nc, tol["machine"], "JWL-REF-000"]]],
  {r, py["minimal"]}];
symCheck["Repository finding (README, NOT in the corpus): g_sat = [g + a_max]/2 = 1/n_max and lam = 2 g_sat (g_sat - g)/[g (1 - g)] inverts it",
  (g + Sqrt[g^2 + 2 lam g (1 - g)])/2 == 1/((Sqrt[g^2 + 2 lam g (1 - g)] - g)/(lam g (1 - g))) &&
   (2 gsat (gsat - g)/(g (1 - g)) /. gsat -> (g + Sqrt[g^2 + 2 lam g (1 - g)])/2) == lam, 0 < g < 1 && lam > 0];
Do[addCross[CrossRow["repository finding g_sat at g = 1/2, lam = " <> ToString[r["lambda"]] <> " (not corpus)", ExactDecimal[r["effective_g_at_saturation"]],
    (1/2 + Sqrt[1/4 + 2 ExactDecimal[r["lambda"]]/4])/2, tol["rounded5"], "python"]], {r, py["self_consistent"]}];


(* ::Section:: *)
(*11. Figures and report*)


figG = 10^-Range[1, 12, 1/2];
curves = Table[{N[#], N[chic[#, mu0]]} & /@ figG, {mu0, {1/2, 2}}];
fig1 = Show[
   ListLogLinearPlot[curves, Joined -> True, PlotStyle -> {RGBColor[0.12, 0.38, 0.65], RGBColor[0.80, 0.35, 0.10]}, PlotMarkers -> None],
   ListLogLinearPlot[Table[Transpose[{N[gTab], N[printedTab[mu0]]}], {mu0, {1/2, 2}}], PlotMarkers -> {Automatic, 9}, PlotStyle -> {RGBColor[0.12, 0.38, 0.65], RGBColor[0.80, 0.35, 0.10]}],
   LogLinearPlot[{N[chiSafeF[1/2]], N[chiSafeF[2]]}, {gx, 10^-12, 10^-1}, PlotStyle -> {Directive[Dashed, RGBColor[0.12, 0.38, 0.65]], Directive[Dashed, RGBColor[0.80, 0.35, 0.10]]}],
   Frame -> True, FrameLabel -> {"g (log scale)", "chi at instability onset"}, ImageSize -> 620, PlotRange -> {0, 0.85},
   Epilog -> {Text[Style["mu = 0.5", 13, RGBColor[0.12, 0.38, 0.65]], Scaled[{0.15, 0.90}]], Text[Style["mu = 2", 13, RGBColor[0.80, 0.35, 0.10]], Scaled[{0.15, 0.84}]]},
   PlotLabel -> "Onset chi_c: lines recomputed, points Rev9 table, dashed chi_safe"];
f1 = SaveFigure[id, "onset_chi_c_vs_g", fig1];
lamAxis = -Range[1, 60]/40;
negCurves = Table[{N[#], N[scMaxDPhi[g0, #][[2]]]} & /@ lamAxis, {g0, {3/10, 1/2, 7/10}}];
negStyles = {RGBColor[0.12, 0.38, 0.65], RGBColor[0.80, 0.35, 0.10], RGBColor[0.20, 0.55, 0.25]};
fig2 = ListLinePlot[negCurves, Frame -> True, FrameLabel -> {"lambda (< 0)", "max dPhi/dn on the domain"}, ImageSize -> 620,
   PlotStyle -> negStyles, GridLines -> {{-1/2, -1}, {0}}, PlotRange -> {-3, 2},
   Epilog -> MapThread[Text[Style[#2, 13, #1], Scaled[{0.12, #3}]] &, {negStyles, {"g = 0.3", "g = 0.5", "g = 0.7"}, {0.16, 0.10, 0.04}}],
   PlotLabel -> "Self-consistent kernel, lambda < 0: stable where max dPhi/dn < 0"];
f2 = SaveFigure[id, "negative_lambda_stability", fig2];

crossFail = Count[cross[[All, "status"]], "FAIL"];
status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
nDisc = Count[checks[[All, "status"]], "DISCREPANCY"]; nUnres = Count[checks[[All, "status"]], "UNRESOLVED"];
WriteOutputs[id, <|
   "metadata" -> <|"Supplement" -> id, "Owner" -> "Claude (Mathematica); Python reference and JWL-REF-000 read only",
     "Jewel revision" -> "Foundations Rev9 (14 Aug 2026), corpus/jewel-statistics/Jewel_Accessibility_Statistics_Foundations_Rev9.pdf",
     "Corpus PDF sha256" -> Sha256[FileNameJoin[{$RepoRoot, "corpus", "jewel-statistics", "Jewel_Accessibility_Statistics_Foundations_Rev9.pdf"}]],
     "Python reference" -> "analysis/jewel/results.json (sha256 " <> Sha256[FileNameJoin[{$RepoRoot, "analysis", "jewel", "results.json"}]] <> ")",
     "Working precision" -> "30-60 digits (onset solver 40 digits, eps-parametrised)", "Analysis status" -> "EXECUTED"|>,
   "onset_table" -> <|"g" -> gTab, "mu_0.5" -> tab[1/2], "mu_2" -> tab[2]|>,
   "min_chi_c_g001" -> <|"chi_c" -> minG01[[2]], "mu" -> muMin, "ceiling" -> ceil01|>,
   "rev3_grid" -> <|"min" -> rectMin, "max" -> rectMax, "median" -> rectMedian|>,
   "edge_cases_sec_9_4" -> edgeCases, "negative_lambda" -> negCases, "lambda_crit" -> AssociationThread[{"g=0.3", "g=0.5", "g=0.7"}, lamCrit],
   "small_omega" -> smallOm, "peaks" -> peaks, "benchmark" -> <|"U_meV" -> 1000 uEV, "kT_meV" -> 1000 kTeV, "x" -> xB|>,
   "figures" -> {f1, f2}, "verification" -> checks, "cross_validation" -> cross, "validation_status" -> status,
   "report" -> <|
     "A" -> "Discrepancies first (" <> ToString[nDisc] <> ", for the author). (1) Sec. 11.3: lambda < 0 is not inadmissible in general. The slope a reaches zero inside the domain only for |lam| >= g/[2(1 - g)]; below that y hits zero first and the law can be stable. At g = 0.7, lam = -0.5 and -1 (inside the printed test range) dPhi/dn < 0 on the whole domain. The stable band is lam_crit < lam < 0 with lam_crit = " <>
       StringRiffle[MapThread[(fmtS[#2, 3] <> " (g = " <> fmtS[#1, 1] <> ")") &, {{3/10, 1/2, 7/10}, lamCrit}], ", "] <> ". This touches the bound 0 < lam and the in-branch sign falsifier (Secs. 13.5, 14, 21.1). " <>
       "(2) Sec. 11.5: Tr(S^dag S) is not phase-blind for three or more filters. With pairwise moduli fixed it depends on the Bargmann phase. " <>
       "(3) Sec. 12.2: small omega keeps a' > 0 on the whole domain (omega = 0.2, 0.5 at g = 1/2, |lam| = 1), so omega = 0 is not the unique stable case. " <>
       "(4) Sec. 9.4: g = 0.8, lam = 0.1 is still stable at eps = 1e-6 (onset at eps = " <> fmtS[edgeCases[[7]]["eps_onset"], 3] <> "). The theorem holds; the stated numerical confirmation does not. " <>
       "(5) The Rev3 residue (chi <~ 0.8, 55%) in Secs. 8, 9.5, 19 and 21.1. " <> "(6) The '3-8' conservatism factor of chi_safe. " <>
       If[Abs[muMin - 28/100] > 505/100 10^-3, "(7) The location of the eq. 23 minimum: mu = " <> fmtS[muMin, 3] <> ", not 0.28; the minimum is flat and the value 0.35 stands. ", ""] <>
       "Everything else reproduces. Eqs. 1-44 were checked symbolically: the flow, Lemmas 1-3, the edge asymptotics, s*, chi_safe, the self-consistent branch, the conjugate pair, centering and the covariance law.",
     "B" -> "Printed numbers reproduced: all 12 chi_c of Sec. 9.7 (3 d.p.), the Sec. 7.1 peak table, min chi_c = " <> fmtS[minG01[[2]], 4] <> " (eq. 23), the Rev3 range 0.54-1.37 (eq. 16; the extremes do not depend on the unprinted grid), ln 2 - 1/2, the lam bounds 1 and 3/2, the conjugate-pair turnovers 0.86 and 0.17, the Sec. 11.1 calibration 3/4 and Sec. 11.2 row 1, and the whole Sec. 13.6 benchmark: U = " <> fmtS[1000 uEV, 5] <> " meV, k_B T = " <> fmtS[1000 kTeV, 5] <> " meV, x = " <> fmtS[xB, 6] <> ", J_I, lam, and y(1) exact/quadratic/HW. " <>
       "Python overlap: 6 chi_c, 3 a_max and 3 chi at onset agree. The onset n_c agrees with JWL-REF-000 to machine precision. Two independent implementations (JewelCore and the eps solver) agree to 1e-20. " <>
       "Not reproducible from the printed text: the fitted g = 0.7504 and Sec. 11.2 rows 2-3 (the fitted g is not printed; row 2 would need g of about 0.757), and the Rev3 median 0.8 (grid not printed; the median on a 9 x 7 grid is " <> fmtS[rectMedian, 3] <> "). " <>
       "The table's sign convention requires 'n^2 coefficient' c to mean y = 1 - g n - c n^2. Stale cross-references (Secs. 11.5/11.6 for 11.3/11.4, etc.) are editorial and listed in the steering file.",
     "C" -> "For the minimal kernel use chi_safe (proved) or 0.35 (g >= 0.01); never 0.8. The self-consistent kernel stays unconditionally stable for lam > 0, but the claim that lam < 0 is excluded holds only for lam <= lam_crit(g). Near g ~ 0.7, a small negative amplitude, i.e. a law lying above Haldane-Wu, is thermodynamically admissible. " <>
       "So 'in-branch => below Haldane-Wu' is a theorem only together with lam > lam_crit excluded on other grounds. In the benchmark the chain closes lam g0 = J_I = x/2 for every g0 (checked symbolically). lam = 0.44742 needs the imported g0 = 3/4. The running-burden integration reproduces eq. 44 exactly.",
     "D" -> "Open: (i) whether the Sec. 11.3 conclusion should be restated as lam > lam_crit(g), and what fixes lam_crit analytically; (ii) a closed form for chi_c and its g -> 0 limit (chi_c(1e-48) is still decreasing); (iii) whether the Sec. 11 ensemble average removes the Bargmann-phase term, which would rescue the numerical phase result; (iv) the omega bound omega < t*/n_max for the occupation sector; (v) g0 from orbital physics.",
     "E" -> status <> ": " <> ToString[Length[cross]] <> " cross-validation rows and " <> ToString[Length[checks]] <> " checks (" <> ToString[nDisc] <> " DISCREPANCY, " <> ToString[nUnres] <> " UNRESOLVED, no FAIL). Tolerances come from the printed digits: Common.wl, plus rounded2, oneSigPct and row1Lambda declared at the top of this script."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, "; discrepancies: ", nDisc, ")"];
