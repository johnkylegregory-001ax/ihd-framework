(* ::Package:: *)

(* ::Title:: *)
(*JewelCore - Jewel accessibility statistics at extended precision (independent of analysis/jewel/jewel.py)*)


(* ::Text:: *)
(*Wu counting W = Gamma(N + d)/(Gamma(N + 1) Gamma(d)), d = G y(n), n = N/G (Foundations Rev9 sections 6.2, 10.2).*)
(*Available fractions: Haldane-Wu y = 1 - g n; minimal local y = (1 - g n) exp(-chi), chi = mu[-ln(1 - g n) - g n], mu = lam (1 - g)/g;*)
(*self-consistent y = 1 - g n - (lam/2) g (1 - g) n^2. x = beta (E - mu_chem). Every function takes exact or high-precision input.*)


BeginPackage["JewelCore`"];

$JWP::usage = "Working precision for the Jewel core (30 digits).";
JLaw::usage = "JLaw[name, g, lam] with name \"hw\", \"minimal\" or \"selfconsistent\".";
JY::usage = "JY[law, n] available fraction y(n).";
JA::usage = "JA[law, n] marginal slope a = -dy/dn.";
JChi::usage = "JChi[law, n] excess depth of the minimal kernel.";
JNMax::usage = "JNMax[law] occupation at which y reaches zero.";
JEntropy::usage = "JEntropy[law, n] leading-order entropy per state s(n).";
JPhi::usage = "JPhi[law, n] = ds/dn; stationary occupations solve JPhi = x.";
JDPhi::usage = "JDPhi[law, n] = d^2 s/dn^2 (analytic).";
JOccupation::usage = "JOccupation[law, x] -> {n, atEdge}: global maximiser of s(n) - x n on (0, n_max].";
JStationary::usage = "JStationary[law, x] interior root of JPhi = x (lowest branch).";
JInstabilityOnset::usage = "JInstabilityOnset[law] lowest n where JDPhi turns positive, or Missing[].";
JJump::usage = "JJump[law] -> {x_t, n_t}: where the interior maximum ties with the saturated edge.";
JExactOccupation::usage = "JExactOccupation[law, x, G] integer argmax of ln W(N) - x N with exact LogGamma counting.";
HWClosedForm::usage = "HWClosedForm[x, g] Wu's n = 1/(w + g), w^g (1 + w)^(1 - g) = e^x.";
BoseEinstein::usage = "BoseEinstein[x] = 1/(e^x - 1)."; FermiDirac::usage = "FermiDirac[x] = 1/(e^x + 1).";
JReferenceTable::usage = "JReferenceTable[xs] screening table: BE (x > 0 only), FD, Haldane-Wu (g = 1/2) and both Jewel kernels (g = 1/2, lam = 1).";

Begin["`Private`"];

$JWP = 30;
num[v_] := SetPrecision[v, Infinity];

(* Each law carries its functions, built once from the symbolic y(n): derivatives are exact, evaluation is numeric. *)
JLaw[name_String, g_, lam_ : 0] := JLaw[name, g, lam] = Module[{gg = num[g], ll = num[lam], m, y, a, phi},
   y = Switch[name,
     "hw", 1 - gg m,
     "minimal", (1 - gg m) Exp[-ll (1 - gg)/gg (-Log[1 - gg m] - gg m)],
     "selfconsistent", 1 - gg m - ll/2 gg (1 - gg) m^2];
   a = Simplify[-D[y, m]];
   phi = a Log[y/m] + (1 - a) Log[1 + y/m];
   <|"name" -> name, "g" -> gg, "lam" -> ll,
     "y" -> Function @@ {m, y}, "a" -> Function @@ {m, a}, "phi" -> Function @@ {m, phi},
     "dphi" -> Function @@ {m, Simplify[D[phi, m]]}|>];

JY[L_, n_] := L["y"][n];
JA[L_, n_] := L["a"][n];
JChi[L_, n_] := L["lam"] (1 - L["g"])/L["g"] (-Log[1 - L["g"] n] - L["g"] n);
JNMax[L_] := With[{g = L["g"], b = L["lam"] L["g"] (1 - L["g"])},
   If[L["name"] === "selfconsistent" && L["lam"] > 0, (Sqrt[g^2 + 2 b] - g)/b, 1/g]];

xlx[v_] := If[v == 0, 0, v Log[v]];
JEntropy[L_, n_] := With[{y = JY[L, n]}, xlx[n + y] - xlx[n] - xlx[y]];
JPhi[L_, n_] := L["phi"][n];
JDPhi[L_, n_] := L["dphi"][n];

brent[f_, lo_, hi_] := Module[{v}, v /. FindRoot[f[v], {v, lo, hi}, Method -> "Brent",
     WorkingPrecision -> $JWP, AccuracyGoal -> $JWP - 6, PrecisionGoal -> $JWP - 6]];

(* log-dense sample of (0, n_max), used only to bracket roots; the roots are polished at $JWP *)
sample[L_, m_ : 1200] := With[{nm = JNMax[L]}, Join[
    Table[nm/2 10^(-k), {k, 12, 0, -12/(m/2)}], Table[nm (1 - 10^(-k)/2), {k, 0, 12, 12/(m/2)}]]];

(* phi decreases from +infinity on (0, n_c) (n_c = instability onset, or n_max for a stable law),
   so the stable root is bracketed on that interval without sampling. *)
JStationary[L_, x_] := Module[{nm = JNMax[L], nc = JInstabilityOnset[L], hi, lo, xx = num[x]},
   hi = If[MissingQ[nc], nm (1 - 10^-20), nc];
   lo = nm 10^-20;
   If[N[JPhi[L, hi] - xx, $JWP] > 0, Missing["NoStationaryPoint"], brent[JPhi[L, #] - xx &, lo, hi]]];

JOccupation[L_, x_] := Module[{nm = JNMax[L], ns, obj, i, root, xx = num[x]},
   ns = N[sample[L]];
   obj = (JEntropy[L, #] - xx #) & /@ ns;
   i = First@Ordering[obj, -1];
   If[i == Length[ns], Return[{nm, True}]];
   root = brent[JPhi[L, #] - xx &, num[ns[[Max[i - 1, 1]]]], num[ns[[Min[i + 1, Length[ns]]]]]];
   If[JEntropy[L, root] - xx root < -xx nm, {nm, True}, {root, False}]];

JInstabilityOnset[L_] := JInstabilityOnset[L] = Module[{ns = N[sample[L, 4000]], d, i},
   d = JDPhi[L, #] & /@ ns;
   i = SelectFirst[Range[Length[ns] - 1], d[[#]] < 0 && d[[# + 1]] >= 0 &];
   If[MissingQ[i], Missing["Stable"], brent[JDPhi[L, #] &, num[ns[[i]]], num[ns[[i + 1]]]]]];

(* the jump: s(n) - x n at the interior stationary point equals the saturated value -x n_max.
   The stable branch exists only for x above phi(n_c), n_c the instability onset, so the bracket starts there. *)
JJump[L_, Optional[{xlo_, xhi_}, {-6, 1}]] := Module[{nm = JNMax[L], nc = JInstabilityOnset[L], lo, gap},
   lo = If[MissingQ[nc], num[xlo], JPhi[L, nc] + 10^-25];
   gap[x_?NumericQ] := Module[{n = JStationary[L, x]}, JEntropy[L, n] - x n + x nm];
   With[{xt = brent[gap, lo, num[xhi]]}, {xt, JStationary[L, xt]}]];

(* vectorised machine-precision argmax over all N, then the decision is re-made at $JWP among the
   +-50 neighbours of the machine maximum (ln W ~ G s, so machine rounding could only flip near-ties) *)
JExactOccupation[L_, x_, G_Integer] := Module[{Ns, d, ok, lnw, k, cand, dc, lc},
   Ns = N@Range[1, Floor[G JNMax[L]]];
   d = Quiet[G JY[L, Ns/G]];
   ok = Positive /@ Re[d];
   {Ns, d} = {Pick[Ns, ok], Pick[d, ok]};
   lnw = LogGamma[Ns + d] - LogGamma[Ns + 1] - LogGamma[d] - N[x] Ns;
   k = First@Ordering[lnw, -1];
   cand = Round[Ns[[Max[1, k - 50] ;; Min[Length[Ns], k + 50]]]];
   dc = G JY[L, N[cand/G, $JWP]];
   lc = MapThread[If[#2 > 0, LogGamma[#1 + #2] - LogGamma[#1 + 1] - LogGamma[#2] - num[x] #1, -Infinity] &, {cand, dc}];
   cand[[First@Ordering[lc, -1]]]/G];

HWClosedForm[x_, g_] := Module[{lw, gg = num[g], xx = num[x]},
   (* f(lw) = g lw + (1 - g) ln(1 + e^lw) - x: the root lies in [min(x/g, x) - 40, x + 40] *)
   lw = brent[gg # + (1 - gg) Log[1 + Exp[#]] - xx &, Min[xx/gg, xx] - 40, xx + 40];
   1/(Exp[lw] + gg)];

BoseEinstein[x_] := 1/(Exp[num[x]] - 1); FermiDirac[x_] := 1/(Exp[num[x]] + 1);

JReferenceTable[xs_List] := Module[{hw = JLaw["hw", 1/2], sc = JLaw["selfconsistent", 1/2, 1],
    mn = JLaw["minimal", 1/2, 1]},
   Table[<|"x" -> x, "bose_einstein" -> If[x > 0, N[BoseEinstein[x], $JWP], Missing["Diverges", "BE needs x > 0"]], "fermi_dirac" -> N[FermiDirac[x], $JWP],
     "fd_from_wu_g1" -> HWClosedForm[x, 1], "haldane_wu_g_half" -> HWClosedForm[x, 1/2],
     "jewel_selfconsistent" -> First@JOccupation[sc, x], "jewel_minimal" -> First@JOccupation[mn, x],
     "entropy_selfconsistent" -> N[JEntropy[sc, First@JOccupation[sc, x]], $JWP]|>, {x, xs}]];

End[];
EndPackage[];
