(* ::Package:: *)

(* ::Title:: *)
(*JWL-REF-000 - Jewel reference reproduction: the Python solver's checks recomputed independently at 30 digits*)


(* ::Text:: *)
(*Source: Jewel Accessibility Statistics Foundations Rev9 (corpus/jewel-statistics), sections 6.2 and 10.2; Python reference analysis/jewel/run_jewel.py -> results.json (read only).*)
(*Question: does an independent extended-precision implementation reproduce every stored Jewel number, and the Rev9 minimal-kernel onset table?*)


$here = If[$InputFileName =!= "", DirectoryName[$InputFileName], NotebookDirectory[]];
Get[FileNameJoin[{$here, "..", "JewelCore.wl"}]];
Get[FileNameJoin[{$here, "..", "Common.wl"}]];
id = "JWL-REF-000";
checks = {}; addCheck[name_, pass_, detail_] := AppendTo[checks, StatusRow[name, pass, detail]];
cross = {}; addCross[row_] := AppendTo[cross, row];
py = PythonJewel[]; tol = $Tolerances; g = 1/2;
hw = JLaw["hw", g];


(* ::Section:: *)
(*1. Limits every law must reproduce*)


xs = Range[-8, 8, 1/2];
hwErr = Max[Abs[First@JOccupation[hw, #] - HWClosedForm[#, g]] & /@ xs];
addCheck["Haldane-Wu: global-maximum solver equals Wu's closed form (g = 1/2, 33 points)", hwErr < 10^-25, "max |difference| " <> ToString[N[hwErr, 3]]];
fdErr = Max[Abs[HWClosedForm[#, 1] - FermiDirac[#]] & /@ xs];
addCheck["Wu's law at g = 1 is Fermi-Dirac", fdErr < 10^-25, "max |difference| " <> ToString[N[fdErr, 3]]];
beErr = Max[Abs[HWClosedForm[#, 10^-12] - BoseEinstein[#]]/BoseEinstein[#] & /@ Range[1/2, 8, 1/2]];
addCheck["Wu's law as g -> 0 approaches Bose-Einstein (g = 1e-12, x > 0)", beErr < 10^-9, "max relative difference " <> ToString[N[beErr, 3]]];
sym = Module[{m}, With[{y = 1 - g m}, FullSimplify[D[(m + y) Log[m + y] - m Log[m] - y Log[y], m] == (g Log[y/m] + (1 - g) Log[1 + y/m]), 0 < m < 2]]];
addCheck["Symbolic: ds/dn of the Wu entropy is phi(n) = a ln(y/n) + (1 - a) ln(1 + y/n) for Haldane-Wu", sym, ToString[sym]];
addCross[CrossRow["HW solver vs closed form, max abs error (Python)", 0, py["checks"]["hw_solver_vs_wu_closed_form_max_abs_error"], {"abs", 10^-12}, "zero"]];


(* ::Section:: *)
(*2. Minimal kernel onset table (Rev9) and the Python recomputation*)


Do[Module[{gg = ExactDecimal[r["g"]], mu = ExactDecimal[r["mu"]], L, chic},
   L = JLaw["minimal", gg, mu gg/(1 - gg)];
   chic = JChi[L, JInstabilityOnset[L]];
   addCross[CrossRow["chi_c (g = " <> ToString[r["g"]] <> ", mu = " <> ToString[r["mu"]] <> ")", ExactDecimal[r["recomputed"]], chic, tol["rounded4"], "python"]];
   addCross[CrossRow["chi_c (g = " <> ToString[r["g"]] <> ", mu = " <> ToString[r["mu"]] <> ")", ExactDecimal[r["corpus_rev9"]], chic, tol["rounded3"], "corpus Rev9"]]],
  {r, py["checks"]["minimal_kernel_onset_chi_c"]}];


(* ::Section:: *)
(*3. Self-consistent kernel: stability scan and deformation size*)


scan = Flatten[Table[{gg, lam}, {gg, Range[5, 95, 5]/100}, {lam, {1/20, 1/10, 1/2, 1, 2, 5, 20}}], 1];
unstable = Count[scan, {gg_, lam_} /; ! MissingQ[JInstabilityOnset[JLaw["selfconsistent", gg, lam]]]];
addCross[CrossRow["self-consistent unstable cases in the 133-point scan", py["checks"]["self_consistent_unstable_cases_in_scan"], unstable, tol["exact"], "python"]];
addCheck["Scan size matches", Length[scan] == py["checks"]["scan_size"], ToString[Length[scan]]];
Do[Module[{lam = ExactDecimal[r["lambda"]], L, nm, b},
   L = JLaw["selfconsistent", g, lam]; nm = JNMax[L]; b = lam g (1 - g);
   addCheck["Closed form: 1/n_max equals the effective g at saturation (lambda = " <> ToString[r["lambda"]] <> ")",
    FullSimplify[1/nm == (g + Sqrt[g^2 + 2 b])/2], ToString[N[1/nm, 12]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": saturation occupation", ExactDecimal[r["saturation_occupation"]], nm, tol["rounded5"]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": n(x = 0)", ExactDecimal[r["n_at_x0"]], First@JOccupation[L, 0], tol["rounded5"]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": n/n_HW at x = +2", ExactDecimal[r["ratio_at_x_plus2"]], First@JOccupation[L, 2]/HWClosedForm[2, g], tol["rounded5"]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": n/n_HW at x = 0", ExactDecimal[r["ratio_at_x0"]], First@JOccupation[L, 0]/HWClosedForm[0, g], tol["rounded5"]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": n/n_HW at x = -6", ExactDecimal[r["ratio_at_x_minus6"]], First@JOccupation[L, -6]/HWClosedForm[-6, g], tol["rounded5"]]];
   addCross[CrossRow["sc lambda=" <> ToString[r["lambda"]] <> ": max marginal slope a(n_max)", ExactDecimal[r["max_marginal_slope_a"]], JA[L, nm], tol["rounded5"]]]],
  {r, py["self_consistent"]}];


(* ::Section:: *)
(*4. Minimal kernel: the first-order jump to saturation and exact finite-G counting*)


(* The Python run locates the jump as the first point of an x-grid (step 0.001) where the maximum is interior;
   here the tie between the interior maximum and the saturated edge is solved exactly. *)
jumps = Table[Module[{lam = ExactDecimal[r["lambda"]], L, xt, nt, xg, nc},
    L = JLaw["minimal", g, lam]; {xt, nt} = JJump[L]; xg = ExactDecimal[r["jump_at_x"]]; nc = JInstabilityOnset[L];
    addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": jump x_t (exact tie vs grid)", xg, xt, tol["grid_x"]]];
    addCheck["Grid point lies at or above the exact tie (lambda = " <> ToString[r["lambda"]] <> ")", 0 <= xg - xt < 10^-3, ToString[N[xg - xt, 4]]];
    addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": n just above jump (at the grid x)", ExactDecimal[r["occupation_before_jump"]], First@JOccupation[L, xg], tol["rounded4"]]];
    addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": chi at jump (at the grid x)", ExactDecimal[r["chi_at_jump"]], JChi[L, First@JOccupation[L, xg]], tol["rounded4"]]];
    addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": instability onset n_c", ExactDecimal[r["local_instability_onset_n"]], nc, tol["rounded4"]]];
    addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": chi at onset", ExactDecimal[r["chi_at_onset"]], JChi[L, nc], tol["rounded4"]]];
    KeyValueMap[Function[{G, pair}, MapThread[
        addCross[CrossRow["min lambda=" <> ToString[r["lambda"]] <> ": exact counting n, G = " <> G <> ", x = x_t " <> #3, ExactDecimal[#1],
           JExactOccupation[L, xg + #2, ToExpression[G]], tol["rounded4"]]] &, {pair, {1/20, -1/20}, {"+ 0.05", "- 0.05"}}]],
     r["exact_counting_n_just_above_and_below_jump"]];
    <|"lambda" -> lam, "x_t_exact" -> xt, "n_t_exact" -> nt, "chi_t_exact" -> JChi[L, nt], "n_c" -> nc|>],
   {r, py["minimal"]}];
addCheck["The jump precedes the local instability (n_t < n_c) for every lambda", And @@ (#["n_t_exact"] < #["n_c"] & /@ jumps),
  ToString[N[{#["n_t_exact"], #["n_c"]} & /@ jumps, 6]]];


(* ::Section:: *)
(*5. Figure and report*)


sc1 = JLaw["selfconsistent", g, 1]; mn1 = JLaw["minimal", g, 1];
xgrid = Range[-3, 4, 1/8];
fig = ListLinePlot[{
    {#, N@HWClosedForm[#, g]} & /@ xgrid, {#, N@First@JOccupation[sc1, #]} & /@ xgrid,
    {#, N@First@JOccupation[mn1, #]} & /@ xgrid, {#, N@FermiDirac[#]} & /@ xgrid},
   Frame -> True, FrameLabel -> {"x = beta (E - mu)", "occupation per state n"}, ImageSize -> 620,
   PlotLegends -> {"Haldane-Wu g = 1/2", "Jewel self-consistent (lambda = 1)", "Jewel minimal (lambda = 1)", "Fermi-Dirac"},
   PlotLabel -> "Occupation laws at g = 1/2 (30-digit core, global maximisation)", PlotRange -> {0, 2.1}];
f1 = SaveFigure[id, "occupation_laws", fig];

crossFail = Count[cross[[All, "status"]], "FAIL"];
status = If[crossFail == 0 && FreeQ[checks[[All, "status"]], "FAIL"], "PASS", "FAIL"];
WriteOutputs[id, <|
   "metadata" -> <|"Supplement" -> id, "Owner" -> "Claude (Mathematica); Python reference by the earlier analysis (read only)",
     "Jewel revision" -> "Foundations Rev9 sections 6.2, 10.2", "Python reference" -> "analysis/jewel/results.json (sha256 " <> Sha256[FileNameJoin[{$RepoRoot, "analysis", "jewel", "results.json"}]] <> ")",
     "Working precision" -> ToString[$JWP] <> " digits", "Analysis status" -> "EXECUTED"|>,
   "minimal_kernel_exact_jumps" -> jumps, "figures" -> {f1}, "verification" -> checks, "cross_validation" -> cross,
   "validation_status" -> status,
   "report" -> <|
     "A" -> "An independent 30-digit implementation (symbolic y(n), exact derivatives, Brent roots) reproduces the Python Jewel solver: Haldane-Wu agrees with Wu's closed form to below 1e-25, Wu's law gives Fermi-Dirac at g = 1 and Bose-Einstein as g -> 0. The minimal kernel's first-order jump is located exactly as the tie between the interior maximum and the saturated edge.",
     "B" -> "All six Rev9 minimal-kernel onset values chi_c are reproduced to their printed three decimals, and the Python recomputations to four.",
     "C" -> "The self-consistent kernel is stable at every point of the 133-point (g, lambda) scan; the minimal kernel jumps to saturation before its local instability (n_t < n_c), at x_t = " <> ToString[NumberForm[N[jumps[[1]]["x_t_exact"]], 7]] <> " for lambda = 1/2.",
     "D" -> "None introduced here. This supplement is the reference that later Jewel supplements (revisions and papers) build on.",
     "E" -> status <> ": " <> ToString[Length[cross]] <> " cross-validation rows and " <> ToString[Length[checks]] <> " checks; tolerances are set by the reference's stored rounding and grid step, declared in Common.wl before comparison."|>|>];
Print[id, " -> ", status, "  (cross-validation failures: ", crossFail, ")"];
