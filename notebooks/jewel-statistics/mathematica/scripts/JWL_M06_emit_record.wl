(* JWL_M06 emitter -- symbolic derivation of the ideal-FES equation of state
   for a 1D harmonic trap, plus a numeric grid for cross-check against
   src/thermodynamics.py.

   Gate: do not assume EOS-inferred g equals occupation-inferred g. This
   notebook derives the EOS and states exactly where g enters; it does not fit.
*)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M06";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

ClearAll[w, g, x, u, y, w0, u0, s];

(* --- 2. the Jacobian identity: n dx = dw/(w(1+w)), independent of g ------ *)
xOfW = g Log[w] + (1 - g) Log[1 + w];
jacobian = Simplify[(1/(w + g)) D[xOfW, w] - 1/(w (1 + w)),
   Assumptions -> {w > 0, 0 < g < 1}];
jacobianCancels = TrueQ[Simplify[jacobian == 0, Assumptions -> {w > 0, 0 < g < 1}]];
If[! jacobianCancels,
  JewelRunner`JewelFail[id, 2, "n dx did not reduce to dw/(w(1+w)): " <> ToString[jacobian]]];
JewelRunner`JewelStage[2, "Jacobian identity holds: n dx = dw/(w(1+w)), g cancels"];

(* --- 3. particle number is g-independent -------------------------------- *)
numberIntegral = Integrate[1/(w (1 + w)), {w, w0, Infinity}, Assumptions -> w0 > 0];
(* in terms of u0 = Log[w0/(1+w0)] this is -u0, so N = -t u0 and s = E^u0 *)
numberInU = Simplify[numberIntegral + Log[w0/(1 + w0)], Assumptions -> w0 > 0];
numberIsGFree = TrueQ[Simplify[numberInU == 0, Assumptions -> w0 > 0]];
If[! numberIsGFree,
  JewelRunner`JewelFail[id, 3, "N integral did not reduce to -u0: " <> ToString[numberInU]]];
JewelRunner`JewelStage[3, "N = -t u0, so s = Exp[-N/t] carries no g"];

(* --- 4. the energy integral: dilogarithm -------------------------------- *)
(* with x = -Log[1-E^u] + g u, the energy integrand is x du, and
   D[PolyLog[2, E^u], u] == -Log[1 - E^u].                                  *)
dilogCheck = Simplify[D[PolyLog[2, E^u], u] + Log[1 - E^u], Assumptions -> u < 0];
dilogHolds = TrueQ[Simplify[dilogCheck == 0, Assumptions -> u < 0]];
If[! dilogHolds,
  JewelRunner`JewelFail[id, 4, "dilogarithm antiderivative check failed: " <> ToString[dilogCheck]]];
JewelRunner`JewelStage[4, "energy integral closes on PolyLog[2, s]"];

(* --- 5. assembled equation of state ------------------------------------- *)
eosReduced[yy_, gg_] := gg yy/2 + Log[1 - E^-yy] + (Pi^2/6 - PolyLog[2, E^-yy])/yy;
universalPart[yy_] := Log[1 - E^-yy] + (Pi^2/6 - PolyLog[2, E^-yy])/yy;

(* g enters ONLY through the linear term *)
gLinearity = Simplify[eosReduced[y, g] - universalPart[y] - g y/2];
gEntersLinearlyOnly = TrueQ[Simplify[gLinearity == 0]];
If[! gEntersLinearlyOnly,
  JewelRunner`JewelFail[id, 5, "g did not separate linearly: " <> ToString[gLinearity]]];

(* limits *)
boseDegenerate = Limit[y eosReduced[y, 0], y -> Infinity];      (* expect Pi^2/6 *)
fermiDegenerate = Limit[eosReduced[y, 1]/y, y -> Infinity];     (* expect 1/2    *)
boseOK = TrueQ[Simplify[boseDegenerate == Pi^2/6]];
fermiOK = TrueQ[Simplify[fermiDegenerate == 1/2]];
If[! (boseOK && fermiOK),
  JewelRunner`JewelFail[id, 5, "degenerate limits wrong: bose -> " <> ToString[boseDegenerate] <>
    ", fermi -> " <> ToString[fermiDegenerate]]];
JewelRunner`JewelStage[5, "g separates linearly; limits: Bose -> Pi^2/6, Fermi -> y/2"];

(* --- 6. numeric grid for the Python cross-check ------------------------- *)
ys = {0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 60.0};
gs = {0.0, 0.2, 0.5, 0.8, 1.0};
grid = Flatten[Table[{yy, gg, N[eosReduced[yy, gg], 20],
                      N[D[eosReduced[Y, gg], Y] /. Y -> yy, 20]}, {yy, ys}, {gg, gs}], 1];
If[! AllTrue[Flatten[grid[[All, {3, 4}]]], NumericQ],
  JewelRunner`JewelFail[id, 6, "EOS grid produced nonnumeric values"]];
outDir = JewelRunner`JewelOutDir[id];
Export[FileNameJoin[{outDir, "JWL_M06_eos_grid.csv"}],
  Prepend[grid, {"y_N_over_t", "g", "E_over_NkT", "dE_dy"}], "CSV"];
JewelRunner`JewelStage[6, "wrote JWL_M06_eos_grid.csv (", Length[grid], " rows)"];

record = <|
  "record_stem" -> "eos_consistency",
  "notebook" -> "JWL_M06_EOS_Symbolic_Consistency.nb",
  "stage" -> "mathematica_eos_symbolic_consistency",
  "emitter" -> "mathematica/scripts/JWL_M06_emit_record.wl",
  "model" -> "Ideal fractional-exclusion gas in a 1D harmonic trap, semiclassical \
limit (constant density of states 1/(hbar omega)).",
  "jacobian_identity" -> jacobianCancels,
  "number_integral_is_g_independent" -> numberIsGFree,
  "dilogarithm_antiderivative" -> dilogHolds,
  "g_enters_linearly_only" -> gEntersLinearlyOnly,
  "bose_degenerate_limit" -> ToString[boseDegenerate, InputForm],
  "fermi_degenerate_limit" -> ToString[fermiDegenerate, InputForm],
  "s_of_N" -> "s == Exp[-N/t], independent of g",
  "eos" -> "E/(N k_B T) == (g/2)(N/t) + Log[1 - Exp[-N/t]] + (Pi^2/6 - PolyLog[2, Exp[-N/t]])/(N/t)",
  "universal_part" -> ToString[universalPart[y], InputForm],
  "exclusion_part" -> "g*y/2",
  "level_convention_note" -> "With eps_k = k hbar omega the closed form exceeds a \
direct level sum by exactly 1/(2t) per particle, independent of g. With the \
midpoint convention eps_k = (k+1/2) hbar omega it matches. The offset is \
constant in N, so it does not touch the slope and therefore does not touch g.",
  "gate_finding" -> "g enters the energy per particle ONLY through (g/2)(N/t). \
The EOS therefore determines g through the SLOPE of E/N against N at fixed T, \
not through its magnitude. An EOS-inferred g and an occupation-inferred g are \
different measurements of the same parameter and may disagree; that tension is \
the observable, and must be reported rather than assumed away.",
  "cross_check" -> "JWL_M06_eos_grid.csv is compared against \
src/thermodynamics.py by tests/test_eos_consistency.py at a tolerance of 1e-10.",
  "validation_passed" -> (jacobianCancels && numberIsGFree && dilogHolds &&
                          gEntersLinearlyOnly && boseOK && fermiOK),
  "gate" -> "Report EOS/occupation tension instead of assuming equality.",
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[7, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
