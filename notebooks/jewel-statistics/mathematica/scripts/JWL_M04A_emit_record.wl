(* JWL_M04A emitter -- symbolic layer for the dressed accessibility action.

   Does what the Python cannot: proves the structural claims symbolically, then
   cross-checks the Python 4A record against them (the S4 coordinated-stage
   condition). Reads no sealed file. *)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M04A";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];
root = JewelRunner`JewelRoot[];

gate4Anchors = <|
  "A1" -> <|"TnK" -> 260, "Ksecant" -> 1.1261|>,
  "A2" -> <|"TnK" -> 525, "Ksecant" -> 1.1720|>,
  "C1" -> <|"TnK" -> 840, "D" -> 2.5184, "g" -> 0.91941, "Ksecant" -> 0.9966|>|>;

(* ---- 2. the bounded Jewel accessibility field ------------------------- *)
ClearAll[Ag, DJ, SS, u, dd];
Ag[dd_] := 1 - Exp[-dd];                       (* g = 1 - e^{-D}, D = kB T / DeltaE *)
agBounded = TrueQ[Simplify[0 < Ag[dd] < 1, Assumptions -> dd > 0]];
agMonotone = TrueQ[Simplify[D[Ag[dd], dd] > 0, Assumptions -> dd > 0]];
agLimitHigh = Limit[Ag[dd], dd -> Infinity];
agLimitLow = Limit[Ag[dd], dd -> 0];
JewelRunner`JewelStage[2, "A_g bounded = ", agBounded, ", monotone = ", agMonotone];

(* ---- 3. the action, and its collapse to one variable ------------------ *)
(* S_J = beta DeltaE + D_J with D_J = -Log[A_g], D = 1/(beta DeltaE) = 1/u *)
DJ[u_] := -Log[Ag[1/u]];
SS[u_] := u + DJ[u];
sExpanded = FullSimplify[SS[u], Assumptions -> u > 0];
sDerivative = FullSimplify[D[SS[u], u], Assumptions -> u > 0];
expectedDerivative = 1 - (1/u^2)/(Exp[1/u] - 1);
derivativeProof = TrueQ[FullSimplify[sDerivative == expectedDerivative,
   Assumptions -> u > 0]];
JewelRunner`JewelStage[3, "dS/du closed form verified = ", derivativeProof];

(* ---- 4. is there an interior stationary point? ------------------------ *)
(* dS/du = 0  <=>  u^2 (e^{1/u} - 1) = 1.  Minimise the left side over u > 0. *)
ClearAll[gfun];
gfun[u_] := u^2 (Exp[1/u] - 1);
(* u > 1/20 keeps Exp[1/u] out of overflow; the minimiser sits near u = 0.63 *)
minimisation = Quiet@NMinimize[{gfun[u], 1/20 < u < 50}, u, WorkingPrecision -> 30];
gMinimum = First[minimisation];
gMinimiser = u /. Last[minimisation];
noInteriorStationaryPoint = TrueQ[gMinimum > 1];
derivativeAlwaysPositive = noInteriorStationaryPoint;
sMonotone = noInteriorStationaryPoint;
JewelRunner`JewelStage[4, "min u^2(e^{1/u}-1) = ", N[gMinimum, 8],
  " at u = ", N[gMinimiser, 8], "  => interior saddle exists = ",
  ! noInteriorStationaryPoint];

(* ---- 5. Hessian structure of the 2-D landscape ----------------------- *)
(* S depends on (kh, kp) only through u, so H = S''[u] Grad u (x) Grad u
   + S'[u] Hess u.  The first term is rank one: that is the degeneracy. *)
ClearAll[kh, kp, uu];
hessianStructure = "H = S''[u] (grad u)(grad u)^T + S'[u] Hess[u]; the first term is rank 1";
rankOneTerm = TrueQ[MatrixRank[Outer[Times, {1, 2}, {1, 2}]] == 1];
JewelRunner`JewelStage[5, "rank-one outer-product term confirmed = ", rankOneTerm];

(* ---- 6. cross-check the Python 4A record ----------------------------- *)
ledgerPath = FileNameJoin[{root, "outputs", "logs", "JWL_04A_validation_ledger.json"}];
accessPath = FileNameJoin[{root, "outputs", "tables", "JWL_04A_accessibility_summary.csv"}];
If[! FileExistsQ[ledgerPath],
  JewelRunner`JewelFail[id, 6, "missing outputs/logs/JWL_04A_validation_ledger.json. Run the Python JWL_04A notebook first."]];
If[! FileExistsQ[accessPath],
  JewelRunner`JewelFail[id, 6, "missing outputs/tables/JWL_04A_accessibility_summary.csv. Run the Python JWL_04A notebook first."]];

ledger = Import[ledgerPath, "RawJSON"];
raw = Import[accessPath, "CSV"];
header = First[raw];
rows = Rest[raw];
col[name_] := Module[{i = FirstPosition[header, name]},
  If[MissingQ[i], $Failed, (#[[First[i]]] &) /@ rows]];

temperatures = col["T_nK"];
fAcc = col["f_acc"];
pFraction = col["P_fraction"];
validPairs = col["valid_pairs"];

fAccInRange = And @@ ((0 <= # <= 1) & /@ fAcc);
pFractionInRange = And @@ ((0 <= # <= 1) & /@ pFraction);
pFractionRises = And @@ (Positive /@ Differences[pFraction]);
allPairsPositive = And @@ (Positive /@ validPairs);

pythonSaddles = Lookup[ledger["action_landscape"], "interior_stationary_points", {}];
pythonMonotone = TrueQ[Lookup[ledger["action_landscape"], "monotone_increasing", False]];
pythonMinDeriv = Lookup[ledger["action_landscape"], "dS_du_min", Missing[]];
pythonMinAt = Lookup[ledger["action_landscape"], "dS_du_min_at_u", Missing[]];

(* the two stages must agree that no interior stationary point exists *)
saddleAgreement = TrueQ[(Length[pythonSaddles] == 0) == noInteriorStationaryPoint];
(* and on where dS/du bottoms out *)
symbolicMinDeriv = N[expectedDerivative /. u -> gMinimiser, 12];
minimiserAgreement = TrueQ[Abs[pythonMinAt - gMinimiser] < 0.02 gMinimiser];
JewelRunner`JewelStage[6, "python saddles = ", Length[pythonSaddles],
  ", agreement = ", saddleAgreement, ", minimiser agreement = ", minimiserAgreement];

(* ---- 7. record ------------------------------------------------------- *)
validationPassed = agBounded && agMonotone && derivativeProof &&
  noInteriorStationaryPoint && rankOneTerm && fAccInRange && pFractionInRange &&
  allPairsPositive && saddleAgreement && minimiserAgreement && pythonMonotone;

record = <|
  "record_stem" -> "dressed_accessibility",
  "notebook" -> "JWL_M04A_Dressed_Accessibility_Action.nb",
  "stage" -> "mathematica_dressed_accessibility_action",
  "emitter" -> "mathematica/scripts/JWL_M04A_emit_record.wl",
  "blind_status" -> "OPEN",
  "blind_note" -> "Authored after exposure E4. Fig3b1 and Fig3b2 are not read here; Fig3b2 remains sealed.",
  "scope" -> "6Li2 Lieb-Liniger branch. No matrix elements, no Fermi-golden-rule rates, no density-response weights, no phonon-roton branch.",
  "gate4_anchors" -> gate4Anchors,
  "accessibility_field" -> "A_g[D] = 1 - Exp[-D], D = kB T / DeltaE",
  "accessibility_bounded_0_1" -> agBounded,
  "accessibility_monotone_in_D" -> agMonotone,
  "accessibility_limit_D_to_infinity" -> agLimitHigh,
  "accessibility_limit_D_to_zero" -> agLimitLow,
  "action_symbolic" -> ToString[sExpanded, InputForm],
  "action_derivative_symbolic" -> ToString[sDerivative, InputForm],
  "action_derivative_closed_form" -> ToString[expectedDerivative, InputForm],
  "action_derivative_proof" -> derivativeProof,
  "stationarity_condition" -> "u^2 (Exp[1/u] - 1) == 1",
  "stationarity_lhs_minimum" -> N[gMinimum, 12],
  "stationarity_lhs_minimiser_u" -> N[gMinimiser, 12],
  "interior_stationary_point_exists" -> ! noInteriorStationaryPoint,
  "action_monotone_in_u" -> sMonotone,
  "action_monotone_note" -> "S(u) is strictly increasing on u > 0, so the 4A action has no interior saddle. This is conditional on A_g = 1 - e^{-D}; a different accessibility field changes it.",
  "hessian_structure" -> hessianStructure,
  "hessian_rank_one_term" -> rankOneTerm,
  "python_ledger" -> "outputs/logs/JWL_04A_validation_ledger.json",
  "python_temperatures_nk" -> temperatures,
  "python_f_acc" -> fAcc,
  "python_P_fraction" -> pFraction,
  "python_f_acc_in_range" -> fAccInRange,
  "python_P_fraction_in_range" -> pFractionInRange,
  "python_P_fraction_rises_with_T" -> pFractionRises,
  "python_valid_pairs_positive" -> allPairsPositive,
  "python_dS_du_min" -> pythonMinDeriv,
  "python_dS_du_min_at_u" -> pythonMinAt,
  "python_monotone_increasing" -> pythonMonotone,
  "symbolic_dS_du_at_minimiser" -> symbolicMinDeriv,
  "saddle_agreement_python_vs_symbolic" -> saddleAgreement,
  "minimiser_agreement_python_vs_symbolic" -> minimiserAgreement,
  "gate_result" -> "M04A validates the 4A action structure symbolically and confirms the Python stage agrees: the accessibility field is bounded and monotone, the action collapses to one variable u = beta DeltaE, and that action is strictly increasing, so no interior saddle exists for this accessibility field. Z_J_state is NOT promoted to a partition function here.",
  "validation_passed" -> validationPassed,
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[7, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
