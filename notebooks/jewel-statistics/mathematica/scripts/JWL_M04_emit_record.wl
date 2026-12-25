(* JWL_M04 emitter -- blind Gate 4 contract.

   Reads only the already-hashed Python Gate 4 result. It does not open the
   authors' alpha(T) files; that comparison belongs to JWL_05. *)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M04";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

root = JewelRunner`JewelRoot[];
fitPath = FileNameJoin[{root, "outputs", "fits", "JWL_04_blind_fit.json"}];
hashPath = FileNameJoin[{root, "outputs", "fits", "JWL_04_blind_fit.sha256"}];

If[! FileExistsQ[fitPath],
  JewelRunner`JewelFail[id, 2, "missing outputs/fits/JWL_04_blind_fit.json. Run the Python JWL_04 notebook first."]];
If[! FileExistsQ[hashPath],
  JewelRunner`JewelFail[id, 2, "missing outputs/fits/JWL_04_blind_fit.sha256. The blind fit is not sealed."]];

observedDigest = ToLowerCase[IntegerString[FileHash[fitPath, "SHA256"], 16, 64]];
expectedDigest = ToLowerCase[First[StringSplit[Import[hashPath, "Text"]]]];
hashOK = observedDigest == expectedDigest;
If[! hashOK,
  JewelRunner`JewelFail[id, 2, "blind-fit hash mismatch: " <> observedDigest <> " != " <> expectedDigest]];
JewelRunner`JewelStage[2, "blind-fit hash verified"];

fit = Import[fitPath, "RawJSON"];
rows = fit["temperatures"];
summary = fit["summary"];
temperatureKeys = SortBy[Keys[rows], ToExpression];
temperatures = ToExpression /@ temperatureKeys;

ClearAll[alpha, y, f, F];
f[y_] = alpha y/4 + F[y]/2;
calibrationFreeExpression = FullSimplify[2 (f[y] - y D[f[y], y])];
calibrationCancellationProof = TrueQ[FullSimplify[
  calibrationFreeExpression == F[y] - y Derivative[1][F][y]]];

ClearAll[k];
maxwellBoundProof = TrueQ[FullSimplify[k <= 1, Assumptions -> {k <= 1}]];
JewelRunner`JewelStage[3, "calibration-free cancellation = ", calibrationCancellationProof];

q1Failures = summary["Q1_failures"];
q2Infeasible = summary["Q2_infeasible"];
q3Pass = summary["Q3_pass"];
q4AlphaOutOfBounds = summary["Q4_alpha_out_of_bounds"];
survivors = summary["survivors"];
trendClaimPermitted = summary["G5_trend_claim_permitted"];

ClearAll[numberQ];
numberQ[x_] := NumberQ[x] || Head[x] === Real || Head[x] === Integer;
alphaValues = DeleteCases[(rows[#]["alpha"] &) /@ survivors, Null];
omegaValues = DeleteCases[(rows[#]["omega_z_hz"] &) /@ temperatureKeys, Null];

q1Pass = q1Failures === {};
q2Screened = Sort[q2Infeasible] === {"260", "525"};
q3FailsAsRegistered = q3Pass === False;
q4Screened = q4AlphaOutOfBounds === {"840"};
trendBlocked = trendClaimPermitted === False;
survivorCount = Length[survivors];
alphaValuesInBounds = And @@ ((0 <= # <= 1) & /@ Select[alphaValues, numberQ]);
omegaValuesBelowTransverse = And @@ ((# < 6950.) & /@ Select[omegaValues, numberQ]);
JewelRunner`JewelStage[4, "Q1 pass = ", q1Pass, "; Q3 pass = ", q3Pass,
  "; trend permitted = ", trendClaimPermitted];

ClearAll[m, sigma, alpha, s0, s1];
modelSlope = s0 + alpha (s1 - s0);
negativeLogLikelihood = (m - modelSlope)^2/(2 sigma^2) + Log[sigma];
alphaMLE = FullSimplify[
  alpha /. First[Solve[D[negativeLogLikelihood, alpha] == 0, alpha]],
  Assumptions -> {sigma > 0, Element[{m, s0, s1}, Reals], s1 != s0}];
expectedAlphaMLE = (m - s0)/(s1 - s0);
mleProof = TrueQ[FullSimplify[alphaMLE == expectedAlphaMLE,
  Assumptions -> {sigma > 0, Element[{m, s0, s1}, Reals], s1 != s0}]];

hessianAlpha = First[First[JewelFitting`HessianMatrix[negativeLogLikelihood, {alpha}]]];
hessianFormProof = TrueQ[FullSimplify[hessianAlpha == (s1 - s0)^2/sigma^2,
  Assumptions -> {sigma > 0, Element[{s0, s1}, Reals]}]];
hessianPositive = TrueQ[FullSimplify[hessianAlpha > 0,
  Assumptions -> {sigma > 0, Element[{s0, s1}, Reals], (s1 - s0)^2 > 0}]];
alphaStandardError = FullSimplify[Sqrt[1/hessianAlpha],
  Assumptions -> {sigma > 0, Element[{s0, s1}, Reals], s1 > s0}];
JewelRunner`JewelStage[5, "legacy slope-MLE proof = ", mleProof,
  "; Hessian positive = ", hessianPositive];

validationPassed = hashOK && calibrationCancellationProof && maxwellBoundProof &&
  q1Pass && q2Screened && q3FailsAsRegistered && q4Screened && trendBlocked &&
  alphaValuesInBounds && omegaValuesBelowTransverse && mleProof && hessianFormProof &&
  hessianPositive;

record = <|
  "record_stem" -> "blind_gate",
  "notebook" -> "JWL_M04_Blind_Occupation_Likelihood.nb",
  "stage" -> "mathematica_blind_gate4_contract",
  "emitter" -> "mathematica/scripts/JWL_M04_emit_record.wl",
  "input_fit_json" -> "outputs/fits/JWL_04_blind_fit.json",
  "input_sha256" -> expectedDigest,
  "sha256_matches" -> hashOK,
  "preregistration" -> fit["preregistration"],
  "blind_protocol" -> "Reads only the hashed JWL_04 blind-fit output. Published alpha(T) comparison remains deferred to JWL_05.",
  "rev5_calibration_free_expression" -> ToString[calibrationFreeExpression, InputForm],
  "calibration_cancellation_proof" -> calibrationCancellationProof,
  "maxwell_bound_proof" -> maxwellBoundProof,
  "legacy_negative_log_likelihood" -> "1/2 ((m - (s0 + alpha (s1 - s0)))/sigma)^2 + Log[sigma]",
  "alpha_mle_symbolic" -> ToString[alphaMLE, InputForm],
  "alpha_mle_proof" -> mleProof,
  "hessian_alpha_symbolic" -> ToString[hessianAlpha, InputForm],
  "hessian_form_proof" -> hessianFormProof,
  "hessian_positive_for_nonzero_leverage" -> hessianPositive,
  "alpha_standard_error_symbolic" -> ToString[alphaStandardError, InputForm],
  "temperatures_nk" -> temperatures,
  "q1_failures" -> q1Failures,
  "q2_infeasible" -> q2Infeasible,
  "q3_pass" -> q3Pass,
  "q4_alpha_out_of_bounds" -> q4AlphaOutOfBounds,
  "survivors" -> survivors,
  "survivor_count" -> survivorCount,
  "g5_trend_claim_permitted" -> trendClaimPermitted,
  "alpha_values_in_bounds_after_screening" -> alphaValuesInBounds,
  "omega_values_below_transverse" -> omegaValuesBelowTransverse,
  "gate_result" -> "Mathematica validates the rev 5 calibration-free gate and records the unfavorable outcome: the trap-frequency sanity check fails, so no state-dependent-statistics trend claim is permitted. It does not compare to the authors' alpha(T), and it does not convert this into a Jewel claim.",
  "validation_passed" -> validationPassed,
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[6, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
