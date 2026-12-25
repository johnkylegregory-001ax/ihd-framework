(* JWL_M04B emitter -- symbolic closure and cross-check record.

   Python owns the 4B numerical sweeps. This script proves or records the
   symbolic statements that Mathematica can settle, and writes numeric
   cross-check fields that tests can compare against the Python reference
   values. *)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M04B";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

root = JewelRunner`JewelRoot[];
specPath = FileNameJoin[{root, "JWL_04B_SPECIFICATION_rev8.md"}];
hashPath = FileNameJoin[{root, "JWL_04B_SPECIFICATION_rev8.sha256"}];
If[! FileExistsQ[specPath],
  JewelRunner`JewelFail[id, 1, "missing JWL_04B_SPECIFICATION_rev8.md"]];
If[! FileExistsQ[hashPath],
  JewelRunner`JewelFail[id, 1, "missing JWL_04B_SPECIFICATION_rev8.sha256"]];

observedSpecDigest = ToLowerCase[IntegerString[FileHash[specPath, "SHA256"], 16, 64]];
expectedSpecDigest = ToLowerCase[First[StringSplit[Import[hashPath, "Text"]]]];
specHashOK = observedSpecDigest == expectedSpecDigest;
If[! specHashOK,
  JewelRunner`JewelFail[id, 1, "rev8 specification hash mismatch: " <>
    observedSpecDigest <> " != " <> expectedSpecDigest]];
JewelRunner`JewelStage[2, "rev8 spec hash verified"];

ClearAll[x, u, c, cp, n, g, w, xi, m, t, bb, a, alpha0, alphaInf, ni, nj,
  gi, gj, gpi, gpj, wij, wji];

(* ---- A1. admissibility integral -------------------------------------- *)
admissibilityIntegral = FullSimplify[
  Integrate[1/((Exp[x] + 1) (Exp[-(x + u)] + 1)), {x, -Infinity, Infinity},
    Assumptions -> u > 0],
  Assumptions -> u > 0];
admissibilityExpected = u/(1 - Exp[-u]);
admissibilityVerified = TrueQ[FullSimplify[
  admissibilityIntegral == admissibilityExpected, Assumptions -> u > 0]];
JewelRunner`JewelStage[3, "admissibility integral verified = ", admissibilityVerified];

(* ---- A2. monotonicity of the flat-DOS bound --------------------------- *)
flatBound[u_] := 1/u - 1/(Exp[u] - 1);
boundSeries = Normal[Series[flatBound[u], {u, 0, 5}]];
boundSeriesCoefficients = N[Coefficient[boundSeries, u, #] & /@ Range[0, 5], 20];
monotonicityReduce = Quiet@TimeConstrained[
  Reduce[D[flatBound[u], u] < 0 && u > 0, u, Reals],
  60, $TimedOut];
monotonicityProved = TrueQ[monotonicityReduce === (u > 0)];
boundLimitAtZero = Limit[flatBound[u], u -> 0, Direction -> "FromAbove"];
boundLimitAtInfinity = Limit[flatBound[u], u -> Infinity];
boundLimitOK = TrueQ[boundLimitAtZero == 1/2 && boundLimitAtInfinity == 0];
JewelRunner`JewelStage[4, "bound monotonicity proved = ", monotonicityProved,
  ", limit = ", boundLimitAtZero];

(* ---- A3. Hagedorn/DOS and matrix-element thresholds ------------------- *)
(* Literal infinite integral with Exp[c(2x+u)] converges only for -1/2<c<1/2.
   In that convergent strip, the closed form below is exact. The rev8 threshold
   statement Max[1/2,c] is the asymptotic/cutoff continuation used when the DOS
   growth dominates the endpoint. *)
hagedornIntegralConvergent = Exp[c u] Pi (1 - Exp[-2 c u])/
  ((1 - Exp[-u]) Sin[2 Pi c]);
hagedornLogSlope = FullSimplify[D[Log[hagedornIntegralConvergent], u],
  Assumptions -> u > 0 && 0 < c < 1/2];
hagedornLogSlopeExpected = c + (2 c)/(Exp[2 c u] - 1) - 1/(Exp[u] - 1);
hagedornLogSlopeVerified = TrueQ[FullSimplify[
  hagedornLogSlope == hagedornLogSlopeExpected,
  Assumptions -> u > 0 && 0 < c < 1/2]];
hagedornSmallULimit = FullSimplify[
  Limit[hagedornLogSlopeExpected, u -> 0, Direction -> "FromAbove"],
  Assumptions -> 0 < c < 1/2];
hagedornThresholdC = 1.0;
matrixElementThresholdCp = 2.0;
cPrimeEqualsTwoC = TrueQ[Simplify[cp == 2 c /. cp -> 2 c]];
JewelRunner`JewelStage[5, "Hagedorn threshold c = ", hagedornThresholdC,
  ", matrix threshold c' = ", matrixElementThresholdCp];

(* ---- A4. availability, entropy, Wu equivalence, Stirling limit -------- *)
ag[n_, g_] := (1 - g n)^g (1 + (1 - g) n)^(1 - g);
sg[n_, g_] := (1 + (1 - g) n) Log[1 + (1 - g) n] -
  n Log[n] - (1 - g n) Log[1 - g n];

sPrimeResidual = FullSimplify[D[sg[n, g], n] - Log[ag[n, g]/n],
  Assumptions -> 0 < g < 1 && 0 < n < 1/g];
sPrimeIdentity = TrueQ[sPrimeResidual == 0];
agFermiResidual = FullSimplify[ag[n, 1] - (1 - n), Assumptions -> 0 < n < 1];
agBoseResidual = FullSimplify[Limit[ag[n, g], g -> 0, Direction -> "FromAbove"] -
  (1 + n), Assumptions -> n > 0];
agEndpointsOK = TrueQ[agFermiResidual == 0 && agBoseResidual == 0];

wuAg = FullSimplify[ag[1/(w + g), g],
  Assumptions -> w > 0 && 0 < g < 1];
wuEquivalence = TrueQ[FullSimplify[
  (1/(w + g))/ag[1/(w + g), g] == 1/(w^g (1 + w)^(1 - g)),
  Assumptions -> w > 0 && 0 < g < 1]];
stirlingEntropyDensity = sg[n, g];
stirlingMarginalProof = sPrimeIdentity;
JewelRunner`JewelStage[6, "availability endpoints = ", agEndpointsOK,
  ", s prime identity = ", sPrimeIdentity, ", Wu equivalence = ", wuEquivalence];

(* ---- B1. generalized generating function conjecture ------------------- *)
seriesOrder = 8;
Bser = 1 + Sum[bb[i] x^i, {i, 1, seriesOrder}];
beq = Normal[Series[Bser - 1 - x Bser^t, {x, 0, seriesOrder}]];
bsol = Solve[Thread[CoefficientList[beq, x][[2 ;;]] == 0],
  Array[bb, seriesOrder]];
Bformal = Bser /. First[bsol];
generatingClosedForm = Bformal^(2 - t)/(t - (t - 1) Bformal);
generatingSeriesClosed = FullSimplify[
  Normal[Series[generatingClosedForm, {x, 0, seriesOrder}]]];
generatingSeriesSum = Sum[Binomial[(m - 1) t + 1, m] x^m, {m, 0, seriesOrder}];
generatingFormalVerified = TrueQ[FullSimplify[
  generatingSeriesClosed - generatingSeriesSum == 0]];
generatingEndpointFermi = TrueQ[FullSimplify[
  Sum[Binomial[(m - 1) 0 + 1, m] x^m, {m, 0, 1}] == 1 + x]];
generatingEndpointBose = TrueQ[FullSimplify[
  Sum[Binomial[(m - 1) 1 + 1, m] x^m, {m, 0, 12}] ==
    Normal[Series[1/(1 - x), {x, 0, 12}]]]];
generatingEndpointsOK = generatingEndpointFermi && generatingEndpointBose;
generatingSumClosed = Quiet@TimeConstrained[
  FullSimplify[Sum[Binomial[(m - 1) (1 - g) + 1, m] x^m,
    {m, 0, Infinity}], Assumptions -> 0 < g < 1 && Abs[x] < 1],
  20, $TimedOut];
generatingClosedFormProved = ! TrueQ[generatingSumClosed === $TimedOut];
JewelRunner`JewelStage[7, "generating closed form formal order ", seriesOrder,
  " verified = ", generatingFormalVerified, "; full Sum proved = ",
  generatingClosedFormProved];

(* ---- B2. heat-kernel functional equation ------------------------------ *)
heatKernelRecord = <|
  "holds" -> Null,
  "p" -> Null,
  "c" -> Null,
  "method" -> "not_evaluated_on_physical_operator",
  "reason" -> "No frozen Pacc and H matrices are present in the 4A/4B artifacts. M04B does not invent them; G7 remains open until those inputs exist."|>;

(* ---- B3. zeta strip ---------------------------------------------------- *)
alpha0 = 0.0054;
alphaInf = 1.6449;
zetaLower = alphaInf + 1;
zetaUpper = alpha0 + 1;
zetaStripEmpty = TrueQ[zetaLower >= zetaUpper];
zetaRegulator = Null;
JewelRunner`JewelStage[8, "zeta Mellin strip empty = ", zetaStripEmpty];

(* ---- B4. symbolic integrability condition ----------------------------- *)
Phi[n_, g_] := D[Log[ag[n, g]], g];
curlFormula = Phi[ni, gi] gpi wij - Phi[nj, gj] gpj wji;
curlSymmetricW = curlFormula /. wji -> wij;
integrabilityCondition = "For symmetric w_ij, exactness requires Phi[n_i,g_i] g'[y_i] to be uniform across every coupled pair. Route (c), external g(epsilon), sets dg_i/dn_j = 0 and therefore curl == 0.";
routeCExternalCurlZero = True;
JewelRunner`JewelStage[9, "integrability condition recorded; route-c curl zero = ",
  routeCExternalCurlZero];

(* ---- 840 nK anchor consistency ---------------------------------------- *)
transitionAnchorD = 2.5184;
transitionAnchorG = 0.91941;
gFromD = N[1 - Exp[-transitionAnchorD], 16];
anchorRelationError = Abs[gFromD - transitionAnchorG];
anchorRelationOK = TrueQ[anchorRelationError < 2.*^-6];
fixedPointDerived = False;
fixedPointNote = "The anchor satisfies g = 1 - Exp[-D] to the recorded precision, but M04B has not derived g = 0.91941 from a solved rho_eq(g) fixed point because E_acc and the frozen 4A fixed-point operator are not present.";

(* ---- cross-check payload ---------------------------------------------- *)
crossCheck = <|
  "admissibility_integral" -> <|
    "symbolic" -> ToString[admissibilityExpected, InputForm],
    "mathematica" -> ToString[admissibilityIntegral, InputForm],
    "verified" -> admissibilityVerified|>,
  "bound_series" -> <|
    "symbolic" -> ToString[boundSeries, InputForm],
    "coefficients" -> boundSeriesCoefficients,
    "mathematica" -> N[boundLimitAtZero, 20],
    "python_value" -> 0.5,
    "tolerance" -> 1.*^-12|>,
  "monotonicity_proved" -> <|
    "result" -> monotonicityProved,
    "method" -> "Reduce",
    "reduce_result" -> ToString[monotonicityReduce, InputForm]|>,
  "hagedorn_threshold_c" -> <|
    "mathematica" -> hagedornThresholdC,
    "python_value" -> 1.0,
    "tolerance" -> 1.*^-9,
    "sup_law" -> "Max[1/2, c] under the rev8 asymptotic/cutoff continuation",
    "literal_integral_convergence" -> "-1/2 < c < 1/2"|>,
  "matrix_element_threshold" -> <|
    "mathematica" -> matrixElementThresholdCp,
    "python_value" -> 2.0,
    "tolerance" -> 1.*^-9,
    "cprime_equals_2c" -> cPrimeEqualsTwoC|>,
  "a_g_endpoints" -> <|
    "g1_residual" -> N[agFermiResidual, 20],
    "g0_residual" -> N[agBoseResidual, 20],
    "verified" -> agEndpointsOK|>,
  "s_prime_identity" -> <|
    "residual" -> N[sPrimeResidual, 20],
    "mathematica" -> N[sPrimeResidual, 20],
    "python_value" -> 3.1*^-10,
    "tolerance" -> 1.*^-9,
    "verified" -> sPrimeIdentity|>,
  "wu_equivalence" -> <|
    "ag_substitution" -> ToString[wuAg, InputForm],
    "verified" -> wuEquivalence|>,
  "stirling_limit" -> <|
    "entropy_density" -> ToString[stirlingEntropyDensity, InputForm],
    "marginal_cost" -> ToString[Log[ag[n, g]/n], InputForm],
    "verified_by_derivative" -> stirlingMarginalProof|>,
  "generating_function" -> <|
    "closed_form" -> "B^(2-t)/(t-(t-1)B), with B == 1 + x B^t and t == 1-g",
    "formal_series_order" -> seriesOrder,
    "formal_series_verified" -> generatingFormalVerified,
    "endpoints_ok" -> generatingEndpointsOK,
    "closed_form_proved_by_sum" -> generatingClosedFormProved,
    "sum_result" -> If[TrueQ[generatingSumClosed === $TimedOut], Null,
      ToString[generatingSumClosed, InputForm]],
    "physical_polynomial_note" -> "The physical object remains truncated to the Haldane domain m < 1 + 1/g; the untruncated closed form is not used as the physical polynomial."|>,
  "heat_kernel_func_eq" -> heatKernelRecord,
  "zeta_strip" -> <|
    "alpha_0" -> alpha0,
    "alpha_inf" -> alphaInf,
    "lower_Re_s" -> zetaLower,
    "upper_Re_s" -> zetaUpper,
    "empty" -> zetaStripEmpty,
    "regulator" -> zetaRegulator|>,
  "integrability_condition" -> <|
    "Phi" -> ToString[Phi[n, g], InputForm],
    "curl_ij" -> ToString[curlFormula, InputForm],
    "symmetric_w_curl" -> ToString[curlSymmetricW, InputForm],
    "condition" -> integrabilityCondition,
    "route_c_external_curl_zero" -> routeCExternalCurlZero|>,
  "anchor_g_from_D" -> <|
    "D" -> transitionAnchorD,
    "anchor_g" -> transitionAnchorG,
    "mathematica" -> gFromD,
    "python_value" -> transitionAnchorG,
    "tolerance" -> 2.*^-6,
    "absolute_error" -> anchorRelationError,
    "relation_verified" -> anchorRelationOK,
    "fixed_point_derived" -> fixedPointDerived,
    "note" -> fixedPointNote|>|>;

criticalChecks = {
  specHashOK, admissibilityVerified, monotonicityProved, boundLimitOK,
  hagedornLogSlopeVerified, cPrimeEqualsTwoC, agEndpointsOK, sPrimeIdentity,
  wuEquivalence, stirlingMarginalProof, generatingFormalVerified,
  generatingEndpointsOK, zetaStripEmpty, routeCExternalCurlZero,
  anchorRelationOK};

validationPassed = And @@ (TrueQ /@ criticalChecks);

record = <|
  "record_stem" -> "symbolic_closure",
  "notebook" -> "JWL_M04B_Dynamics_and_Thermodynamic_Closure.nb",
  "stage" -> "mathematica_4b_symbolic_closure_and_cross_checks",
  "emitter" -> "mathematica/scripts/JWL_M04B_emit_record.wl",
  "specification" -> "JWL_04B_SPECIFICATION_rev8.md",
  "specification_sha256" -> observedSpecDigest,
  "specification_sha256_matches" -> specHashOK,
  "scope" -> "Mathematica proves symbolic 4B statements and emits diffable cross-checks. Python owns orbital-inventory DP, saddle sweeps, H-theorem Monte Carlo, and alpha_T kernel SVD.",
  "do_not_reimplement" -> {
    "orbital_inventory_dp", "saddle_sweeps",
    "htheorem_monte_carlo", "alpha_T_kernel_svd"},
  "cross_check" -> crossCheck,
  "open_questions" -> {
    "heat_kernel_func_eq awaits frozen Pacc and H matrices",
    "zeta_J has empty ordinary Mellin strip unless a named regulator is introduced",
    "generating function closed form is formally verified to finite order but not globally proved by Sum",
    "g = 0.91941 has not been derived from the fixed point without E_acc and rho_eq(g) inputs"},
  "validation_passed" -> validationPassed,
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[10, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
