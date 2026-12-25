(* JWL_M01 emitter. Runs the M01 content through the project Kernel package and
   writes an auditable record. Run headless or from the front end:

     wolframscript -file mathematica/scripts/JWL_M01_emit_record.wl
     (* or *)  Get["<repo>/mathematica/scripts/JWL_M01_emit_record.wl"]
*)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M01";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

ClearAll[x, w, g];

(* --- 2. endpoint proofs, via the project's own EndpointProofs[] --------- *)
proofs = Quiet@Check[EndpointProofs[], JewelRunner`JewelFail[id, 2, "EndpointProofs[] failed"]];
beProof = TrueQ[proofs["BEProof"]];
fdProof = TrueQ[proofs["FDProof"]];
If[! (beProof && fdProof), JewelRunner`JewelFail[id, 2, "endpoint proofs did not reduce to True: " <> ToString[proofs]]];
JewelRunner`JewelStage[2, "endpoint proofs: BE = ", beProof, ", FD = ", fdProof];

(* --- 3. boundary derivatives from the kernel, then verified ------------- *)
dwdg = ImplicitDWdg[x, w, g];
dndg = FullSimplify[D[HaldaneWuOccupationFromW[w, g], g] + D[HaldaneWuOccupationFromW[w, g], w]*dwdg,
   Assumptions -> {w > 0, 0 < g < 1}];

(* independent check: substituting dw/dg back into the differentiated
   constraint must annihilate it. *)
constraintResidual = FullSimplify[
   D[g Log[wf[g]] + (1 - g) Log[1 + wf[g]], g] /. {Derivative[1][wf][g] -> dwdg, wf[g] -> w},
   Assumptions -> {w > 0, 0 < g < 1}];
dwdgVerified = TrueQ[Simplify[constraintResidual == 0]];
If[! dwdgVerified, JewelRunner`JewelFail[id, 3, "dw/dg failed its constraint check: " <> ToString[constraintResidual]]];
JewelRunner`JewelStage[3, "dw/dg verified against the differentiated constraint"];

(* --- 4. first-order boundary coefficients on the JWL_03 grid ------------ *)
(* beta = 1, mu = 0, so x = E on [0.05, 8] with 500 points. *)
grid = Subdivide[0.05, 8.0, 499];
beCoefficient = Max[Table[Abs[dndg /. {g -> 0, w -> Exp[xv] - 1}], {xv, grid}]];
fdCoefficient = Max[Table[Abs[dndg /. {g -> 1, w -> Exp[xv]}], {xv, grid}]];
JewelRunner`JewelStage[4, "be coefficient = ", beCoefficient, ", fd coefficient = ", fdCoefficient];

(* --- 5. cross-check against the JWL_03 numerical log -------------------- *)
jwl03 = FileNameJoin[{JewelRunner`JewelRoot[], "outputs", "logs", "JWL_03_haldane_wu_validation.json"}];
comparison = If[FileExistsQ[jwl03],
   Module[{log, bn, fn},
    log = Association@Import[jwl03, "RawJSON"];
    bn = Lookup[log, "be_limit_coefficient", Missing[]];
    fn = Lookup[log, "fd_limit_coefficient", Missing[]];
    If[NumericQ[bn] && NumericQ[fn],
     <|"be_numeric" -> bn, "fd_numeric" -> fn,
       "be_relative_difference" -> Abs[beCoefficient - bn]/beCoefficient,
       "fd_relative_difference" -> Abs[fdCoefficient - fn]/fdCoefficient,
       "agrees_to_1e-3" -> (Abs[beCoefficient - bn]/beCoefficient < 0.001 &&
                            Abs[fdCoefficient - fn]/fdCoefficient < 0.001)|>,
     <|"error" -> "JWL_03 log lacks the limit coefficients; re-run JWL_03."|>]],
   <|"error" -> "JWL_03 log not found"|>];
JewelRunner`JewelStage[5, "cross-check vs JWL_03: ", comparison];

(* --- 6. emit ------------------------------------------------------------ *)
record = <|
  "record_stem" -> "definitions_record",
  "notebook" -> "JWL_M01_Definitions_and_Endpoint_Proofs.nb",
  "stage" -> "mathematica_definitions_and_endpoint_proofs",
  "emitter" -> "mathematica/scripts/JWL_M01_emit_record.wl",
  "be_proof" -> beProof,
  "fd_proof" -> fdProof,
  "be_auxiliary_w" -> ToString[proofs["BEAuxiliaryW"], InputForm],
  "fd_auxiliary_w" -> ToString[proofs["FDAuxiliaryW"], InputForm],
  "dwdg" -> ToString[dwdg, InputForm],
  "dndg" -> ToString[dndg, InputForm],
  "dwdg_verified_against_constraint" -> dwdgVerified,
  "be_limit_coefficient_symbolic" -> beCoefficient,
  "fd_limit_coefficient_symbolic" -> fdCoefficient,
  "grid" -> <|"beta" -> 1.0, "mu" -> 0.0, "x_min" -> 0.05, "x_max" -> 8.0, "x_points" -> Length[grid]|>,
  "cross_check_vs_JWL_03" -> comparison,
  "cross_check_meaning" -> "Symbolic implicit differentiation here against a numerical bisection solver in Python there. Agreement is a genuine cross-implementation check, unlike the Gate 3 recovery itself, which is definitional.",
  "validation_passed" -> (beProof && fdProof && dwdgVerified),
  "gate" -> "Boundary recovery only; no experimental fit and no discovery claim.",
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[6, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
