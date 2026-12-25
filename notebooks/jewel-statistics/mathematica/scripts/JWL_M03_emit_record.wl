(* JWL_M03 emitter -- boundary sensitivity. *)
Get[FileNameJoin[{DirectoryName[If[StringQ[$InputFileName] && $InputFileName =!= "",
   $InputFileName, FileNameJoin[{Directory[], "mathematica", "scripts", "x.wl"}]]],
   "JewelRunner.wl"}]];

id = "JWL_M03";
Print[id, " emitter"];
JewelRunner`JewelStage[0, "root: ", JewelRunner`JewelRoot[]];
JewelRunner`JewelLoadKernel[];
JewelRunner`JewelStage[1, "kernel packages loaded"];

ClearAll[x, w, g, n];
dwdg = ImplicitDWdg[x, w, g];
n[ww_, gg_] := HaldaneWuOccupationFromW[ww, gg];
dndgImplicit = FullSimplify[D[n[w, g], g] + D[n[w, g], w]*dwdg,
   Assumptions -> {w > 0, 0 < g < 1}];
JewelRunner`JewelStage[2, "dw/dg and dn/dg obtained"];

proofs = EndpointProofs[];
beProof = TrueQ[proofs["BEProof"]];
fdProof = TrueQ[proofs["FDProof"]];

(* The sign of dn/dg is carried by Log[w/(1+w)] < 0, NOT by the positivity of
   the denominator (g + w), which is trivially true for w > 0, 0 < g < 1.
   The earlier record cited the denominator; that field is uninformative and
   is replaced here by the factor that actually decides the sign.            *)
logFactorNegative = TrueQ[FullSimplify[Log[w/(1 + w)] < 0, Assumptions -> {w > 0}]];
denominatorPositive = TrueQ[FullSimplify[g + w > 0, Assumptions -> {w > 0, 0 < g < 1}]];
dwdgPositive = TrueQ[FullSimplify[dwdg > 0, Assumptions -> {w > 0, 0 < g < 1}]];
dndgNegative = TrueQ[FullSimplify[dndgImplicit < 0, Assumptions -> {w > 0, 0 < g < 1}]];
JewelRunner`JewelStage[3, "sign structure: dw/dg > 0 = ", dwdgPositive,
  ", dn/dg < 0 = ", dndgNegative];

record = <|
  "record_stem" -> "boundary_sensitivity",
  "notebook" -> "JWL_M03_Boundary_Limits_and_Series.nb",
  "stage" -> "mathematica_boundary_sensitivity",
  "emitter" -> "mathematica/scripts/JWL_M03_emit_record.wl",
  "be_proof" -> beProof,
  "fd_proof" -> fdProof,
  "dwdg" -> ToString[dwdg, InputForm],
  "dndg" -> ToString[dndgImplicit, InputForm],
  "sign_carried_by_log_factor_negative" -> logFactorNegative,
  "dwdg_positive_in_corridor" -> dwdgPositive,
  "dndg_negative_in_corridor" -> dndgNegative,
  "denominator_positive" -> denominatorPositive,
  "denominator_note" -> "g + w > 0 is trivially true in the corridor and carries no \
sign information. Monotonicity of n in g follows from Log[w/(1+w)] < 0. The \
previous record cited the denominator as the supporting fact; that was the \
uninformative half of the argument.",
  "validation_passed" -> (beProof && fdProof && dwdgPositive && dndgNegative),
  "gate" -> "Records sensitivity near boundaries; does not authorize a dynamic law.",
  "written" -> DateString[Now, "ISODateTime"]|>;

JewelRunner`JewelStage[4, "wrote ", JewelRunner`JewelEmit[id, record]];
Print[id, " finished. validation_passed = ", record["validation_passed"]];
