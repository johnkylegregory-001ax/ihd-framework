BeginPackage["JewelFitting`"];

HessianMatrix::usage = "HessianMatrix[objective, params] returns the symbolic Hessian D[objective, {params, 2}].";
AICScore::usage = "AICScore[logLikelihood, k] returns 2 k - 2 logLikelihood.";
BICScore::usage = "BICScore[logLikelihood, k, n] returns k Log[n] - 2 logLikelihood.";
LikelihoodRatioStatistic::usage = "LikelihoodRatioStatistic[logLNull, logLAlt] returns 2 (logLAlt - logLNull).";

Begin["`Private`"];

HessianMatrix[objective_, params_List] := D[objective, {params, 2}];
AICScore[logLikelihood_, k_] := 2*k - 2*logLikelihood;
BICScore[logLikelihood_, k_, n_] := k*Log[n] - 2*logLikelihood;
LikelihoodRatioStatistic[logLNull_, logLAlt_] := 2*(logLAlt - logLNull);

End[];
EndPackage[];
