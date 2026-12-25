(* Independent check of trace.py: a few rays followed with the full inverse metric and symbolic derivatives.
   Run with:  wolframscript -file check.wls     (writes check_wolfram.csv: x, y, polar angle and azimuth on the sky, degrees) *)
a = 68/100; r0 = 30; th0 = 70 Degree; rFar = 1500;
sig = r^2 + a^2 Cos[th]^2; del = r^2 - 2 r + a^2;
g = {{-(1 - 2 r/sig), 0, 0, -2 a r Sin[th]^2/sig}, {0, sig/del, 0, 0}, {0, 0, sig, 0},
     {-2 a r Sin[th]^2/sig, 0, 0, (r^2 + a^2 + 2 a^2 r Sin[th]^2/sig) Sin[th]^2}};
gi = Simplify[Inverse[g]];
p = {pt, pr, pth, pph};
ham = (p . gi . p)/2;
vel = gi . p;
force = -{D[ham, r], D[ham, th]};
(* the camera: an observer with zero angular momentum; pixel (x, y) is the ray arriving from -r + x phi - y theta *)
start[x_, y_] := Module[{s = Sin[th0], c = Cos[th0], sg, dl, big, lapse, drag, arm, n, nr, nph, nth, en},
  sg = r0^2 + a^2 c^2; dl = r0^2 - 2 r0 + a^2; big = (r0^2 + a^2)^2 - a^2 dl s^2;
  lapse = Sqrt[sg dl/big]; drag = 2 a r0/big; arm = s Sqrt[big/sg];
  n = Sqrt[1 + x^2 + y^2]; nr = 1/n; nph = -x/n; nth = y/n; en = lapse + drag arm nph;
  N[{Sqrt[sg/dl] nr/en, Sqrt[sg] nth/en, arm nph/en}, 30]];
ray[x_, y_] := Module[{p0 = start[x, y], rule, sol, sEnd, rr, tt, ff, v, vx, vy, vz},
  rule = {pt -> -1, pph -> p0[[3]], r -> R[s], th -> T[s], pr -> PR[s], pth -> PT[s]};
  sEnd = -10^6;
  sol = NDSolve[{R'[s] == (vel[[2]] /. rule), T'[s] == (vel[[3]] /. rule), F'[s] == (vel[[4]] /. rule),
      PR'[s] == (force[[1]] /. rule), PT'[s] == (force[[2]] /. rule),
      R[0] == r0, T[0] == N[th0, 30], F[0] == 0, PR[0] == p0[[1]], PT[0] == p0[[2]],
      WhenEvent[R[s] > rFar, sEnd = s; "StopIntegration"], WhenEvent[R[s] < 1 + Sqrt[1 - a^2] + 10^-3, sEnd = 0; "StopIntegration"]},
     {R, T, F, PR, PT}, {s, 0, -10^6}, WorkingPrecision -> 24, AccuracyGoal -> 14, PrecisionGoal -> 14, MaxSteps -> 10^6][[1]];
  If[sEnd == 0, Return[{x, y, -1, -1}]];
  rr = R[sEnd] /. sol; tt = T[sEnd] /. sol; ff = F[sEnd] /. sol;
  (* backward velocity in the flat frame at large radius *)
  v = -{vel[[2]], rr vel[[3]], rr Sin[tt] vel[[4]]} /. {pt -> -1, pph -> p0[[3]], r -> rr, th -> tt, pr -> (PR[sEnd] /. sol), pth -> (PT[sEnd] /. sol)};
  vx = v[[1]] Sin[tt] Cos[ff] + v[[2]] Cos[tt] Cos[ff] - v[[3]] Sin[ff];
  vy = v[[1]] Sin[tt] Sin[ff] + v[[2]] Cos[tt] Sin[ff] + v[[3]] Cos[ff];
  vz = v[[1]] Cos[tt] - v[[2]] Sin[tt];
  {x, y, ArcCos[vz/Sqrt[vx^2 + vy^2 + vz^2]]/Degree, Mod[ArcTan[vx, vy]/Degree, 360]}];
pix = {{3/10, 1/10}, {-1/4, 1/20}, {0, 1/4}, {1/50, 1/5}, {-13/100, 0}, {215/1000, 0}, {1/2, -7/25}, {-1/2, 7/25}, {1/10, -19/100},
       {1/1000, 3/10}, {-3/25, 1/10}, {1/10, 1/100}, {21/100, 3/100}, {-1/10, -15/100}};
out = N[ray @@@ pix, 12];
Export[FileNameJoin[{DirectoryName[$InputFileName], "check_wolfram.csv"}], out];
Print[out // TableForm];
