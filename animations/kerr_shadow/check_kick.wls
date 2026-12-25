(* The film is a surface of fixed height above the horizon, r = r_+ + c / Sigma_+(theta), not of fixed r.
   Mirror reflection off it reverses p_r and changes p_theta by a finite amount as c -> 0.  Check of the closed form used in trace.py. *)
rp = 1 + Sqrt[1 - a^2]; rm = 1 - Sqrt[1 - a^2];
sigp = rp^2 + a^2 Cos[th]^2;
off = c/sigp; r = rp + off;
sig = r^2 + a^2 Cos[th]^2; del = (r - rp) (r - rm);
P = r^2 + a^2 - a L; R = P^2 - del (Q + (L - a)^2);
pr = -Sqrt[R]/del;                         (* the photon falling in *)
n = {1, -D[off, th]};                      (* gradient of r - r_+ - c/Sigma_+ *)
pn = (del pr n[[1]] + pth n[[2]])/sig; nn = (del n[[1]]^2 + n[[2]]^2)/sig;
kick = -2 pn/nn n[[2]];
flip = pr - 2 pn/nn n[[1]];
kappa = (rp - rm)/(4 rp); omh = a/(2 rp);
closed = -(1 - omh L)/kappa a^2 Sin[2 th]/sigp;
vals = {a -> 68/100, th -> 1/2, L -> 17/10, Q -> 9, pth -> 21/10};
Print["kick in p_theta at c = 10^-6, 10^-9, 10^-12: ", N[kick /. vals /. c -> 10^-6, 20], "  ", N[kick /. vals /. c -> 10^-9, 20], "  ", N[kick /. vals /. c -> 10^-12, 20]];
Print["closed form:                               ", N[closed /. vals, 20]];
Print["p_r after / p_r before at c = 10^-12:       ", N[(flip/pr) /. vals /. c -> 10^-12, 12]];
