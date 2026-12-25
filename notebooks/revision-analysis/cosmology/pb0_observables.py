"""Observable differences between the IHD background (P-B0 branch) and flat LCDM.

P-B0 is the corpus's active branch: a smooth IHD sector with standard linear
growth (mu = Sigma = 1) on the IHD expansion history.  Under that branch every
late-time observable follows from H(z), so the differences from LCDM can be
computed directly.  Both models are evaluated at the same Omega_m.

Run with:  uv run python pb0_observables.py
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "desi"))
from fit_bao import OMEGA_R, e_ihd, e_lcdm, f_i, ihd_alpha  # noqa: E402

OM = 0.30138452            # DESI best fit under IHD (Revision 15.4)
A_INIT = 0.01              # growth initial condition used in Revision 15: D(a_i) = a_i

lna = np.linspace(np.log(A_INIT), 0.0, 4001)
z_grid = np.exp(-lna) - 1.0


def background(efunc):
    e = np.array([efunc(z) for z in z_grid])
    return CubicSpline(lna, np.log(e))


def growth(lne):
    """Linear growth factor D and rate f = dlnD/dlna, standard GR source term."""
    def rhs(x, y):
        e2 = np.exp(2.0 * lne(x))
        om_a = OM * np.exp(-3.0 * x) / e2
        return [y[1], -(2.0 + lne(x, 1)) * y[1] + 1.5 * om_a * y[0]]
    sol = solve_ivp(rhs, (lna[0], 0.0), [A_INIT, A_INIT], t_eval=lna, rtol=1e-11, atol=1e-14)
    return sol.y[0], sol.y[1] / sol.y[0]


def comoving_distance(lne):
    """Dimensionless D_M H0 / c from z = 0, on the descending-z grid."""
    inv_e = np.exp(-lne(lna))
    integral = cumulative_trapezoid((inv_e * np.exp(-lna))[::-1], lna[::-1], initial=0.0)
    return -integral[::-1]


lne_i, lne_l = background(e_ihd(OM)), background(e_lcdm(OM))
d_i, f_i_growth = growth(lne_i)
d_l, f_l_growth = growth(lne_l)
dm_i, dm_l = comoving_distance(lne_i), comoving_distance(lne_l)

# equation of state of the IHD sector: rho_I = alpha F_I(Delta), Delta^2 = alpha / (alpha + E^2)
alpha = ihd_alpha(OM)
rho = CubicSpline(lna, np.log(alpha * f_i(np.sqrt(alpha / (alpha + np.exp(2.0 * lne_i(lna)))))))
w_i = -1.0 - rho(lna, 1) / 3.0

late = z_grid <= 3.0
rel = lambda a, b: a / b - 1.0
quantities = {
    "H(z)": rel(np.exp(lne_i(lna)), np.exp(lne_l(lna))),
    "comoving distance D_M(z)": np.where(z_grid > 0, rel(dm_i, np.where(dm_l == 0, 1, dm_l)), 0.0),
    "growth factor D(z)": rel(d_i, d_l),
    "growth rate f(z)": rel(f_i_growth, f_l_growth),
    "f*sigma8(z), same primordial amplitude": rel(f_i_growth * d_i, f_l_growth * d_l),
}
out = {"omega_m": OM, "alpha_I": alpha, "w_I_today": float(w_i[-1]),
       "w_I_at_z": {str(z): float(np.interp(z, z_grid[::-1], w_i[::-1])) for z in (0.5, 1.0, 2.0, 3.0)},
       "fractional_difference_IHD_minus_LCDM": {}}
print(f"IHD sector equation of state: w(0) = {w_i[-1]:.5f}; "
      + ", ".join(f"w({z}) = {v:.5f}" for z, v in zip((0.5, 1, 2, 3), out["w_I_at_z"].values())))
print(f"\n{'quantity':42s}{'z=0':>10s}{'z=0.5':>10s}{'z=1':>10s}{'z=2':>10s}{'max |.| z<3':>14s}")
for name, v in quantities.items():
    at = [float(np.interp(z, z_grid[::-1], v[::-1])) for z in (0.0, 0.5, 1.0, 2.0)]
    mx = float(np.abs(v[late]).max())
    out["fractional_difference_IHD_minus_LCDM"][name] = {"z0": at[0], "z0.5": at[1], "z1": at[2], "z2": at[3], "max_abs_z_below_3": mx}
    print(f"{name:42s}" + "".join(f"{100 * a:9.4f}%" for a in at) + f"{100 * mx:13.4f}%")
(HERE / "pb0_results.json").write_text(json.dumps(out, indent=2))
