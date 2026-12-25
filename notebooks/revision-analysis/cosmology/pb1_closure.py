"""P-B1: conserved perturbations of the IHD sector under declared closures.

The master background makes the IHD energy density a function of the expansion rate alone,
rho_I = eps_I F_I(Delta), Delta = (1 + x0 E^2)^(-1/2)   (Revision 13.1 section 3; Revision 14 R1).

Closure 1 (constraint closure).  Promote E to the local expansion theta/3 of the slicing that
defines the coarse-graining.  The action is then fixed by the background,
    L_I = -U(theta),   U - theta U' = rho_I(theta),
which is a cuscuton (Afshordi, Chung, Doran and Geshnizjani 2007).  The slices are surfaces of
uniform expansion, the sector has no propagating mode and no anisotropic stress, and its
density perturbation vanishes on its own slices.  In Newtonian gauge, with chi the time
displacement of the slices and v_m the matter velocity potential (u_i = d_i v):

    (k^2/a^2 + 12 pi G rho_m) chi = -12 pi G rho_m v_m
    -k^2 Phi / a^2 = 4 pi G rho_m Delta_m                       (mu = Sigma = 1, no slip)
    Delta_m' ' + (2 - eps_H - g'/(1+g)) Delta_m' = (3/2) Omega_m (1 + g) Delta_m
    g(k, a) = eps_I / (1 + kappa^2),  eps_I = (rho_I + p_I)/rho_m,  kappa^2 = 2 k^2 / (9 Omega_m a^2 H^2)

Closure 2 (fluid closures).  The sector as a conserved fluid without anisotropic stress and
with rest-frame sound speed c_s^2 = 1 or 0.  c_s^2 = 0 clusters most.

Units: H0 = c = 1, so k is in units of H0/c; N = ln a; densities in units of the critical
density today.  Perturbation runs set the radiation density to zero so that the constraint
check is exact.

Run with:  uv run python pb1_closure.py
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "desi"))
from fit_bao import L_LOG, f_i  # noqa: E402

OM = 0.307546469                   # Revision 13.1 active calibration
A_INIT = 0.01
H0_HMPC = 1.0 / 2997.92458         # H0/c in h/Mpc


class Background:
    def __init__(self, om=OM, orad=0.0):
        self.om, self.orad = om, orad
        self.alpha = brentq(lambda a: a * f_i(np.sqrt(a / (1.0 + a))) - (1.0 - om - orad), 1e-6, 5.0, xtol=1e-15)
        n = np.linspace(np.log(A_INIT) - 0.5, 0.0, 6001)
        e2 = np.array([self._e2(x) for x in n])
        delta = np.sqrt(self.alpha / (self.alpha + e2))
        gp = self.alpha * delta * (2.0 - delta**2) / (2.0 * e2 * L_LOG)      # d rho_I / d E^2
        rm, rr = om * np.exp(-3 * n), orad * np.exp(-4 * n)
        self.ln_e = CubicSpline(n, 0.5 * np.log(e2))
        self.eps_i = CubicSpline(n, (1.0 + 4.0 * rr / (3.0 * rm)) * gp / (1.0 - gp))   # (rho_I + p_I)/rho_m
        self.eps_h = CubicSpline(n, (3 * rm + 4 * rr) / (2 * e2 * (1.0 - gp)))
        self.rho_i = CubicSpline(n, e2 - rm - rr)

    def _e2(self, n):
        base = self.om * np.exp(-3 * n) + self.orad * np.exp(-4 * n)
        return brentq(lambda e2: base + self.alpha * f_i(np.sqrt(self.alpha / (self.alpha + e2))) - e2,
                      base, base + 2.0 * self.alpha + 1.0, xtol=1e-15)

    def rm(self, n):
        return self.om * np.exp(-3 * n)

    def h(self, n):
        return np.exp(self.ln_e(n))

    def s_i(self, n):                       # rho_I + p_I
        return self.eps_i(n) * self.rm(n)

    def ds_i(self, n):
        return self.eps_i(n, 1) * self.rm(n) - 3.0 * self.s_i(n)

    def kappa2(self, n, k):
        return 2.0 * k * k * np.exp(n) / (9.0 * self.om)


def growth_reduced(bg, k):
    """Comoving matter contrast from the reduced equation; k = None gives P-B0 (g = 0)."""
    def g(n):
        return 0.0 if k is None else bg.eps_i(n) / (1.0 + bg.kappa2(n, k))

    def dg(n):
        if k is None:
            return 0.0
        k2 = bg.kappa2(n, k)
        return bg.eps_i(n, 1) / (1.0 + k2) - bg.eps_i(n) * k2 / (1.0 + k2) ** 2

    def rhs(n, y):
        om_a = bg.rm(n) / bg.h(n) ** 2
        return [y[1], -(2.0 - bg.eps_h(n) - dg(n) / (1.0 + g(n))) * y[1] + 1.5 * om_a * (1.0 + g(n)) * y[0]]

    n0 = np.log(A_INIT)
    return solve_ivp(rhs, (n0, 0.0), [A_INIT, A_INIT], rtol=1e-11, atol=1e-15, dense_output=True).sol


def evolve_full(bg, k, closure):
    """Newtonian-gauge system.  closure = "constraint", or a rest-frame sound speed squared.

    State: delta_m, v_m, Phi, and for a fluid closure delta rho_I and q = (rho_I + p_I) v_I.
    Returns the dense solution and a function giving the relative residual of the 00 equation.
    """
    fluid = closure != "constraint"

    def parts(n, y):
        h, rm, s = bg.h(n), bg.rm(n), bg.s_i(n)
        dm, vm, phi = y[:3]
        if fluid:
            dri, q = y[3], y[4]
        else:
            chi = -vm / (1.0 + bg.kappa2(n, k))
            dri, q = -3.0 * h * s * chi, -s * chi
        dphi = -phi - 1.5 * (rm * vm + q) / h
        return h, rm, s, dm, vm, phi, dri, q, dphi

    def rhs(n, y):
        h, rm, s, dm, vm, phi, dri, q, dphi = parts(n, y)
        k2a = k * k * np.exp(-2 * n)
        out = [k2a * vm / h + 3.0 * dphi, -phi / h, dphi]
        if fluid:
            ca2 = -1.0 - bg.ds_i(n) / (3.0 * s)
            dp = closure * dri - 3.0 * h * (closure - ca2) * q
            out += [-3.0 * (dri + dp) + k2a * q / h + 3.0 * s * dphi, -3.0 * q - (dp + s * phi) / h]
        return out

    def residual(n, y):
        h, rm, s, dm, vm, phi, dri, q, dphi = parts(n, y)
        lhs = -k * k * np.exp(-2 * n) * phi - 3.0 * h * h * (dphi + phi)
        rhs_ = 1.5 * (rm * dm + dri)
        return abs(lhs - rhs_) / (abs(lhs) + abs(rhs_))

    n0 = np.log(A_INIT)
    h, rm = bg.h(n0), bg.rm(n0)
    phi = -1.0
    vm = -2.0 * phi / (3.0 * h)                     # matter-era growing mode
    y0 = [0.0, vm, phi] + ([0.0, 0.0] if fluid else [])
    _, _, _, _, _, _, dri, q, dphi = parts(n0, y0)
    y0[0] = (-k * k * np.exp(-2 * n0) * phi - 3.0 * h * h * (dphi + phi) - 1.5 * dri) / (1.5 * rm)   # 00 equation
    sol = solve_ivp(rhs, (n0, 0.0), y0, method="LSODA" if fluid else "DOP853", rtol=1e-10, atol=1e-14,
                    dense_output=True).sol

    def comoving(n):
        y = sol(n)
        h, rm, s, dm, vm, phi, dri, q, dphi = parts(n, y)
        return dm - 3.0 * h * vm, (dri - 3.0 * h * q) / (rm * (dm - 3.0 * h * vm))    # Delta_m, mu - 1

    return sol, residual, comoving


if __name__ == "__main__":
    out = {}
    ref = Background(OM, 9.0e-5)
    w0 = -1.0 + ref.eps_i(0.0) * ref.rm(0.0) / ref.rho_i(0.0)
    b0 = 1.5 * (1.0 + w0) / ref.eps_h(0.0)
    print("Background cross-check against Revision 13.1 (with radiation):")
    print(f"   w_I(0) = {w0:.8f} (-0.99782563)   eps_H(0) = {ref.eps_h(0.0):.8f} (0.46375788)   B_I(0) = {b0:.10f} (0.0070328816)")
    out["background_check"] = {"w_I0": float(w0), "eps_H0": float(ref.eps_h(0.0)), "B_I0": float(b0)}

    bg = Background(OM, 0.0)
    print("\nAmplitude of the response, eps_I = (rho_I + p_I)/rho_m = G'/(1 - G'), G' = d rho_I / d rho_total:")
    out["eps_I"] = {}
    for z in (0.0, 0.5, 1.0, 2.0, 3.0):
        n = -np.log(1 + z)
        out["eps_I"][str(z)] = float(bg.eps_i(n))
        print(f"   z = {z:3.1f}: eps_I = {bg.eps_i(n):.6f}   scale k_* = aH sqrt(9 Omega_m / 2) = {np.sqrt(9 * OM * np.exp(-n) / 2) * H0_HMPC:.2e} h/Mpc")

    # P-B0 in the same variables and with the same initial data: the constraint closure at k -> infinity
    K_INF = 1.0e6
    n_i = np.log(A_INIT)
    zs = (0.0, 0.5, 1.0)

    def growth_ratio(com, z):
        n = -np.log(1 + z)
        return (com(n)[0] / com(n_i)[0]) / (COM_B0(n)[0] / COM_B0(n_i)[0]) - 1.0

    COM_B0 = evolve_full(bg, K_INF, "constraint")[2]
    red_b0 = growth_reduced(bg, None)
    nn = np.linspace(n_i, 0.0, 400)

    def run(k):
        row = {"k_H0": float(k), "k_hMpc": float(k * H0_HMPC)}
        sol, res, com = evolve_full(bg, k, "constraint")
        row["constraint_residual"] = float(max(res(n, sol(n)) for n in nn))
        row["constraint"] = {str(z): float(growth_ratio(com, z)) for z in zs}
        red = growth_reduced(bg, k)
        row["reduced_vs_full"] = float(abs(red(0.0)[0] / red_b0(0.0)[0] - 1.0 - row["constraint"]["0.0"]))
        row["g_today"] = float(bg.eps_i(0.0) / (1.0 + bg.kappa2(0.0, k)))
        for cs2 in (1.0, 0.0):
            s2, r2, c2 = evolve_full(bg, k, cs2)
            row[f"cs2_{cs2:.0f}"] = {"growth": float(growth_ratio(c2, 0.0)), "mu_minus_1": float(c2(0.0)[1]),
                                     "residual": float(max(r2(n, s2(n)) for n in nn))}
        return row

    print("\nGrowth of the comoving matter contrast relative to P-B0, D(k, z)/D_B0(z) - 1")
    print("   k [h/Mpc]   " + "".join(f"{'constraint z=' + str(z):>18s}" for z in zs)
          + f"{'c_s^2 = 1, z=0':>16s}{'c_s^2 = 0, z=0':>16s}{'00 residual':>13s}{'reduced eq.':>13s}")
    table = [run(k) for k in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0)]
    for row in table:
        print(f"   {row['k_hMpc']:9.2e}   " + "".join(f"{row['constraint'][str(z)]:18.3e}" for z in zs)
              + f"{row['cs2_1']['growth']:16.3e}{row['cs2_0']['growth']:16.3e}{row['constraint_residual']:13.1e}{row['reduced_vs_full']:13.1e}")
    out["growth"] = table
    print("\nmu - 1 at z = 0 (Poisson equation against the comoving matter contrast):")
    print("   k [h/Mpc]   constraint closure   c_s^2 = 1     c_s^2 = 0")
    for row in table:
        print(f"   {row['k_hMpc']:9.2e}        0 (exact)      {row['cs2_1']['mu_minus_1']:10.3e}   {row['cs2_0']['mu_minus_1']:10.3e}")
    w = -1.0 + bg.eps_i(0.0) * bg.rm(0.0) / bg.rho_i(0.0)
    out["clustering_limit_estimate"] = float(bg.rho_i(0.0) / bg.rm(0.0) * (1 + w) / (1 - 3 * w))
    print(f"\nFor comparison: (Omega_I/Omega_m)(1 + w_I)/(1 - 3 w_I) today = {out['clustering_limit_estimate']:.3e};"
          " the value withdrawn in Revision 13.1 was mu - 1 = 1.18e-02")
    curve = [run(k) for k in np.logspace(-0.5, 3.0, 22)]
    out["curve"] = curve
    (HERE / "pb1_results.json").write_text(json.dumps(out, indent=1))

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e7e6e2"
    BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "DejaVu Sans", "font.size": 10.5, "text.color": INK, "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.titlepad": 10, "axes.spines.top": False, "axes.spines.right": False, "xtick.color": INK2,
        "ytick.color": INK2, "xtick.major.size": 0, "ytick.major.size": 0, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2, "lines.solid_capstyle": "round",
        "legend.frameon": False})
    kk = np.array([r["k_hMpc"] for r in curve])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 4.8))
    ax1.loglog(kk, [abs(r["constraint"]["0.0"]) for r in curve], color=BLUE, label="constraint closure (uniform-expansion slices)")
    ax1.loglog(kk, [abs(r["cs2_1"]["growth"]) for r in curve], color=ORANGE, label="fluid, sound speed 1")
    ax1.loglog(kk, [abs(r["cs2_0"]["growth"]) for r in curve], color=AQUA, label="fluid, sound speed 0")
    ax2.loglog(kk, [abs(r["cs2_1"]["mu_minus_1"]) for r in curve], color=ORANGE, label="fluid, sound speed 1")
    ax2.loglog(kk, [abs(r["cs2_0"]["mu_minus_1"]) for r in curve], color=AQUA, label="fluid, sound speed 0")
    for ax in (ax1, ax2):
        ax.set(xlim=(kk[0], kk[-1]), ylim=(1e-8, 5e-2), xlabel="wavenumber k, h/Mpc")
    ax1.axhline(1e-2, color=INK2, lw=1.1, ls=(0, (4, 3)))
    ax1.annotate("about 1%: next-generation survey precision", (kk[-1], 1.25e-2), ha="right", color=INK, fontsize=9)
    ax2.axhline(1.18e-2, color=INK2, lw=1.1, ls=(0, (4, 3)))
    ax2.annotate("1.18%: value withdrawn in Rev 13.1, about the precision of next-generation surveys", (kk[-1], 1.5e-2),
                 ha="right", color=INK, fontsize=9)
    ax2.annotate("constraint closure: exactly zero", (kk[0] * 1.15, 2.2e-8), color=INK, fontsize=9)
    ax1.set(ylabel="|growth factor / smooth-branch value − 1|, today", title="Change in linear growth")
    ax2.set(ylabel="|μ − 1|, today", title="Change in the Poisson equation")
    ax1.legend(loc="lower left", fontsize=9)
    ax2.legend(loc="center right", fontsize=9)
    fig.suptitle("P-B1 under conserved closures without anisotropic stress: departure from the smooth branch P-B0",
                 x=0.008, ha="left", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.5)
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "pb1_closures.png", dpi=170)
