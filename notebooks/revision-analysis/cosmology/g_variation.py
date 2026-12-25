"""Does the IHD sector make Newton's constant vary?  A check for the shear completion.

Revision 7.1 eq. 13 (retained from Revision 6) promotes H^2 to the "shear-completed" scalar
    Xi = Theta^2/9 + R3/6 + sigma^2/6 ,
which equals H^2 on the homogeneous background.  Since R3 + sigma^2 - (2/3) Theta^2 is the
Einstein-Hilbert Lagrangian in 3+1 form, a sector L_I = -U(Xi) shifts the coefficient of that
Lagrangian: the tensor sector keeps c_T = 1 but acquires a running mass (Revision 7.1 eq. 179),
    M_T^2 / M^2 = 1 - U'(Xi)        (densities in units of the critical density today, Xi in H0^2).

The background fixes U through rho_I = U - 2 Xi U', with the condition that the sector tends to
a constant at high expansion rate:
    U - rho_I = int_0^1 [rho_I(Xi / t^2) - rho_I(Xi)] dt ,     U' = (U - rho_I) / (2 Xi).

If the local gravitational constant follows 1/M_T^2 (no screening; on slices of uniform
expansion the sector is the same everywhere), then  Gdot/G = -alpha_M H,  alpha_M = d ln M_T^2 / d ln a.

Three versions are compared: the Legendre construction above, and the Revision 7.1 formula
M_T^2 = M_*^2 (1 - kappa_I C / 2), kappa_I = Delta^2/(1 - Delta^2), with the sharp
susceptibility C = 1/(L_log Delta) or the dressed one C = Delta/L_log.

Run with:  uv run python g_variation.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from pb1_closure import OM, Background
from fit_bao import L_LOG, f_i  # noqa: E402  (path set by pb1_closure)

HERE = Path(__file__).parent
H0_PER_YEAR = 67.8134755 / 3.0856775814e19 * 3.15576e7
LLR = (7.1e-14, 7.6e-14)             # Hofmann and Mueller 2018, per year
MESSENGER_LIMIT = 4.0e-14            # Genova et al. 2018: |Gdot/G| below this, per year
EPHEMERIS_RANGE = (-4.2e-14, 7.5e-14)   # Pitjeva and Pitjev, planetary ephemerides, per year

bg = Background(OM, 9.0e-5)
rho = lambda xi: bg.alpha * f_i(np.sqrt(bg.alpha / (bg.alpha + xi)))


def u_prime(xi):
    return quad(lambda t: rho(xi / t**2) - rho(xi), 0.0, 1.0, epsabs=1e-14, epsrel=1e-12)[0] / (2.0 * xi)


def delta(n):
    return np.sqrt(bg.alpha / (bg.alpha + bg.h(n) ** 2))


VERSIONS = {
    "Legendre construction from the dressed background": lambda n: u_prime(bg.h(n) ** 2),
    "Rev 7.1 eq. 179, sharp susceptibility": lambda n: delta(n) / (2 * L_LOG * (1 - delta(n) ** 2)),
    "Rev 7.1 eq. 179, dressed susceptibility": lambda n: delta(n) ** 3 / (2 * L_LOG * (1 - delta(n) ** 2)),
}

if __name__ == "__main__":
    out = {"H0_per_year": H0_PER_YEAR, "LLR_Gdot_over_G": LLR, "versions": {}}
    print(f"Lunar laser ranging: Gdot/G = ({LLR[0] * 1e13:.2f} +- {LLR[1] * 1e13:.2f}) e-13 per year\n")
    print(f"{'version':52s}{'1 - M_T^2/M^2 today':>20s}{'alpha_M today':>15s}{'Gdot/G, 1e-13/yr':>18s}{'from LLR':>10s}"
          f"{'d_GW/d_EM - 1, z=1':>20s}")
    for name, s in VERSIONS.items():
        h = 1e-4
        alpha_m = -(s(h) - s(-h)) / (2 * h) / (1 - s(0.0))
        gdot = -alpha_m * H0_PER_YEAR
        sigma = (gdot - LLR[0]) / LLR[1]
        dist = np.sqrt((1 - s(0.0)) / (1 - s(-np.log(2.0)))) - 1.0
        out["versions"][name] = {"one_minus_mass_ratio_today": float(s(0.0)), "alpha_M_today": float(alpha_m),
                                 "Gdot_over_G_per_year": float(gdot), "sigma_from_LLR": float(sigma),
                                 "gw_distance_ratio_minus_1_z1": float(dist),
                                 "one_minus_mass_ratio_at_z": {str(z): float(s(-np.log(1 + z))) for z in (0.347, 1.0, 3.0)}}
        print(f"{name:52s}{s(0.0):20.6f}{alpha_m:15.6f}{gdot * 1e13:18.2f}{sigma:9.1f}s{dist:20.2e}")
    # consistency: the closed form alpha_M = -eps_H (G' + U') / (1 - U') for the Legendre construction
    xi = 1.0
    gp = (rho(xi * 1.0001) - rho(xi * 0.9999)) / (0.0002 * xi)
    up = u_prime(xi)
    print(f"\nLegendre construction, closed form: alpha_M = -eps_H (rho_I' + U')/(1 - U') = {-bg.eps_h(0.0) * (gp + up) / (1 - up):.6f}")
    print(f"Limit on |alpha_M| today from lunar laser ranging (2 sigma): {(abs(LLR[0]) + 2 * LLR[1]) / H0_PER_YEAR:.4f}")
    best = out["versions"]["Legendre construction from the dressed background"]["Gdot_over_G_per_year"]
    print(f"Mercury ranging (MESSENGER): |Gdot/G| < {MESSENGER_LIMIT * 1e13:.2f}e-13 per year; the prediction is {best / MESSENGER_LIMIT:.1f} times that limit")
    print(f"Planetary ephemerides: {EPHEMERIS_RANGE[0] * 1e13:.2f}e-13 < Gdot/G < {EPHEMERIS_RANGE[1] * 1e13:.2f}e-13 per year; the prediction is {best / EPHEMERIS_RANGE[1]:.1f} times the upper end")
    out["solar_system"] = {"messenger_limit": MESSENGER_LIMIT, "ephemeris_range": EPHEMERIS_RANGE,
                           "prediction_over_messenger_limit": best / MESSENGER_LIMIT,
                           "prediction_over_ephemeris_upper": best / EPHEMERIS_RANGE[1]}
    print("\nAveraged-coupling branch, predictions by redshift (1 - M_T^2/M^2, GW distance ratio - 1, mu - 1 against today's local G):")
    s_now = u_prime(1.0)
    out["averaged_branch"] = {}
    for z in (0.0, 0.5, 1.0, 2.0, 3.0):
        s_z = u_prime(bg.h(-np.log(1 + z)) ** 2)
        row = {"one_minus_mass_ratio": float(s_z), "gw_distance_ratio_minus_1": float(np.sqrt((1 - s_now) / (1 - s_z)) - 1),
               "mu_minus_1": float((1 - s_now) / (1 - s_z) - 1)}
        out["averaged_branch"][str(z)] = row
        print(f"   z = {z:3.1f}:  {s_z:.6f}   {row['gw_distance_ratio_minus_1']:+.2e}   {row['mu_minus_1']:+.2e}")
    out["alpha_M_limit_2sigma"] = (abs(LLR[0]) + 2 * LLR[1]) / H0_PER_YEAR

    # Closed form of the action function: U = alpha_I [1 - artanh(Delta)/L_log], so that
    # rho_I = U - 2 Xi U' = alpha_I [1 - (artanh Delta + Delta)/L_log] = alpha_I F_I(Delta).
    u_closed = lambda x: bg.alpha * (1.0 - np.arctanh(np.sqrt(bg.alpha / (bg.alpha + x))) / L_LOG)
    worst = max(abs((u_closed(x) - rho(x)) / (2 * x) - u_prime(x)) for x in (1.0, 1.5, 3.0, 10.0))
    print(f"\nClosed form U = alpha_I [1 - artanh(Delta)/L_log] against the quadrature: largest difference in U' {worst:.1e}")
    out["closed_form_check"] = worst

    # Quasi-static slip of the local curvature coupling:  Psi/Phi - 1 = [(rho_I' + U')/3] (k / aH)^2.
    # Revision 13.1 appendix A quotes tau = xi A_eff K^2/(3 curlyH^2) = 194.2833831 and 777.1335323
    # at K = 0.1 and 0.2 h/Mpc, z_A = 0.3261679031.
    n_a = -np.log(1.3261679031)
    xi_a = bg.h(n_a) ** 2
    coeff = ((rho(xi_a * 1.0001) - rho(xi_a * 0.9999)) / (0.0002 * xi_a) + u_prime(xi_a)) / 3.0
    d = delta(n_a)
    conformal_h = np.exp(n_a) * bg.h(n_a) / 2997.92458
    print("\nSlip from the curvature term of the Rev 7.1 scalar, at the epoch z_A:")
    print(f"   (rho_I' + U')/3 = {coeff:.9f};   xi A_eff / 3 with xi = 1/4, A_eff = Delta(3 - Delta^2)/L_log: {0.25 * d * (3 - d * d) / L_LOG / 3:.9f}")
    out["slip"] = {"coefficient_at_zA": float(coeff), "rows": []}
    for k, quoted in ((0.1, 194.2833831), (0.2, 777.1335323)):
        tau = coeff * (k / conformal_h) ** 2
        out["slip"]["rows"].append({"k_hMpc": k, "psi_over_phi_minus_1": float(tau), "rev_13_1_tau": quoted})
        print(f"   K = {k} h/Mpc:  |Psi/Phi - 1| = {tau:.4f}    Revision 13.1 tau = {quoted}")
    c0 = ((rho(1.0001) - rho(0.9999)) / 0.0002 + u_prime(1.0)) / 3.0
    print(f"   today: coefficient {c0:.6f}; at k = 0.01, 0.1 h/Mpc: {c0 * (0.01 * 2997.92458) ** 2:.2f}, {c0 * (0.1 * 2997.92458) ** 2:.1f}")
    out["slip"]["coefficient_today"] = float(c0)

    # Can the curvature and shear terms be rescued?
    print("\nRescue attempts for the curvature and shear terms")
    print("   (a) average the scalar over a comoving length L (Gaussian window): largest slip over all k, today")
    out["rescue"] = {"window": {}}
    for big_l in (1.0, 10.0, 100.0, 1000.0, 3000.0):
        slip = 2 * c0 / np.e / (big_l / 2997.92458) ** 2
        out["rescue"]["window"][str(big_l)] = float(slip)
        print(f"       L = {big_l:6.0f} Mpc/h:  {slip:10.3g}")
    l_min = 2997.92458 * np.sqrt(2 * c0 / np.e / 0.01)
    print(f"       slip below 1% needs L above {l_min:.0f} Mpc/h; a constant local G needs L below the size of our collapsed surroundings, about 1 Mpc")
    print("   (b) keep only one of the two terms: the speed of gravitational waves changes by s/2")
    print(f"       |c_T - 1| = {s_now / 2:.4f} at the cosmic mean; the neutron-star merger GW170817 limits it to about 1e-15")
    out["rescue"]["min_length_for_1_percent_slip"] = float(l_min)
    out["rescue"]["tensor_speed_shift_single_term"] = float(s_now / 2)
    (HERE / "g_variation.json").write_text(json.dumps(out, indent=1))
