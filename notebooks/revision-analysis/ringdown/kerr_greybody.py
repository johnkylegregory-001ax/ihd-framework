"""Energy transmission of the Kerr potential barrier (greybody factor), l = m = 2.

The Sasaki-Nakamura amplitudes used in kerr_response.py are not normalised to energy flux when
the hole spins, so the escaping energy fraction is computed here from the Teukolsky fluxes
(Teukolsky and Press 1974).  For the solution that is purely ingoing at the horizon,
    R -> B_inc r^-1 e^{-i omega r*} + B_ref r^3 e^{+i omega r*}     at infinity,
    reflected / incident energy = |C|^2 |B_ref|^2 / (256 omega^8 |B_inc|^2),
with C the Teukolsky-Starobinsky constant.  The greybody factor is one minus this.  By
reciprocity it is also the fraction of energy that escapes when a wave reaches the barrier from
inside, so the barrier's inner energy reflectivity is 1 - greybody.

Checks: the zero-spin value of Revision 14.7, and the sign change at omega = m Omega_H
(superradiance), which tests the flux formula and |C|^2 at nonzero spin.

Run with:  uv run python kerr_greybody.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import kerr_response as kr

HERE = Path(__file__).parent
M = kr.M_AZ


def starobinsky_sq(a, omega, lam):
    """|C|^2, with lam the s = -2 Teukolsky constant (lam = 4 at zero spin for l = 2)."""
    q = lam + 2.0
    x, y = a * omega * M, a * a * omega * omega
    return ((q * q + 4 * x - 4 * y) * ((q - 2) ** 2 + 36 * x - 36 * y) + (2 * q - 1) * (96 * y - 48 * x)
            + 144 * omega * omega * (1 - a * a))


def _asymptotic(a, omega, lam, sign, t_far):
    """Numerical solution that is r^3 e^{+i omega r*} (sign +1) or r^-1 e^{-i omega r*} (sign -1) at infinity.

    Integrated inward along a complex ray on which it is the growing solution.  Returns the value and
    derivative at R_MATCH for the unit-normalised solution.
    """
    rp, rm, d = kr.horizon(a)
    f = kr._teukolsky_rhs(a, omega, lam)
    ray = np.exp(1j * sign * np.pi / 2.0 * np.sign(omega))
    r_far = kr.R_MATCH + t_far * ray
    drs = (r_far * r_far + a * a) / ((r_far - rp) * (r_far - rm))
    rstar = r_far + 2 * rp / d * np.log((r_far - rp) / 2) - (2 * rm / d * np.log((r_far - rm) / 2) if a != 0 else 0.0)
    if sign > 0:
        dlog, unit = 3.0 / r_far + 1j * omega * drs, r_far**3 * np.exp(1j * omega * rstar)
    else:
        dlog, unit = -1.0 / r_far - 1j * omega * drs, np.exp(-1j * omega * rstar) / r_far
    y = solve_ivp(lambda t, y: np.array(f(kr.R_MATCH + t * ray, y)) * ray, (t_far, 0.0), np.array([1.0, dlog], dtype=complex),
                  method="DOP853", rtol=1e-12, atol=1e-300).y[:, -1]
    return y * unit              # the integration started from value 1 where the unit solution equals `unit`


def greybody(a, omega, guess):
    """Greybody factor at real omega.  Returns (value, angular constant, lam)."""
    sep = kr.separation(a, omega, guess)
    lam = sep + a * a * omega * omega - 2.0 * a * M * omega
    rp, rm, d = kr.horizon(a)
    f = kr._teukolsky_rhs(a, omega, lam)
    sigma, c = kr.frobenius(a, omega, lam, -1)
    x0 = 0.2 * d
    y0 = np.array(kr._series_value(sigma, c, x0), dtype=complex)
    r_in = solve_ivp(lambda r, y: f(r, y), (rp + x0, kr.R_MATCH), y0, method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1]
    w = lambda u: r_in[0] * u[1] - r_in[1] * u[0]                # the common factor 1/Delta cancels in the ratio
    ratios = []
    for t_far in (70.0 / abs(omega), 140.0 / abs(omega), 280.0 / abs(omega)):
        up, down = _asymptotic(a, omega, lam, +1, t_far), _asymptotic(a, omega, lam, -1, t_far)
        ratios.append(-w(down) / w(up))                           # B_ref / B_inc
    ratio = (8 * ratios[2] - 6 * ratios[1] + ratios[0]) / 3.0     # removes the 1/t_far and 1/t_far^2 errors
    refl = starobinsky_sq(a, omega, lam).real * abs(ratio) ** 2 / (256.0 * omega**8)
    return 1.0 - refl, sep, lam


def scan(a, omegas):
    w_ref, a_ref, _ = kr._MODE(a=a)
    order = np.argsort(np.abs(omegas - w_ref.real))
    res, seps = {}, {}
    for i in order:
        near = min(seps, key=lambda j: abs(omegas[j] - omegas[i])) if seps else None
        res[i], seps[i], _ = greybody(a, float(omegas[i]), a_ref if near is None else seps[near])
    return np.array([res[i] for i in range(len(omegas))])


if __name__ == "__main__":
    out = {}
    print("1. Zero spin against Revision 14.7 section 2.3")
    rows = []
    for w, quoted in ((0.20, 0.0008675686), (0.37367, 0.4685940524), (0.75, 0.9999929156)):
        g, _, _ = greybody(0.0, w, kr._MODE(a=0.0)[1])
        rows.append({"omega": w, "greybody": float(g), "rev_14_7": quoted})
        print(f"   M omega = {w:.5f}: {g:.8f}   Rev 14.7: {quoted:.8f}")
    out["zero_spin"] = rows

    spin = 0.68
    rp = kr.horizon(spin)[0]
    m_omega_h = M * spin / (2.0 * rp)
    w_mode = kr._MODE(a=spin)[0]
    print(f"\n2. Spin {spin}: m Omega_H = {m_omega_h:.5f}; 220 mode at {w_mode.real:.5f}")
    print("   omega   greybody factor")
    thr = []
    for w in (m_omega_h - 0.12, m_omega_h - 0.06, m_omega_h - 0.02, m_omega_h - 0.002, m_omega_h + 0.002, m_omega_h + 0.02, m_omega_h + 0.06):
        g, _, _ = greybody(spin, float(w), kr._MODE(a=spin)[1])
        thr.append({"omega": float(w), "greybody": float(g)})
        print(f"   {w:.4f}  {g:+.6f}")
    out["threshold_scan"] = thr

    grid = np.round(np.arange(0.20, 1.2001, 0.02), 4)
    gb = {s: scan(s, grid) for s in (0.0, spin)}
    g_mode, _, _ = greybody(spin, float(w_mode.real), kr._MODE(a=spin)[1])
    g_mode0, _, _ = greybody(0.0, 0.37367, kr._MODE(a=0.0)[1])
    print(f"\n3. At the 220 frequency: escaping energy fraction {g_mode:.4f} at spin {spin} (zero spin: {g_mode0:.4f});"
          f" amplitude factor {np.sqrt(g_mode):.4f} (zero spin: {np.sqrt(g_mode0):.4f}); inner reflectivity {np.sqrt(1 - g_mode):.4f}")
    out["at_220"] = {"omega": float(w_mode.real), "greybody": float(g_mode), "amplitude_factor": float(np.sqrt(g_mode)),
                     "inner_reflectivity": float(np.sqrt(1 - g_mode)), "zero_spin_greybody": float(g_mode0)}
    # How far the Sasaki-Nakamura amplitude ratio is from an energy ratio
    from kerr_barrier import inner_reflection
    print("\n4. Sasaki-Nakamura amplitudes against energy: g = (inner energy reflectivity) / |R_bh,SN|^2")
    print("   omega    1 - greybody   |R_bh,SN|^2      g      |c0|^2/|C|^2")
    out["sn_energy_factor"] = []
    for w in (0.45, float(w_mode.real), 0.60, 0.70):
        gbw, sep, lam = greybody(spin, w, kr._MODE(a=spin)[1])
        r_sn, _, _ = inner_reflection(spin, w, kr._MODE(a=spin)[1])
        c0 = -12j * w + lam * (lam + 2) - 12 * spin * w * (spin * w - M)
        ratio = abs(c0) ** 2 / starobinsky_sq(spin, w, lam).real
        g = (1 - gbw) / abs(r_sn) ** 2
        out["sn_energy_factor"].append({"omega": w, "g": float(g), "c0_over_C_sq": float(ratio)})
        print(f"   {w:.4f}   {1 - gbw:.5f}        {abs(r_sn) ** 2:.5f}      {g:.5f}   {ratio:.5f}")
    out["m_omega_h"] = float(m_omega_h)
    out["grid"] = {"omega": grid.tolist(), "spin_0.0": gb[0.0].tolist(), f"spin_{spin}": gb[spin].tolist()}

    from film_stack import geometric, stack_reflectivity
    depth = json.loads((HERE / "film_depth.json").read_text())["rows"][2]["depth"]      # CMB rule, spin 0.68
    print(f"\n5. First echo for the agreed stack with its outermost film at depth {depth:.1f} (spin {spin})")
    print("   amplitude factor = sqrt(escaping energy fraction) x |rho(k)|, k = omega - m Omega_H")
    esc = np.sqrt(np.clip(gb[spin], 0.0, None))
    i_mode = int(np.argmin(np.abs(grid - w_mode.real)))
    out["first_echo"] = {"depth": depth}
    for a_step in (8.0, 24.0):
        rho = np.abs(stack_reflectivity((grid - m_omega_h).astype(complex), geometric(depth, a_step, 8, 0.12, 0.7)))
        out["first_echo"][str(a_step)] = {"abs_rho": rho.tolist(), "factor": (esc * rho).tolist()}
        print(f"   spacing {a_step:4.0f}: at the 220 frequency |rho| = {rho[i_mode]:.3f}, factor {esc[i_mode] * rho[i_mode]:.3f};"
              f" later echoes change it by at most {100 * np.sqrt(1 - g_mode) * rho.max():.0f}%")
    (HERE / "kerr_greybody.json").write_text(json.dumps(out, indent=1))
