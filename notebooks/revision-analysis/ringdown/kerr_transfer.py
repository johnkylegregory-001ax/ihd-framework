"""Complex transfer coefficients of the Kerr barrier for a wave coming from inside (l = m = 2).

Near the horizon the solution that is r^3 e^{+i omega r*} at infinity is
    R_up = A (Delta^2 e^{-i k r*}) + B (e^{+i k r*}),      k = omega - m Omega_H.
With c_in, c_out the Sasaki-Nakamura constants of the two horizon solutions:

    R_bh  = c_in A / (c_out B)          what the barrier sends back down, per unit outgoing amplitude
    1 / (c_out B)                       amplitude reaching infinity, per unit outgoing amplitude
    D     = c_in A / (c_out dB/domega)  at the mode frequency, where B = 0

If the wave entering the horizon is the ringdown mode itself, the first echo is, relative to the
ringdown at the same frequency,
    T1(omega) = rho(omega) * c_in(w0) A(w0) / (c_out(omega) B(omega)),
with rho the stack's reflectivity in the Sasaki-Nakamura convention; later echoes multiply by
R_bh rho each.  Near the mode T1 -> D rho / (omega - w0).

Run with:  uv run python kerr_transfer.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

import kerr_response as kr
from kerr_greybody import greybody, starobinsky_sq

HERE = Path(__file__).parent
M = kr.M_AZ


def _unit_up(a, omega, lam):
    """R_up and dR_up/dr at R_MATCH, normalised to r^3 e^{i omega r*} at infinity."""
    rp, rm, d = kr.horizon(a)
    f = kr._teukolsky_rhs(a, omega, lam)
    ray = np.exp(1j * (np.pi / 2.0 - np.angle(omega)))
    vals = []
    for t_far in (70.0 / abs(omega), 140.0 / abs(omega), 280.0 / abs(omega)):
        r_far = kr.R_MATCH + t_far * ray
        drs = (r_far * r_far + a * a) / ((r_far - rp) * (r_far - rm))
        rstar = r_far + 2 * rp / d * np.log((r_far - rp) / 2) - (2 * rm / d * np.log((r_far - rm) / 2) if a != 0 else 0.0)
        y = solve_ivp(lambda t, y: np.array(f(kr.R_MATCH + t * ray, y)) * ray, (t_far, 0.0),
                      np.array([1.0, 3.0 / r_far + 1j * omega * drs], dtype=complex), method="DOP853", rtol=1e-12, atol=1e-300).y[:, -1]
        vals.append(y * r_far**3 * np.exp(1j * omega * rstar))
    return (8 * vals[2] - 6 * vals[1] + vals[0]) / 3.0


def pieces(a, omega, sep_guess):
    """A, B, c_in, c_out and the angular constant at one (possibly complex) frequency."""
    sep = kr.separation(a, omega, sep_guess)
    lam = sep + a * a * omega * omega - 2.0 * a * M * omega
    rp, rm, d = kr.horizon(a)
    f = kr._teukolsky_rhs(a, omega, lam)
    k = omega - M * a / (2.0 * rp)
    c_in, c_out, norm = kr.sn_horizon_constants(a, omega, lam)
    x = 1e-9
    n_in = x ** (2.0 - 1j * ((rp * rp + a * a) * omega - a * M) / d) / ((x * (x + d)) ** 2 * np.exp(-1j * k * kr.tortoise(rp + x, a)))
    sols = []
    for sign, scale in ((-1, n_in), (+1, norm)):
        sigma, c = kr.frobenius(a, omega, lam, sign)
        y0 = np.array(kr._series_value(sigma, c, 0.2 * d), dtype=complex)
        sols.append(solve_ivp(lambda r, y: f(r, y), (rp + 0.2 * d, kr.R_MATCH), y0, method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1] / scale)
    up = _unit_up(a, omega, lam)
    delta_m = (kr.R_MATCH - rp) * (kr.R_MATCH - rm)
    w = lambda u, v: (u[0] * v[1] - u[1] * v[0]) / delta_m
    w0 = 4j * k * rp - 2.0 * d
    return {"A": -w(sols[1], up) / w0, "B": w(sols[0], up) / w0, "c_in": c_in, "c_out": c_out, "lam": lam, "sep": sep,
            "w_in_out": w(sols[0], sols[1]), "w0": w0}


if __name__ == "__main__":
    out = {}
    print("1. Zero spin: amplitude reaching infinity against the Regge-Wheeler transmission 1/P")
    import rw_response as rw
    rows = []
    for w in (0.30, 0.37367, 0.50, 0.80):
        pc = pieces(0.0, w, kr._MODE(a=0.0)[1])
        c0 = -12j * w + pc["lam"] * (pc["lam"] + 2)
        t_sn = (-c0 / (4 * w * w)) / (pc["c_out"] * pc["B"])       # Sasaki-Nakamura amplitude at infinity per unit outgoing
        t_rw = 1.0 / rw.amplitudes(w)[0]
        rows.append({"omega": w, "ratio": [float((t_sn / t_rw).real), float((t_sn / t_rw).imag)],
                     "wronskian_check": float(abs(pc["w_in_out"] / pc["w0"] - 1))})
        print(f"   M omega = {w:.5f}: ratio to 1/P = {t_sn / t_rw:.6f}   |T| = {abs(t_rw):.5f}   horizon Wronskian check {rows[-1]['wronskian_check']:.1e}")
    out["zero_spin_transmission"] = rows

    spin = 0.68
    w_ref, sep_ref, _ = kr._MODE(a=spin)
    h = 1e-5
    p0, pp, pm = pieces(spin, w_ref, sep_ref), pieces(spin, w_ref + h, sep_ref), pieces(spin, w_ref - h, sep_ref)
    d_here = p0["c_in"] * p0["A"] / (p0["c_out"] * (pp["B"] - pm["B"]) / (2 * h))
    d_ref = complex(*json.loads((HERE / "kerr_results.json").read_text())["response"]["0.68"]["D"])
    print(f"\n2. Spin {spin}: response coefficient from these pieces {d_here:.6f}   kerr_response.py: {d_ref:.6f}   |B| at the mode {abs(p0['B']):.1e}")
    out["D_check"] = {"here": [d_here.real, d_here.imag], "kerr_response": [d_ref.real, d_ref.imag]}
    source = p0["c_in"] * p0["A"]
    c0 = lambda w, lam: -12j * w + lam * (lam + 2) - 12 * spin * w * (spin * w - M)
    c0_mode = c0(w_ref, p0["lam"])

    rp = kr.horizon(spin)[0]
    m_omega_h = M * spin / (2.0 * rp)
    grid = np.round(np.arange(0.20, 1.5001, 0.01), 4)       # starts well below the barrier, where nothing gets through
    order = np.argsort(np.abs(grid - w_ref.real))
    store, seps = {}, {}
    for i in order:
        w = float(grid[i])
        near = min(seps, key=lambda j: abs(grid[j] - grid[i])) if seps else None
        guess = sep_ref if near is None else seps[near]
        pc = pieces(spin, w, guess)
        gb, _, _ = greybody(spin, w, guess)
        seps[i] = pc["sep"]
        r_bh = pc["c_in"] * pc["A"] / (pc["c_out"] * pc["B"])
        csq = starobinsky_sq(spin, w, pc["lam"]).real
        d_ts = np.sqrt(csq - 144.0 * w * w)
        # energy per unit amplitude, ingoing over outgoing (from energy conservation of the in- and up-solutions)
        g = gb**2 * 64 * w**6 * abs(pc["w0"]) ** 2 * abs(pc["B"]) ** 4 * abs(pc["c_out"]) ** 2 / (csq * abs(pc["c_in"]) ** 2)
        first = source / (pc["c_out"] * pc["B"])
        store[i] = (first * c0(w, pc["lam"]) * w_ref**2 / (c0_mode * w * w), r_bh, np.sqrt(g), (d_ts - 12j * w) / (d_ts + 12j * w), gb,
                    (1.0 - gb) / abs(r_bh) ** 2, first)
    col = lambda j: [store[i][j] for i in range(len(grid))]
    cplx = lambda v: {"re": np.real(v).tolist(), "im": np.imag(v).tolist()}
    out["kernel"] = {"spin": spin, "omega": grid.tolist(), "m_omega_h": float(m_omega_h), "mode": [w_ref.real, w_ref.imag],
                     "first": cplx(col(0)), "r_bh": cplx(col(1)), "sqrt_g": [float(v) for v in col(2)],
                     "parity": cplx(col(3)), "greybody": [float(v) for v in col(4)], "first_curvature_level": cplx(col(6))}
    i_mode = int(np.argmin(np.abs(grid - w_ref.real)))
    print("\n3. Kernel on the real axis, spin 0.68")
    print("   first = first-echo factor per unit Sasaki-Nakamura reflectivity; g = energy per unit amplitude, ingoing / outgoing")
    print("   omega   |first|   |R_bh,SN|   sqrt(g)   sqrt(g) from 1 - greybody   escaping energy   |first| x sqrt(g)")
    for w in (0.20, 0.30, 0.36, 0.42, 0.48, float(grid[i_mode]), 0.60, 0.80, 1.00, 1.50):
        i = int(np.argmin(np.abs(grid - w)))
        st = store[i]
        print(f"   {grid[i]:.2f}    {abs(st[0]):.4f}    {abs(st[1]):.4f}      {st[2]:.4f}       {np.sqrt(max(st[5], 0)):.4f}                 {st[4]:.5f}          {abs(st[0]) * st[2]:.4f}")
    print(f"   near the mode |first| x |omega - w0| = {abs(store[i_mode][0]) * abs(grid[i_mode] - w_ref):.4f}; |D| = {abs(d_ref):.4f}")
    (HERE / "kerr_transfer.json").write_text(json.dumps(out, indent=1))
