"""Echo transfer function of a film stack on a non-spinning black hole (even parity).

With the black-hole solution sending Z_H(omega) e^{-i omega x} into the horizon, a stack of
reflectivity R (phases referred to x = 0) adds the outgoing wave

    echo(omega, x) = K(omega) Z_H(omega) psi_up(x),      K = (R / P) / (1 - R_bh R),

where psi_up is the solution that is e^{+i omega x} at infinity,
psi_up = -Q e^{-i omega x} + P e^{+i omega x} at the horizon, T = 1/P is the transmission of the
barrier for a wave coming from inside, and R_bh = -Q/P is what the barrier sends back down.
Expanding 1/(1 - R_bh R) gives the first echo, R T, then the later ones.

Run with:  uv run python echo_transfer.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent
X_NEAR = -40.0
R_SWITCH = 3.0


def v_even(r, ell):
    lam = (ell - 1) * (ell + 2) / 2.0
    return (1 - 2 / r) * 2 * (lam**2 * (lam + 1) * r**3 + 3 * lam**2 * r**2 + 9 * lam * r + 9) / (r**3 * (lam * r + 3) ** 2)


def radius(x):
    c = (x - 2.0) / 2.0
    if c < 300.0:
        u = lambertw(np.exp(c)).real
    else:
        u = c - np.log(c)
        for _ in range(4):
            u -= (u + np.log(u) - c) / (1.0 + 1.0 / u)
    return 2.0 * (1.0 + u)


def barrier(omega, ell=2, x_obs=None):
    """P, Q (and psi_up at x_obs) for real omega > 0, from one inward integration of psi_up."""
    r_far = max(300.0 / omega, 250.0)
    b1 = 1j * ell * (ell + 1) / (2 * omega)
    x_far = r_far + 2 * np.log(r_far / 2 - 1)
    f_far = 1 - 2 / r_far
    ph = np.exp(1j * omega * x_far)
    y = [ph * (1 + b1 / r_far), ph * (1j * omega * (1 + b1 / r_far) / f_far - b1 / r_far**2)]     # psi, dpsi/dr

    def rhs_r(r, y):
        f = 1 - 2 / r
        return [y[1], -(2 / r**2 / f) * y[1] - (omega**2 - v_even(r, ell)) / f**2 * y[0]]

    psi_obs = None
    stops = [r_far] + ([radius(x_obs)] if x_obs is not None else []) + [R_SWITCH]
    for a, b in zip(stops[:-1], stops[1:]):
        y = solve_ivp(rhs_r, (a, b), np.array(y, dtype=complex), method="DOP853", rtol=1e-10, atol=1e-13).y[:, -1]
        if x_obs is not None and b == stops[1]:
            psi_obs = y[0]

    def rhs_x(x, y):
        r = radius(x)
        return [y[1], (v_even(r, ell) - omega**2) * y[0]]

    x_sw = R_SWITCH + 2 * np.log(R_SWITCH / 2 - 1)
    psi, dpsi = solve_ivp(rhs_x, (x_sw, X_NEAR), np.array([y[0], (1 - 2 / R_SWITCH) * y[1]], dtype=complex),
                          method="DOP853", rtol=1e-10, atol=1e-13).y[:, -1]
    p = (dpsi + 1j * omega * psi) * np.exp(-1j * omega * X_NEAR) / (2j * omega)
    q = (dpsi - 1j * omega * psi) * np.exp(1j * omega * X_NEAR) / (2j * omega)
    return (p, q) if x_obs is None else (p, q, psi_obs)


def transfer(omega, films, ell=2):
    """K, the first-echo part R T, and the barrier coefficients, for an array of real omega > 0."""
    pq = np.array([barrier(w, ell) for w in omega])
    p, q = pq[:, 0], pq[:, 1]
    r = stack_reflectivity(omega, films)
    return (r / p) / (1 + r * q / p), r / p, 1 / p, -q / p


# the agreed family: equal steps in depth, strength fading with depth, no memory per film
def fading_stack(first, spacing, y0=0.12, ratio=0.7, n=8):
    return geometric(first, spacing, n, y0, ratio)


if __name__ == "__main__":
    out = {}
    print("1. Barrier coefficients against Revision 14.7 section 2.3 (greybody factor of the Zerilli potential, l = 2)")
    rows = []
    for w, quoted in ((0.20, 0.0008675686), (0.37367, 0.4685940524), (0.75, 0.9999929156)):
        p, q = barrier(w)
        rows.append({"omega": w, "greybody": float(1 / abs(p) ** 2), "rev_14_7": quoted, "flux_check": float(abs(abs(p) ** 2 - abs(q) ** 2 - 1))})
        print(f"   M omega = {w:.5f}:  1/|P|^2 = {1 / abs(p) ** 2:.10f}   Rev 14.7: {quoted:.10f}   | |P|^2 - |Q|^2 - 1 | = {rows[-1]['flux_check']:.1e}")
    out["barrier_check"] = rows

    print("\n2. Transmission of the barrier at each mode's own frequency (even parity)")
    modes = {"220": (2, 0.37367), "330": (3, 0.59944), "440": (4, 0.80918)}
    out["mode_transmission"] = {}
    for name, (ell, w) in modes.items():
        p, q = barrier(w, ell)
        out["mode_transmission"][name] = {"abs_T": float(1 / abs(p)), "abs_R_bh": float(abs(q / p))}
        print(f"   {name}: |T| = {1 / abs(p):.4f}   |R_bh| = {abs(q / p):.4f}")

    print("\n3. First-echo strength |R T| at the mode frequencies, fading stack (y0 = 0.12, ratio 0.7, 8 films)")
    print("   spacing      220       330       440")
    out["first_echo"] = {}
    for a in (2.0, 4.0, 8.0, 12.0, 16.0):
        vals = []
        for name, (ell, w) in modes.items():
            p, _ = barrier(w, ell)
            vals.append(float(abs(stack_reflectivity(np.array([w]), fading_stack(40.0, a))[0] / p)))
        out["first_echo"][str(a)] = dict(zip(modes, vals))
        print(f"   {a:5.1f}     " + "    ".join(f"{v:.4f}" for v in vals))

    print("\n4. Transfer function against the evolved waveform (fading stack, outermost depth 40, spacing 4)")
    import wall_evolution as we
    films = fading_stack(40.0, 4.0)
    x_rec = -30.0
    t, bh, horizon_wave = we.evolve(we.X_ABSORB, parity="even", probe=x_rec)
    _, w_stack = we.evolve(we.X_ABSORB, films=films, parity="even")
    n = len(t)
    omega = -2 * np.pi * np.fft.fftfreq(n, we.DT)
    use = (np.abs(omega) > 0.03) & (np.abs(omega) < 8.0)
    pos = np.unique(np.abs(omega[use]))
    resp = {}
    for w in pos:
        p, q, psi_obs = barrier(w, 2, we.X_OBS)
        r = stack_reflectivity(np.array([w]), films)[0]
        resp[w] = (r / p) / (1 + r * q / p) * psi_obs
    h = np.zeros(n, dtype=complex)
    for i in np.flatnonzero(use):
        v = resp[abs(omega[i])]
        h[i] = v if omega[i] > 0 else np.conj(v)
    z_h = np.fft.fft(horizon_wave) * np.exp(1j * omega * x_rec)
    predicted = np.real(np.fft.ifft(h * z_h))
    evolved = w_stack - bh
    peak = np.abs(bh).max()
    m = (t > 130) & (t < 400)
    err = np.abs(evolved - predicted)[m].max() / np.abs(evolved[m]).max()
    print(f"   largest difference between predicted and evolved echo signal: {err:.1e} of the echo peak")
    out["validation"] = {"films": films, "relative_difference": float(err), "echo_peak_over_primary": float(np.abs(evolved).max() / peak)}
    np.savez_compressed(HERE / "echo_transfer_waves.npz", t=t, evolved=evolved / peak, predicted=predicted / peak)

    print("\n5. Transfer function on a frequency grid (saved for the figure)")
    grid = np.linspace(0.05, 1.2, 461)
    curves = {}
    for a in (4.0, 8.0):
        k_, first, tr, rb = transfer(grid, fading_stack(40.0, a))
        curves[str(a)] = {"abs_K": np.abs(k_).tolist(), "abs_first": np.abs(first).tolist()}
        print(f"   spacing {a}: largest |K| = {np.abs(k_).max():.4f} at M omega = {grid[np.abs(k_).argmax()]:.3f}")
    out["grid"] = {"omega": grid.tolist(), "abs_T": np.abs(tr).tolist(), "abs_R_bh": np.abs(rb).tolist(), "curves": curves}
    (HERE / "echo_transfer.json").write_text(json.dumps(out, indent=1))
