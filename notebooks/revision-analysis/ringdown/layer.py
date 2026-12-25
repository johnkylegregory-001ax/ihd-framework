"""Where the horizon response acts: depth, parity and support of a reflecting layer.

Schwarzschild, l = 2, units M = 1, time dependence e^{-i omega t}, tortoise coordinate
x = r + 2 ln(r/2 - 1) (the convention of Revision 14.7 and rw_response.py).

Everything is integrated in x, so a layer can sit arbitrarily close to the horizon.

  odd  parity: Regge-Wheeler potential
  even parity: Zerilli potential

Horizon solutions psi_in -> e^{-i omega x}, psi_out -> e^{+i omega x}.  With psi_up the solution
that is purely outgoing at infinity, P and Q are the Wronskians of psi_in and psi_out with
psi_up.  An asymptotic reflectivity R (phases referred to x = 0) gives the mode condition
P + R Q = 0, so delta omega = D R with D = -Q / P'.  D and the roots do not depend on how
psi_up is normalised.

A physical layer at x = x_w with local reflectivity r_loc,
    psi ~ e^{-i omega (x - x_w)} + r_loc e^{+i omega (x - x_w)},
is the boundary condition psi'(x_w) = -i omega Y psi(x_w), Y = (1 - r_loc) / (1 + r_loc).
Where the potential is negligible this equals an asymptotic reflectivity
R = r_loc e^{-2 i omega x_w}.

Run with:  uv run python layer.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

HERE = Path(__file__).parent
L = 2
LAM = (L - 1) * (L + 2) / 2.0
K_CH = (L - 1) * L * (L + 1) * (L + 2)          # Chandrasekhar's mu^2 (mu^2 + 2) = 24
X_MATCH = 30.0


def radius(x):
    """r(x) and f = 1 - 2/r, from u e^u = exp((x - 2)/2) with u = r/2 - 1."""
    u = lambertw(np.exp((x - 2.0) / 2.0)).real
    return 2.0 * (1.0 + u), u / (1.0 + u)


def v_over_f(r, parity):
    if parity == "odd":
        return L * (L + 1) / r**2 - 6.0 / r**3
    return 2.0 * (LAM**2 * (LAM + 1) * r**3 + 3 * LAM**2 * r**2 + 9 * LAM * r + 9) / (r**3 * (LAM * r + 3) ** 2)


def integrate_x(omega, parity, x0, y0, x1, extra=None):
    """Integrate psi'' = (V + extra - omega^2) psi from x0 to x1."""

    def rhs(x, y):
        r, f = radius(x)
        v = f * v_over_f(r, parity)
        if extra is not None:
            v = v + extra(x)
        return [y[1], (v - omega**2) * y[0]]

    return solve_ivp(rhs, (x0, x1), np.array(y0, dtype=complex), method="DOP853", rtol=1e-11, atol=1e-14).y[:, -1]


def horizon_solutions(omega, parity, x_start=-40.0, extra=None, tail=None):
    """psi_in and psi_out at X_MATCH.

    Near the horizon V = v1 e^{x/2}, which gives one correction term to e^{-/+ i omega x}.
    tail = (amp, rate) declares that extra(x) = amp e^{rate x} continues below x_start and adds
    its correction too, so the start does not have to be moved deeper (integrating the ingoing
    solution outward over a long range is unstable).
    """
    v1 = v_over_f(2.0, parity) * np.exp(-1.0)
    out = []
    for sign in (-1, +1):
        s = sign * 1j * omega
        c = v1 / (s + 0.25) * np.exp(x_start / 2.0)
        amp, dlog = 1 + c, 0.5 * c
        if tail is not None:
            b = tail[0] / (tail[1] * (2 * s + tail[1])) * np.exp(tail[1] * x_start)
            amp, dlog = amp + b, dlog + tail[1] * b
        ph = np.exp(s * x_start)
        out.append(integrate_x(omega, parity, x_start, [ph * amp, ph * (s * amp + dlog)], X_MATCH, extra))
    return out


def up_solution(omega, parity):
    """Outgoing solution at X_MATCH (value and x-derivative), any normalisation.

    Integrated inward along the complex ray r = r_m + t e^{i theta}, theta = pi/2 - arg(omega),
    on which the outgoing solution is the growing one, so any starting data converge to it.
    """
    r_m, f_m = radius(X_MATCH)
    ray = np.exp(1j * (np.pi / 2.0 - np.angle(omega)))
    t_far = 70.0 / abs(omega)

    def rhs(t, y):
        r = r_m + t * ray
        f = 1.0 - 2.0 / r
        return [y[1] * ray, (-(2.0 / r**2 / f) * y[1] - (omega**2 - f * v_over_f(r, parity)) / f**2 * y[0]) * ray]

    r_far = r_m + t_far * ray
    y = solve_ivp(rhs, (t_far, 0.0), np.array([1.0, 1j * omega / (1.0 - 2.0 / r_far)], dtype=complex),
                  method="DOP853", rtol=1e-11, atol=1e-300).y[:, -1]
    return y[0], f_m * y[1]


def _wronskian(sol, up):
    return (sol[0] * up[1] - sol[1] * up[0]) / up[0]


def pq(omega, parity, extra=None, tail=None):
    up = up_solution(omega, parity)
    s_in, s_out = horizon_solutions(omega, parity, extra=extra, tail=tail)
    return _wronskian(s_in, up) / (2j * omega), _wronskian(s_out, up) / (2j * omega)


def secant(fun, w0, w1=None, tol=1e-12, steps=60):
    w1 = w0 * (1 + 1e-5) if w1 is None else w1
    f0, f1 = fun(w0), fun(w1)
    for _ in range(steps):
        w2 = w1 - f1 * (w1 - w0) / (f1 - f0)
        w0, f0, w1, f1 = w1, f1, w2, fun(w2)
        if abs(w1 - w0) < tol:
            break
    return w1


def qnm(parity, guess=0.3737 - 0.0890j):
    return secant(lambda w: pq(w, parity)[0], guess)


def response_coefficient(parity):
    w0 = qnm(parity)
    h = 1e-5
    dp = (pq(w0 + h, parity)[0] - pq(w0 - h, parity)[0]) / (2 * h)
    return w0, -pq(w0, parity)[1] / dp, dp


def wall_mode(parity, x_w, r_loc, guess):
    """Exact mode frequency for a layer at x_w with local reflectivity r_loc(omega)."""

    def fun(w):
        r = r_loc(w)
        psi = integrate_x(w, parity, x_w, [1.0, -1j * w * (1 - r) / (1 + r)], X_MATCH)
        return _wronskian(psi, up_solution(w, parity))

    return secant(fun, guess, tol=1e-11)


def asymptotic_mode(parity, big_r, guess):
    """Mode frequency for an asymptotic reflectivity big_r(omega):  P + R Q = 0."""

    def fun(w):
        p, q = pq(w, parity)
        return p + big_r(w) * q

    return secant(fun, guess, tol=1e-11)


def exponential_profile_shift(parity, w0, dp, tau, x_c, eps):
    """First-order shift per unit eps from delta V = eps e^{2 x / tau} for x < x_c (zero above).

    Obtained by solving the perturbed problem itself at small eps, so it tests the statement
        delta omega = D R_Born,   R_Born = (1 / 2 i omega) int delta V e^{-2 i omega x} dx,
    which holds where V is negligible.
    """
    p1 = pq(w0, parity, extra=lambda x: eps * np.exp(2 * x / tau) if x < x_c else 0.0, tail=(eps, 2.0 / tau))[0]
    return -(p1 / eps) / dp


if __name__ == "__main__":
    out = {}
    print("1. Response coefficient in the two parity sectors")
    coeff = {}
    for parity in ("odd", "even"):
        w0, d, dp = response_coefficient(parity)
        coeff[parity] = (w0, d, dp)
        print(f"   {parity:4s}: M omega = {w0.real:.8f}{w0.imag:+.8f}i   D = {d.real:+.8f}{d.imag:+.8f}i   |D| = {abs(d):.6f}")
    w0, d_odd, dp_odd = coeff["odd"]
    d_even = coeff["even"][1]
    darboux = (K_CH - 12j * w0) / (K_CH + 12j * w0)
    print(f"   D_even / D_odd            = {d_even / d_odd:.8f}")
    print(f"   (K - 12 i w)/(K + 12 i w) = {darboux:.8f}   modulus {abs(darboux):.6f}, phase {np.degrees(np.angle(darboux)):+.3f} deg")
    out["coefficients"] = {
        "omega_220": [w0.real, w0.imag], "D_odd": [d_odd.real, d_odd.imag], "D_even": [d_even.real, d_even.imag],
        "ratio_even_over_odd": [(d_even / d_odd).real, (d_even / d_odd).imag],
        "darboux_factor": [darboux.real, darboux.imag], "rev_14_7_D": [0.09284284, 0.00344946]}

    print("\n2. A layer at depth d = -x_w, local reflectivity r chosen so that |r| e^{2 |Im w| d} = 0.01 (odd parity)")
    print("   depth   |R_eff/r|   exact layer shift          exact asymptotic shift      first order D r e^{2iwd}    layer vs asym   first order vs asym")
    rows = []
    for depth in (10.0, 20.0, 30.0, 40.0, 50.0):
        r0 = 0.01 * np.exp(-2 * abs(w0.imag) * depth)
        first = d_odd * r0 * np.exp(2j * w0 * depth)
        exact = wall_mode("odd", -depth, lambda w: r0, w0 + first) - w0
        asym = asymptotic_mode("odd", lambda w: r0 * np.exp(2j * w * depth), w0 + first) - w0
        rows.append({"depth": depth, "local_reflectivity": r0, "amplification": float(np.exp(2 * abs(w0.imag) * depth)),
                     "exact_layer": [exact.real, exact.imag], "exact_asymptotic": [asym.real, asym.imag],
                     "first_order": [first.real, first.imag], "layer_vs_asymptotic": abs(exact - asym) / abs(asym),
                     "first_order_vs_asymptotic": abs(first - asym) / abs(asym)})
        print(f"   {depth:5.1f}   {rows[-1]['amplification']:8.1f}   {exact.real:+.3e}{exact.imag:+.3e}i   {asym.real:+.3e}{asym.imag:+.3e}i   "
              f"{first.real:+.3e}{first.imag:+.3e}i   {rows[-1]['layer_vs_asymptotic']:.1e}         {rows[-1]['first_order_vs_asymptotic']:.1e}")
    out["depth_map"] = rows

    print("\n3. Membrane with shear viscosity eta = eta_H (1 + y), at depth 50: the two parities")
    print("   odd:  psi' = -i w psi / (1 + y)   -> r = +y/(2+y)      even: psi' = -i w (1 + y) psi   -> r = -y/(2+y)")
    rows = []
    for y in (2e-7, 2e-8, 2e-9):
        depth = 50.0
        guess = lambda sgn, dd: w0 + sgn * dd * (y / (2 + y)) * np.exp(2j * w0 * depth)
        s_odd = wall_mode("odd", -depth, lambda w: y / (2 + y), guess(+1, d_odd)) - w0
        s_even = wall_mode("even", -depth, lambda w: -y / (2 + y), guess(-1, d_even)) - coeff["even"][0]
        rows.append({"y": y, "shift_odd": [s_odd.real, s_odd.imag], "shift_even": [s_even.real, s_even.imag],
                     "ratio": [(s_even / s_odd).real, (s_even / s_odd).imag]})
        print(f"   y = {y:.0e}:  shift_even / shift_odd = {s_even / s_odd:.6f}   (prediction {-darboux:.6f})")
    print("   The same layer as a thin sheet in front of the horizon (self-energy on the master function, same sign in both parities)")
    print(f"   gives shift_even / shift_odd = D_even / D_odd = {darboux:.6f}")
    out["parity_split"] = {"prediction": [(-darboux).real, (-darboux).imag], "rows": rows}

    print("\n4. Memory time against depth profile (odd parity)")
    print("   delta V = eps e^{2 x / tau} below x_c = -15, zero above.  Prediction: D R_Born with")
    print("   R_Born = eps tau e^{2 x_c / tau} e^{-2 i w x_c} / [4 i w (1 - i w tau)]")
    rows = []
    for tau in (3.0, 4.0, 6.0, 8.0, 10.0):
        x_c = -15.0
        born = tau * np.exp(2 * x_c / tau) * np.exp(-2j * w0 * x_c) / (4j * w0 * (1 - 1j * w0 * tau))
        eps = min(1e-2, 1e-6 / abs(d_odd * born))           # keeps the shift near 1e-6: linear, above round-off
        got = exponential_profile_shift("odd", w0, dp_odd, tau, x_c, eps)
        rows.append({"tau": tau, "shift_per_eps": [got.real, got.imag], "D_R_born": [(d_odd * born).real, (d_odd * born).imag],
                     "relative_error": abs(got - d_odd * born) / abs(got), "lapse_exponent_p": 8.0 / tau})
        print(f"   tau = {tau:4.1f} (lapse exponent p = {8.0 / tau:.2f}):  shift/eps = {got.real:+.5e}{got.imag:+.5e}i   D R_Born = "
              f"{(d_odd * born).real:+.5e}{(d_odd * born).imag:+.5e}i   error {rows[-1]['relative_error']:.1e}")
    out["memory_profile_duality"] = rows

    (HERE / "layer_results.json").write_text(json.dumps(out, indent=1))
