"""Response of the Kerr 220 ringdown frequency to a reflective horizon.

Extends rw_response.py to spinning black holes.  Units M = 1; s = -2, l = m = 2, n = 0.

Teukolsky radial equation (multiplied by Delta):
    Delta^2 R'' - Delta Delta' R' + [K^2 + 4i(r-1)K - (8 i omega r + lambda) Delta] R = 0,
    Delta = (r - r+)(r - r-),  K = (r^2 + a^2) omega - a m,  lambda = A + a^2 omega^2 - 2 a m omega.

Horizon solutions, with k = omega - m Omega_H and r* the usual Kerr tortoise coordinate:
    R_in  -> Delta^2 e^{-i k r*}      (ingoing; the black-hole solution)
    R_out -> e^{+i k r*}              (outgoing from the horizon)
A reflective horizon is R = R_in + R_T R_out.  The ringdown frequency solves
P(omega) + R_T Q(omega) = 0, where P, Q are Wronskians with the solution that is purely
outgoing at infinity, so  delta omega = -R_T Q(omega_0) / P'(omega_0).

Reflectivity convention.  The corpus defines R for a non-spinning hole on the
Regge-Wheeler function.  For Kerr this module uses the Sasaki-Nakamura function X, which
reduces to Regge-Wheeler at a = 0 and is the usual choice for reflective spinning objects:
    X -> e^{-i k r*} + R_SN e^{+i k r*}   at the horizon,
so  delta omega = D R_SN  with  D = -(c_in / c_out) Q / P'.

The outgoing solution at infinity is obtained without asymptotic series: integrating
inward along the complex ray r = r_m + t e^{i theta}, theta = pi/2 - arg(omega), any
initial data converge onto the solution that decays along the ray, which is the outgoing one.
"""

import mpmath as mp
import numpy as np
import qnm
from qnm.angular import sep_const_closest
from scipy.integrate import solve_ivp

M_AZ = 2          # azimuthal number m
R_MATCH = 8.0
_MODE = qnm.modes_cache(s=-2, l=2, m=M_AZ, n=0)


def horizon(a):
    d = 2.0 * np.sqrt(1.0 - a * a)
    return 1.0 + d / 2.0, 1.0 - d / 2.0, d


def tortoise(r, a):
    rp, rm, d = horizon(a)
    if d < 1e-12:
        raise ValueError("extremal")
    return r + 2.0 * rp / d * np.log((r - rp) / 2.0) - (2.0 * rm / d * np.log((r - rm) / 2.0) if a != 0 else 0.0)


def separation(a, omega, guess):
    return sep_const_closest(guess, -2, a * omega, M_AZ, 20)


def _w_poly(a, omega, lam):
    """Taylor coefficients in x = r - r+ of W = K^2 + 4i(r-1)K - (8 i omega r + lambda) Delta."""
    rp, rm, d = horizon(a)
    P = np.polynomial.Polynomial
    k_ = P([(rp * rp + a * a) * omega - a * M_AZ, 2.0 * rp * omega, omega])
    delta = P([0.0, d, 1.0])
    w = k_ * k_ + 4j * P([d / 2.0, 1.0]) * k_ - (8j * omega * P([rp, 1.0]) + lam) * delta
    c = np.zeros(5, dtype=complex)
    c[: len(w.coef)] = w.coef
    return c


def frobenius(a, omega, lam, sign, terms=80, ctx=None):
    """Series coefficients c_n of R = x^sigma sum c_n x^n at the horizon.

    sign = -1: ingoing, sigma = 2 - i kappa.   sign = +1: outgoing, sigma = i kappa.
    kappa = K(r+) / (r+ - r-).  With ctx = mpmath the recursion runs in multiprecision.
    """
    rp, rm, d = horizon(a)
    w = _w_poly(a, omega, lam)
    kappa = ((rp * rp + a * a) * omega - a * M_AZ) / d
    sigma = (2.0 - 1j * kappa) if sign < 0 else 1j * kappa
    if ctx is not None:
        w = [ctx.mpc(v) for v in w]
        sigma, d = ctx.mpc(sigma), ctx.mpf(d)
        c = [ctx.mpc(1)]
    else:
        c = [1.0 + 0j]
    get = lambda i: c[i] if i >= 0 else 0
    for n in range(1, terms):
        s0, s1, s2 = n + sigma, n - 1 + sigma, n - 2 + sigma
        lead = s0 * (s0 - 1) * d * d - s0 * d * d + w[0]
        rhs = (get(n - 1) * (2 * d * s1 * (s1 - 1) - 3 * d * s1 + w[1])
               + get(n - 2) * (s2 * (s2 - 1) - 2 * s2 + w[2]) + get(n - 3) * w[3] + get(n - 4) * w[4])
        c.append(-rhs / lead)
    return sigma, c


def _series_value(sigma, c, x):
    n = np.arange(len(c))
    c = np.array(c, dtype=complex)
    r_ = x**sigma * np.sum(c * x**n)
    dr = x ** (sigma - 1) * np.sum(c * (n + sigma) * x**n)
    return r_, dr


def _teukolsky_rhs(a, omega, lam):
    rp, rm, d = horizon(a)

    def f(r, y):
        delta = (r - rp) * (r - rm)
        k_ = (r * r + a * a) * omega - a * M_AZ
        w = k_ * k_ + 4j * (r - 1.0) * k_ - (8j * omega * r + lam) * delta
        return y[1], (2.0 * (r - 1.0) * y[1] - w * y[0] / delta) / delta

    return f


def wronskians(a, omega, lam, theta):
    """P and Q: Teukolsky Wronskians of the two horizon solutions with the outgoing solution."""
    rp, rm, d = horizon(a)
    f = _teukolsky_rhs(a, omega, lam)
    x0 = 0.2 * d
    sols = []
    for sign in (-1, +1):
        sigma, c = frobenius(a, omega, lam, sign)
        y0 = np.array(_series_value(sigma, c, x0), dtype=complex)
        s = solve_ivp(lambda r, y: f(r, y), (rp + x0, R_MATCH), y0, method="DOP853", rtol=1e-12, atol=1e-14)
        sols.append(s.y[:, -1])
    # outgoing solution: inward along the complex ray
    ray = np.exp(1j * theta)
    t_far = 70.0 / abs(omega)
    r_far = R_MATCH + t_far * ray
    y_far = np.array([1.0, 1j * omega + 3.0 / r_far], dtype=complex)
    up = solve_ivp(lambda t, y: np.array(f(R_MATCH + t * ray, y)) * ray, (t_far, 0.0), y_far, method="DOP853",
                   rtol=1e-12, atol=1e-300).y[:, -1]
    delta_m = (R_MATCH - rp) * (R_MATCH - rm)
    wr = lambda y: (y[0] * up[1] - y[1] * up[0]) / delta_m / up[0]     # divided by R_up(r_m) to keep O(1)
    return wr(sols[0]), wr(sols[1])


def sn_horizon_constants(a, omega, lam):
    """c_in and c_out:  X = c e^{-/+ i k r*} at the horizon for R_in and R_out (Sasaki-Nakamura).

    c_in is closed-form.  c_out involves cancellations of order 1/Delta^2, so it is evaluated in
    multiprecision with every derived quantity (r+, exponent, series) built from the same inputs.
    """
    rp, rm, d = horizon(a)
    k = omega - M_AZ * a / (2.0 * rp)
    c_in = 4.0 * np.sqrt(2.0 * rp) * (rp - 1.0 - 2j * rp * k) * (d - 2j * rp * k)

    mp.mp.dps = 80
    a_, om, lam_ = mp.mpf(a), mp.mpc(omega), mp.mpc(lam)
    d_ = 2 * mp.sqrt(1 - a_ * a_)
    rp_, rm_ = 1 + d_ / 2, 1 - d_ / 2
    k_h = (rp_ * rp_ + a_ * a_) * om - a_ * M_AZ                 # K at the horizon
    sigma = 1j * k_h / d_
    # W = K^2 + 4i(r-1)K - (8 i omega r + lambda) Delta as a polynomial in x = r - r+
    pk = [k_h, 2 * rp_ * om, om]
    mul = lambda p, q: [mp.fsum(p[i] * q[n - i] for i in range(len(p)) if 0 <= n - i < len(q))
                        for n in range(len(p) + len(q) - 1)]
    add = lambda p, q: [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(max(len(p), len(q)))]
    w = add(add(mul(pk, pk), [4j * c for c in mul([d_ / 2, 1], pk)]),
            [-c for c in mul([8j * om * rp_ + lam_, 8j * om], [0, d_, 1])])
    w += [0] * (5 - len(w))
    c = [mp.mpc(1)]
    get = lambda i: c[i] if i >= 0 else 0
    for n in range(1, 40):
        s0, s1, s2 = n + sigma, n - 1 + sigma, n - 2 + sigma
        lead = s0 * (s0 - 1) * d_ * d_ - s0 * d_ * d_ + w[0]
        rhs = (get(n - 1) * (2 * d_ * s1 * (s1 - 1) - 3 * d_ * s1 + w[1])
               + get(n - 2) * (s2 * (s2 - 1) - 2 * s2 + w[2]) + get(n - 3) * w[3] + get(n - 4) * w[4])
        c.append(-rhs / lead)

    x = mp.mpf(10) ** -20
    r = rp_ + x
    rr = x**sigma * mp.fsum(cn * x**n for n, cn in enumerate(c))
    dr = x ** (sigma - 1) * mp.fsum(cn * (n + sigma) * x**n for n, cn in enumerate(c))
    delta = x * (x + d_)
    kk = (r * r + a_ * a_) * om - a_ * M_AZ
    beta = 2 * delta * (-1j * kk + r - 1 - 2 * delta / r)
    alpha = -1j * kk * beta / delta**2 + 3j * (2 * r * om) + lam_ + 6 * delta / r**2
    big_x = mp.sqrt(r * r + a_ * a_) / delta * (alpha * rr + beta / delta * dr)
    rstar = r + 2 * rp_ / d_ * mp.log((r - rp_) / 2) - (2 * rm_ / d_ * mp.log((r - rm_) / 2) if a != 0 else 0)
    k_mp = om - M_AZ * a_ / (2 * rp_)
    norm = rr / mp.exp(1j * k_mp * rstar)                 # R_out series / e^{+i k r*}
    c_out = complex(big_x / mp.exp(1j * k_mp * rstar) / norm)
    return c_in, c_out, complex(norm)


def response(a, verbose=False):
    """Mode frequency and the coefficients D (Sasaki-Nakamura reflectivity) and D_T (Teukolsky ratio)."""
    w_ref, a_ref, _ = _MODE(a=a)
    theta = np.pi / 2.0 - np.angle(w_ref)

    def pq(w):
        lam = separation(a, w, a_ref) + a * a * w * w - 2.0 * a * M_AZ * w
        return wronskians(a, w, lam, theta)

    w0, w1 = w_ref, w_ref * (1 + 1e-5)
    p0, p1 = pq(w0)[0], pq(w1)[0]
    for _ in range(30):
        w2 = w1 - p1 * (w1 - w0) / (p1 - p0)
        w0, p0, w1, p1 = w1, p1, w2, pq(w2)[0]
        if abs(w1 - w0) < 1e-12:
            break
    w0 = w1
    h = 1e-5
    dp = (pq(w0 + h)[0] - pq(w0 - h)[0]) / (2 * h)
    q = pq(w0)[1]
    lam0 = separation(a, w0, a_ref) + a * a * w0 * w0 - 2.0 * a * M_AZ * w0
    c_in, c_out, norm = sn_horizon_constants(a, w0, lam0)
    # horizon solutions used above are x^sigma series; convert to e^{-/+ i k r*} normalisation
    rp, rm, d = horizon(a)
    k = w0 - M_AZ * a / (2.0 * rp)
    x = 1e-9
    rs = tortoise(rp + x, a)
    n_in = x ** (2.0 - 1j * ((rp * rp + a * a) * w0 - a * M_AZ) / d) / ((x * (x + d)) ** 2 * np.exp(-1j * k * rs))
    d_t = -(q / norm) / (dp / n_in)            # per unit Teukolsky ratio of e^{+ikr*} to Delta^2 e^{-ikr*}
    d_sn = d_t * c_in / c_out
    if verbose:
        print(f"a = {a}: omega_0 = {w0:.10f} (qnm package {w_ref:.10f}), |P| at root {abs(pq(w0)[0]):.1e}")
    return w0, d_sn, d_t, k


if __name__ == "__main__":
    for a in (0.0, 0.3, 0.5, 0.68, 0.7, 0.8, 0.9):
        w0, d_sn, d_t, k = response(a, verbose=True)
        print(f"        D = {d_sn.real:+.6f} {d_sn.imag:+.6f} i   |D| = {abs(d_sn):.6f}   k = {k:.5f}")


def exact_shift(a, r_sn):
    """Mode frequency for a finite Sasaki-Nakamura reflectivity r_sn (no linearisation)."""
    w_ref, a_ref, _ = _MODE(a=a)
    theta = np.pi / 2.0 - np.angle(w_ref)
    rp, rm, d = horizon(a)

    def g(w):
        lam = separation(a, w, a_ref) + a * a * w * w - 2.0 * a * M_AZ * w
        p, q = wronskians(a, w, lam, theta)
        c_in, c_out, norm = sn_horizon_constants(a, w, lam)
        k = w - M_AZ * a / (2.0 * rp)
        x = 1e-9
        n_in = x ** (2.0 - 1j * ((rp * rp + a * a) * w - a * M_AZ) / d) / (
            (x * (x + d)) ** 2 * np.exp(-1j * k * tortoise(rp + x, a)))
        return p / n_in + r_sn * (c_in / c_out) * q / norm

    w0, w1 = w_ref, w_ref + 1e-4
    g0, g1 = g(w0), g(w1)
    for _ in range(40):
        w2 = w1 - g1 * (w1 - w0) / (g1 - g0)
        w0, g0, w1, g1 = w1, g1, w2, g(w2)
        if abs(w1 - w0) < 1e-11:
            break
    return w1 - w_ref
