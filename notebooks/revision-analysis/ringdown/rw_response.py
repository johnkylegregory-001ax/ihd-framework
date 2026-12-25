"""Response of the Schwarzschild 220 ringdown frequency to a reflective horizon.

Independent calculation of the coefficient D in  delta(M omega) = D R  (Revision 14.7 section 3).

Regge-Wheeler equation, units M = 1, tortoise coordinate x = r + 2 ln(r/2 - 1):
    psi'' + (omega^2 - V) psi = 0,   V = (1 - 2/r) [l(l+1)/r^2 - 6/r^3].
With psi -> e^{-i omega x} + R e^{+i omega x} at the horizon, the incoming amplitude at
infinity is A_in = P(omega) + R Q(omega).  The ringdown frequency solves A_in = 0, so to
first order in R:  delta omega = -R Q(omega_0) / P'(omega_0).
"""

import numpy as np
from scipy.integrate import solve_ivp

L = 2
LL = L * (L + 1)


def _horizon_solution(omega, sign, r_match):
    """psi = exp(sign * i omega x) u(r), u(2) = 1.  Returns psi and dpsi/dx at r_match."""
    s = sign * 1j * omega
    v = lambda r: LL / r**2 - 6.0 / r**3
    # f u'' + (f' + 2 s) u' - v u = 0, with f = 1 - 2/r; series start u = 1 + c1 (r-2) + c2 (r-2)^2
    c1 = v(2.0) / (0.5 + 2.0 * s)
    # second-order coefficient from expanding the equation about r = 2
    f1, f2 = 0.5, -0.5                 # f = f1 e + f2 e^2,  f' = f1 + 2 f2 e
    v0, v1 = v(2.0), -2.0 * LL / 8.0 + 18.0 / 16.0
    c2 = (v1 + v0 * c1 - 2.0 * f2 * c1) / (2.0 * (2.0 * f1 + 2.0 * s))
    e = 1e-4
    y0 = [1.0 + c1 * e + c2 * e * e, c1 + 2.0 * c2 * e]

    def rhs(r, y):
        f, fp = 1.0 - 2.0 / r, 2.0 / r**2
        return [y[1], (v(r) * y[0] - (fp + 2.0 * s) * y[1]) / f]

    sol = solve_ivp(rhs, (2.0 + e, r_match), np.array(y0, dtype=complex), method="DOP853", rtol=1e-13, atol=1e-15)
    u, du = sol.y[0, -1], sol.y[1, -1]
    x = r_match + 2.0 * np.log(r_match / 2.0 - 1.0)
    f = 1.0 - 2.0 / r_match
    phase = np.exp(s * x)
    return phase * u, phase * (s * u + f * du)


def _outgoing_at_infinity(omega, r):
    """psi = exp(+i omega x) sum b_n r^-n (asymptotic series).  Returns psi and dpsi/dx at r."""
    b = [1.0 + 0j]
    prev = 0.0
    for k in range(60):
        nxt = ((k * (k + 1) - LL) * b[k] + (8.0 - 2.0 * k * k) * prev) / (2j * omega * (k + 1))
        if k > 3 and abs(nxt) * r ** -(k + 1) > abs(b[k]) * r**-k:
            break
        prev = b[k]
        b.append(nxt)
    n = np.arange(len(b))
    b = np.array(b)
    g = np.sum(b * r ** (-n.astype(float)))
    dg = np.sum(-n * b * r ** (-n.astype(float) - 1.0))
    x = r + 2.0 * np.log(r / 2.0 - 1.0)
    f = 1.0 - 2.0 / r
    phase = np.exp(1j * omega * x)
    return phase * g, phase * (1j * omega * g + f * dg)


def amplitudes(omega, r_match=60.0):
    """P and Q: incoming amplitude at infinity of the ingoing / outgoing horizon solutions."""
    up, dup = _outgoing_at_infinity(omega, r_match)
    out = []
    for sign in (-1, +1):
        psi, dpsi = _horizon_solution(omega, sign, r_match)
        out.append((psi * dup - dpsi * up) / (2j * omega))
    return out[0], out[1]


def qnm(guess=0.3737 - 0.0890j):
    w0, w1 = guess, guess * (1 + 1e-4)
    p0, p1 = amplitudes(w0)[0], amplitudes(w1)[0]
    for _ in range(40):
        w2 = w1 - p1 * (w1 - w0) / (p1 - p0)
        w0, p0, w1, p1 = w1, p1, w2, amplitudes(w2)[0]
        if abs(w1 - w0) < 1e-13:
            break
    return w1


def response_coefficient():
    w0 = qnm()
    h = 1e-5
    dp = (amplitudes(w0 + h)[0] - amplitudes(w0 - h)[0]) / (2 * h)
    return w0, -amplitudes(w0)[1] / dp


if __name__ == "__main__":
    w0, d = response_coefficient()
    print(f"M omega_220 = {w0.real:.8f} {w0.imag:+.8f} i   (Rev 14.7: 0.37367168 - 0.08896232 i)")
    print(f"D           = {d.real:+.8f} {d.imag:+.8f} i   |D| = {abs(d):.8f}, arg = {np.degrees(np.angle(d)):+.4f} deg")
    print("Rev 14.7    = +0.09284284 +0.00344946 i   |D| = 0.09290690, arg = +2.1278 deg")
    for rm in (40.0, 60.0, 90.0):
        p, q = amplitudes(w0, rm)
        print(f"  matching radius {rm:5.1f}:  |P(w0)| = {abs(p):.2e},  Q(w0) = {q.real:+.8f} {q.imag:+.8f} i")
