"""T-B1 response sector: spectral-mismatch transfer and the expansion-rate response kernel K_H.

Equations (Revision 10.1 sections 9-13, with the running scale of Revision 14.11):

    Phi'' + B Phi' + Q Phi = 0,            ' = d/dN,  N = ln a
    B = 3 - chi_star + chi_M
    Q = 2 E_star / (hbar H M_Z) = 4 sqrt(alpha_I + E^2) / (E M_Z)
    chi_star = d ln E_star / dN = -eps_H E^2 / (alpha_I + E^2)
    R_H = alpha_I / (4 E^2) diag(1, eta_M / Q),      K_H = U^T R_H U,      delta ln H = C^T K_H C

with U(N) = [[T1, T2], [T1', T2']] and U(0) = I.  Closures (nested S in A in N):

    S  stationary       M_Z = M_Z0                                   chi_M = 0                    eta_M = 0
    A  adiabatic        M_Z = M_Z0 E^beta                            chi_M = -beta eps_H          eta_M = beta
    N  nonequilibrium   ln M_Z = ln M_Z0 + beta ln E + delta_M(N)    chi_M = -beta eps_H + delta_M'   eta_M = beta

Primordial regularity, Phi'(N_i) = 0, fixes the unit coefficient direction v, leaving one
amplitude:  C = A v,  delta ln H(z) = A^2 k(z),  k = v^T K_H v.
"""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

L_LOG = 73.94740646

# Illustrative closure settings of Revision 10.1 section 13 ("stress-test settings only")
M_Z0, BETA = 0.8, 0.15
PULSE_AMP, PULSE_Z, PULSE_SIGMA = 0.08, 0.8, 0.25


def f_i(delta):
    return 1.0 - (np.arctanh(delta) + delta) / L_LOG


@dataclass
class Background:
    """IHD P-B0 background on a grid in N = ln a (N[0] earliest, N[-1] = 0)."""
    n: np.ndarray
    e: np.ndarray            # H / H0
    eps_h: np.ndarray        # -d ln H / dN
    alpha: float

    @property
    def z(self):
        return np.exp(-self.n) - 1.0


def ihd_background(omega_m, omega_r=9.0e-5, z_max=3.0, points=3001):
    """Implicit IHD expansion law with the present-day normalisation alpha_I F_I(Delta_0) = 1 - Om - Or."""
    n = np.linspace(-np.log1p(z_max), 0.0, points)
    omega_i = 1.0 - omega_m - omega_r
    alpha = omega_i
    for _ in range(80):
        alpha = omega_i / f_i(np.sqrt(alpha / (1.0 + alpha)))
    base = omega_m * np.exp(-3.0 * n) + omega_r * np.exp(-4.0 * n)
    e2 = base + omega_i
    for _ in range(80):
        e2 = base + alpha * f_i(np.sqrt(alpha / (alpha + e2)))
    lne = CubicSpline(n, 0.5 * np.log(e2))
    return Background(n, np.sqrt(e2), -lne(n, 1), float(alpha))


def pulse(n):
    """Intrinsic redistribution pulse delta_M(N) and its derivative, normalised so delta_M(0) = 0."""
    nc = -np.log1p(PULSE_Z)
    g = lambda x: PULSE_AMP * np.exp(-0.5 * ((x - nc) / PULSE_SIGMA) ** 2)
    return g(n) - g(0.0), -g(n) * (n - nc) / PULSE_SIGMA**2


@dataclass
class Transfer:
    closure: str
    bg: Background
    u: np.ndarray            # (points, 2, 2) transfer matrices
    k_h: np.ndarray          # (points, 2, 2) response kernels
    q: np.ndarray
    b: np.ndarray
    m_z: np.ndarray
    eta_m: float
    wronskian_residual: float

    def regular_direction(self, z_i=None):
        """Unit v with Phi'(N_i) = 0:  C2 / C1 = -T1'(N_i) / T2'(N_i).  Default N_i is the grid edge."""
        i = 0 if z_i is None else int(np.argmin(np.abs(self.bg.z - z_i)))
        v = np.array([self.u[i, 1, 1], -self.u[i, 1, 0]])
        v /= np.linalg.norm(v)
        return v if v[0] > 0 else -v

    def k_regular(self, z_i=None):
        """k(z) = v^T K_H(z) v for the regular direction, and v itself."""
        v = self.regular_direction(z_i)
        return np.einsum("i,nij,j->n", v, self.k_h, v), v

    def phi_initial(self, z_i=None):
        """b_i . v: mismatch amplitude at N_i per unit A (for the linear-domain check)."""
        i = 0 if z_i is None else int(np.argmin(np.abs(self.bg.z - z_i)))
        return float(self.u[i, 0] @ self.regular_direction(z_i))


def transfer(bg, closure, m_z0=M_Z0, beta=BETA):
    n, e, eps = bg.n, bg.e, bg.eps_h
    if closure == "S":
        ln_mz, chi_m, eta = np.full_like(n, np.log(m_z0)), np.zeros_like(n), 0.0
    elif closure == "A":
        ln_mz, chi_m, eta = np.log(m_z0) + beta * np.log(e), -beta * eps, beta
    elif closure == "N":
        d, dd = pulse(n)
        ln_mz, chi_m, eta = np.log(m_z0) + beta * np.log(e) + d, -beta * eps + dd, beta
    else:
        raise ValueError(closure)
    m_z = np.exp(ln_mz)
    chi_star = -eps * e**2 / (bg.alpha + e**2)
    b = 3.0 - chi_star + chi_m
    q = 4.0 * np.sqrt(bg.alpha + e**2) / (e * m_z)
    b_s, q_s = CubicSpline(n, b), CubicSpline(n, q)

    def rhs(x, y):
        return [y[2], y[3], -q_s(x) * y[0] - b_s(x) * y[2], -q_s(x) * y[1] - b_s(x) * y[3]]

    sol = solve_ivp(rhs, (0.0, n[0]), [1.0, 0.0, 0.0, 1.0], t_eval=n[::-1], method="DOP853",
                    rtol=5e-13, atol=5e-15, max_step=0.01)
    t1, t2, dt1, dt2 = (sol.y[i][::-1] for i in range(4))
    u = np.empty((len(n), 2, 2))
    u[:, 0, 0], u[:, 0, 1], u[:, 1, 0], u[:, 1, 1] = t1, t2, dt1, dt2

    pref = bg.alpha / (4.0 * e**2)
    r = np.zeros((len(n), 2, 2))
    r[:, 0, 0], r[:, 1, 1] = pref, pref * eta / q
    k_h = np.einsum("nji,njk,nkl->nil", u, r, u)

    # Abel: W(N) = W(0) e^{-3N} [E_star(N)/E_star(0)] [M_Z(0)/M_Z(N)]
    w = t1 * dt2 - dt1 * t2
    e_star = np.sqrt(bg.alpha + e**2)
    w_abel = np.exp(-3.0 * n) * (e_star / e_star[-1]) * (m_z[-1] / m_z)
    return Transfer(closure, bg, u, k_h, q, b, m_z, eta, float(np.max(np.abs(w / w_abel - 1.0))))


# -- coherent mode beyond the linear domain ----------------------------------------------
def closure_coefficients(bg, closure, m_z0=M_Z0, beta=BETA):
    """B(N), Q(N) and eta_M for a closure on a background."""
    n, e, eps = bg.n, bg.e, bg.eps_h
    if closure == "S":
        ln_mz, chi_m, eta = np.full_like(n, np.log(m_z0)), np.zeros_like(n), 0.0
    elif closure == "A":
        ln_mz, chi_m, eta = np.log(m_z0) + beta * np.log(e), -beta * eps, beta
    elif closure == "N":
        d, dd = pulse(n)
        ln_mz, chi_m, eta = np.log(m_z0) + beta * np.log(e) + d, -beta * eps + dd, beta
    else:
        raise ValueError(closure)
    b = 3.0 + eps * e**2 / (bg.alpha + e**2) + chi_m
    q = 4.0 * np.sqrt(bg.alpha + e**2) / (e * np.exp(ln_mz))
    return b, q, eta


def coherent_energy(bg, closure, phi_i):
    """Mismatch energy density in units of today's critical density, on bg.n.

    Solves the full equation of Revision 10.1 eq. 110,  Phi'' + B Phi' + Q sinh(Phi) = 0,
    from rest at the earliest grid point, Phi(N_i) = phi_i, Phi'(N_i) = 0, and returns the
    gravitational source of eq. 144:  rho / rho_c0 = alpha_I [cosh(Phi) - 1 + eta_M Phi'^2 / (2 Q)].
    For small phi_i this equals 2 E^2 A^2 k(z) with A = phi_i / (b_i . v).
    """
    b, q, eta = closure_coefficients(bg, closure)
    b_s, q_s = CubicSpline(bg.n, b), CubicSpline(bg.n, q)
    sol = solve_ivp(lambda x, y: [y[1], -b_s(x) * y[1] - q_s(x) * np.sinh(y[0])], (bg.n[0], 0.0),
                    [phi_i, 0.0], t_eval=bg.n, method="DOP853", rtol=1e-11, atol=1e-14, max_step=0.02)
    phi, p = sol.y
    return bg.alpha * (np.cosh(phi) - 1.0 + eta * p**2 / (2.0 * q)), phi
