"""JWL_04A pass 2 -- the excitation spectral density and its saddle structure.

THE CHAIN
    (k_h,k_p) -> W_J(q,u;T) -> Omega_J(u;T) -> P_J(u;T) -> S_acc(u;T)
              -> Phi_J(u;T) -> saddles

WEIGHTING CONVENTION -- stated explicitly, because it is the one place this can
silently go wrong.

The measure is  mu_J = theta(k_h) [1 - theta(k_p)] rho_t(k_h) rho_t(k_p).

theta_h (1 - theta_p) is NOT a Boltzmann factor. For the TBA filling,

    theta_h (1 - theta_p) / [theta_p (1 - theta_h)] = e^{+u},

i.e. it is an equilibrium AVAILABILITY product (a particle to move, a vacancy to
move into), not the canonical weight of the excitation energy. Applying e^{-u}
on top of it is therefore not double counting; it supplies the thermal weight
that mu_J does not contain. Both conventions are built here and reported
side by side:

    Omega_occ(u)  availability-weighted spectral density   (mu_J as above)
    Omega_dos(u)  dressed state density only, no occupation factors

Omega_dos is CUTOFF-DEPENDENT: at large |k|, rho_t -> 1/2pi and |grad DeltaE|
grows only like |k|, so the level-set integral diverges logarithmically in the
rapidity cutoff Lambda, with a u-independent leading coefficient. Because that
divergence is ADDITIVE in Omega and P_J normalises multiplicatively, the shape
of P_J built from Omega_dos does not converge as Lambda grows. Omega_dos is
therefore reported with its Lambda explicit and a convergence panel, and
Omega_occ is the primary object.

EXACT REDUCTION.  The delta over k_p is resolved analytically rather than
sampled. eps(k) is even and strictly increasing in |k|, so for u > 0 and any
k_h the equation eps(k_p) = eps(k_h) + u T has exactly two roots +-k_p*, both
with |k_p*| > 0, hence no Jacobian singularity:

    Omega(u) = 2 T INT dk_h  theta(k_h) rho_t(k_h)
                            [1 - theta(k_p*)] rho_t(k_p*) / |eps'(k_p*)|

This is a smooth one-dimensional quadrature, which is what makes
d ln Omega / du reliable enough to solve the saddle equation on.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from dressed_accessibility import build_yang_yang_state, solve_dressed_spectrum
from lieb_liniger import UniformThermodynamics



class NaturalCubicSpline:
    """Natural cubic spline on a strictly increasing knot vector.

    In-project because the environment has no scipy and this file must not add a
    dependency the rest of src/ does not have. Needed rather than np.interp
    because the spline is evaluated at eps(k_h) + uT, a quadratically distributed
    set of points on a quadratically spaced table: the piecewise-LINEAR error
    then oscillates with k_h and survives the Riemann sum as visible jitter in
    d ln Omega/du. A C2 interpolant removes it.
    """

    def __init__(self, x, y):
        x = np.asarray(x, float); y = np.asarray(y, float)
        n = x.size
        h = np.diff(x)
        alpha = np.zeros(n)
        alpha[1:-1] = 3.0 * ((y[2:] - y[1:-1]) / h[1:] - (y[1:-1] - y[:-2]) / h[:-1])
        l = np.ones(n); mu = np.zeros(n); z = np.zeros(n)
        for i in range(1, n - 1):
            l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1]
            mu[i] = h[i] / l[i]
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]
        c = np.zeros(n); b = np.zeros(n - 1); d = np.zeros(n - 1)
        for i in range(n - 2, -1, -1):
            c[i] = z[i] - mu[i] * c[i + 1]
            b[i] = (y[i + 1] - y[i]) / h[i] - h[i] * (c[i + 1] + 2.0 * c[i]) / 3.0
            d[i] = (c[i + 1] - c[i]) / (3.0 * h[i])
        self.x, self.y, self.b, self.c, self.d = x, y, b, c[:-1], d

    def __call__(self, xq):
        xq = np.asarray(xq, float)
        i = np.clip(np.searchsorted(self.x, xq) - 1, 0, self.x.size - 2)
        dx = xq - self.x[i]
        return self.y[i] + dx * (self.b[i] + dx * (self.c[i] + dx * self.d[i]))


@dataclass
class SpectralDensity:
    T_nK: float
    T_reduced: float
    mu: float
    n_1d: float
    u: np.ndarray
    omega_occ: np.ndarray          # availability-weighted, theta_h (1-theta_p)
    omega_dos: np.ndarray          # DOS only, at cutoff lambda_cut
    lambda_cut: float
    omega_rev: np.ndarray | None = None   # REVERSE process, theta_p (1-theta_h)
    q_grid: np.ndarray | None = None
    W_qu: np.ndarray | None = None  # the joint (q,u) projection
    meta: dict = field(default_factory=dict)


def _branch(k: np.ndarray, eps: np.ndarray):
    """Positive-k branch of eps, with its inverse and derivative."""
    pos = k >= 0
    kk, ee = k[pos], eps[pos]
    order = np.argsort(ee)
    return kk, ee, kk[order], ee[order]


def spectral_density(T_nK: float, n_1d: float, u_grid: np.ndarray,
                     lambda_cut: float = 12.0, k_points: int = 12001,
                     q_bins: int | None = None,
                     c_prime: float = 0.0, xi_cut: float = 60.0,
                     momentum_points: int = 2001) -> SpectralDensity:
    """c_prime adds the Hermitian coupling |M|^2 = exp[c'(eps_h+eps_p-2mu)/2k_BT].

    It FACTORISES -- exp(c' xi_h/2) on the hole leg, exp(c' xi_p/2) on the
    particle leg -- so it enters as two multiplicative factors and costs nothing
    in structure. c_prime = 0.0 reproduces the unweighted result bit for bit.

    xi_cut bounds the band in xi = (eps-mu)/k_BT. It is REQUIRED once c' > 0:
    the coupling grows as exp(c' xi/2) while (1-theta) -> 1, so the weighted
    integral has no convergent tail and a cutoff is part of the definition, not
    a numerical convenience. 60 matches the +-60 window of
    scripts/jwl04b_matrix_element_bound.py. Its value is recorded in meta and
    its effect is a validation gate; at c' = 0 it is inert.

    omega_rev is the REVERSE process, theta_p (1-theta_h), computed by the same
    quadrature with the occupied/empty roles swapped. It is what makes the KMS
    check omega_rev/omega_occ = e^{-u} a test the code can fail, rather than an
    identity of how omega was defined.
    """
    st = build_yang_yang_state(T_nK, n_1d, momentum_points=momentum_points)
    sp = solve_dressed_spectrum(st, None)
    T = st.T_reduced

    k = np.linspace(-lambda_cut, lambda_cut, 4001)
    eps = np.interp(k, st.k, st.epsilon)
    theta = np.interp(k, st.k, st.theta)
    rho_t = np.interp(k, st.k, st.rho_t)
    p_dr = np.interp(k, st.k, sp.p_dr)

    # High-resolution positive branch for the inversion k(e). Coarse tables here
    # were the source of high-frequency jitter in d ln Omega/du at small u: the
    # piecewise-linear inverse quantises k_p*, and 1/|eps'(k_p*)| amplifies it.
    # ---- energy-space form: no inversion k(e) inside the u loop --------------
    # Writing the delta over k_p in energy and folding the Jacobian back into dk_h
    # leaves ONE interpolation, of a smooth function, instead of a numerical
    # inversion whose piecewise-linear staircase beat against the k_h grid and
    # put visible jitter into d ln Omega/du:
    #
    #   Omega(u) = T INT dk_h  2 theta(k_h) rho_t(k_h) * B(eps(k_h) + u T)
    #   B(e)     = 2 [1 - theta] rho_t / |eps'|      (both +-k branches)
    #
    # B diverges as (e - e_min)^{-1/2} at the band bottom, so the smooth part
    # Bt = B * sqrt(e - e_min) is what gets interpolated and the square root is
    # restored analytically. For u > 0 the shifted argument never reaches e_min.
    # The B table must reach eps(lambda_cut) + u_max*T, otherwise the hard
    # "target inside the table" mask flips k_h points out one at a time as u
    # grows and puts a staircase into Omega -- which is what the residual
    # oscillation in d ln Omega/du was. Extend the table instead of masking.
    u_max = float(np.max(u_grid))
    # eps is used ON THE SOLVER'S OWN GRID. Re-interpolating it onto a finer
    # mesh first makes it piecewise linear, so np.gradient of it is a STAIRCASE;
    # B ~ 1/|eps'| then inherits that staircase and puts a reproducible ~1e-3
    # ripple into Omega -- reproducible under k-grid refinement, which is how it
    # was distinguished from quadrature noise. Beyond the solved grid the dressed
    # energy is free-particle to a few 1e-3, so the table is extended
    # analytically rather than extrapolated.
    k_solved = st.k[st.k >= 0]
    e_solved = st.epsilon[st.k >= 0]
    lam_b = math.sqrt(lambda_cut ** 2 + u_max * T) + 2.0
    if lam_b > k_solved[-1]:
        step = k_solved[1] - k_solved[0]
        tail = np.arange(k_solved[-1] + step, lam_b + step, step)
        offset = e_solved[-1] - (k_solved[-1] ** 2 - st.mu)
        kk = np.concatenate([k_solved, tail])
        ee = np.concatenate([e_solved, tail ** 2 - st.mu + offset])
    else:
        kk, ee = k_solved, e_solved
    dedk = np.gradient(ee, kk)
    th_pos = np.interp(kk, st.k, st.theta, right=0.0)
    rho_pos = np.interp(kk, st.k, st.rho_t, right=1.0 / (2.0 * math.pi))
    e_min = float(ee[0])
    # |M|^2 factorises over the two legs; xi = (eps - mu)/T measured from the
    # chemical potential, which is the convention of the matrix-element scripts
    # and the only one that does not overflow (the raw band reaches eps/T ~ 670).
    # The coupling is applied AFTER interpolation, never inside it. Splining
    # B * exp(c' xi/2) spans e^{60} of dynamic range and its relative error then
    # differs between the forward and reverse channels, which showed up as a KMS
    # residual growing with c' (4e-2 at c' = 2) -- a spline artifact, not physics.
    # The leg factor is analytic in e_p, so it is evaluated exactly in the loop.
    with np.errstate(divide="ignore", invalid="ignore"):
        B_of_k = 2.0 * (1.0 - th_pos) * rho_pos / np.abs(dedk)
        D_of_k = 2.0 * rho_pos / np.abs(dedk)
        R_of_k = 2.0 * th_pos * rho_pos / np.abs(dedk)             # reverse leg
    root = np.sqrt(np.maximum(ee - e_min, 0.0))
    Bt = B_of_k * root
    Dt = D_of_k * root
    Rt = R_of_k * root
    Bt[0] = Bt[1]; Dt[0] = Dt[1]; Rt[0] = Rt[1]

    Bt_spline = NaturalCubicSpline(ee, Bt)
    Dt_spline = NaturalCubicSpline(ee, Dt)
    Rt_spline = NaturalCubicSpline(ee, Rt)

    kh = np.linspace(-lambda_cut, lambda_cut, k_points)
    e_h = np.interp(kh, st.k, st.epsilon)
    th_h = np.interp(kh, st.k, st.theta)
    rho_h = np.interp(kh, st.k, st.rho_t)
    dkh = kh[1] - kh[0]

    xi_h = (e_h - st.mu) / T
    leg_h = np.where(np.abs(xi_h) <= xi_cut,
                     np.exp(np.clip(0.5 * c_prime * xi_h, -700.0, 700.0)), 0.0)
    omega_occ = np.empty_like(u_grid)
    omega_dos = np.empty_like(u_grid)
    omega_rev = np.empty_like(u_grid)
    for i, uu in enumerate(u_grid):
        e_p = e_h + uu * T
        shift = np.sqrt(np.maximum(e_p - e_min, 1e-300))
        xi_p = (e_p - st.mu) / T
        leg_p = np.where(np.abs(xi_p) <= xi_cut,
                         np.exp(np.clip(0.5 * c_prime * xi_p, -700.0, 700.0)), 0.0)
        Bv = Bt_spline(e_p) / shift * leg_p
        Dv = Dt_spline(e_p) / shift * leg_p
        Rv = Rt_spline(e_p) / shift * leg_p
        omega_occ[i] = T * np.sum(2.0 * th_h * rho_h * leg_h * Bv) * dkh
        omega_dos[i] = T * np.sum(2.0 * rho_h * leg_h * Dv) * dkh
        # reverse: the LOWER state is empty and the UPPER one occupied
        omega_rev[i] = T * np.sum(2.0 * (1.0 - th_h) * rho_h * leg_h * Rv) * dkh

    out = SpectralDensity(
        T_nK=float(T_nK), T_reduced=float(T), mu=float(st.mu), n_1d=float(n_1d),
        u=np.asarray(u_grid, float), omega_occ=omega_occ, omega_dos=omega_dos,
        omega_rev=omega_rev, lambda_cut=float(lambda_cut),
        meta={"epsilon_min": float(st.epsilon.min()),
              "no_fermi_point": bool(st.epsilon.min() > 0),
              "k_points": int(k_points), "c_prime": float(c_prime),
              "xi_cut": float(xi_cut),
              "momentum_points": int(momentum_points)})

    if q_bins:
        rng = np.random.default_rng(11)
        N = 2_000_000
        a = rng.uniform(-lambda_cut, lambda_cut, N)
        b = rng.uniform(-lambda_cut, lambda_cut, N)
        e_a, e_b = np.interp(a, k, eps), np.interp(b, k, eps)
        uu = (e_b - e_a) / T
        ok = uu > 0
        w = (np.interp(a, k, theta) * (1 - np.interp(b, k, theta))
             * np.interp(a, k, rho_t) * np.interp(b, k, rho_t))[ok]
        q = (np.interp(b, k, p_dr) - np.interp(a, k, p_dr))[ok]
        H, qe, ue = np.histogram2d(q, uu[ok], bins=(q_bins, len(u_grid) // 2),
                                   range=((-10, 10), (0, float(u_grid.max()))), weights=w)
        out.q_grid, out.W_qu = qe, H
    return out


# ---------------------------------------------------------------- the chain
def canonical_weights(u: np.ndarray, omega: np.ndarray):
    """P_J(u) = Omega e^{-u} / INT Omega e^{-u} du."""
    w = omega * np.exp(-u)
    z = np.trapezoid(w, u)
    return (w / z if z > 0 else np.zeros_like(w)), float(z)


def log_omega_derivative(u: np.ndarray, omega: np.ndarray, smooth: int = 0):
    """d ln Omega/du and d2 ln Omega/du2, on the (possibly non-uniform) u grid.

    Smoothing defaults OFF. Omega comes from an exact 1-D quadrature, not a
    sample, so it is already smooth; a box filter here only manufactured an edge
    artefact near the low-u end of the grid. np.gradient handles the log-spaced
    grid correctly when the coordinate array is passed.
    """
    y = np.log(np.where(omega > 0, omega, np.nan))
    good = np.isfinite(y)
    y = np.interp(u, u[good], y[good])
    if smooth > 2:
        kern = np.ones(smooth) / smooth
        y = np.convolve(np.pad(y, smooth, mode="edge"), kern, mode="same")[smooth:-smooth]
    d1 = np.gradient(y, u)
    d2 = np.gradient(d1, u)
    return y, d1, d2


def omega_is_monotone_decreasing(omega: np.ndarray, tol: float = 1e-12) -> bool:
    """Omega_J falls with u for a structural reason, not a numerical one.

    Raising u sends the particle leg to higher energy, where rho_t/|eps'| falls
    (|eps'| grows like k) and (1 - theta_p) has already saturated at 1. The
    integrand therefore decreases with u at every hole rapidity, so the integral
    does too. Hence d ln Omega/du < 0 < 1 for all u, and Phi_J' = 1 - d ln Omega/du
    is bounded BELOW BY 1: the action has no stationary point anywhere, and this
    is a statement about the model, not about the grid.
    """
    return bool(np.all(np.diff(omega) <= tol))


def find_saddles(u: np.ndarray, d_ln_omega: np.ndarray, d2_ln_omega: np.ndarray,
                 log_omega: np.ndarray, u_min: float = 0.05):
    """Every crossing of d ln Omega/du = 1, i.e. every stationary point of Phi_J."""
    f = d_ln_omega - 1.0
    valid = u >= u_min
    idx = np.where(np.diff(np.sign(f[valid])) != 0)[0]
    base = np.where(valid)[0][0]
    out = []
    for j in idx:
        i = base + j
        w = f[i] / (f[i] - f[i + 1])
        us = float(u[i] + w * (u[i + 1] - u[i]))
        phi = float(us - np.interp(us, u, log_omega))
        curv = float(-np.interp(us, u, d2_ln_omega))       # Phi'' = -d2 ln Omega
        out.append({"u_s": us, "Phi": phi, "Phi_2nd": curv,
                    "stability": "minimum" if curv > 0 else "maximum"})
    return out


def accessible_fractions(u: np.ndarray, omega: np.ndarray, P: np.ndarray):
    """f_acc geometric (Omega only) and f_{u<1} statistical (P_J)."""
    m = u <= 1.0
    v_acc = float(np.trapezoid(omega[m], u[m]))
    v_tot = float(np.trapezoid(omega, u))
    return {
        "V_acc": v_acc, "V_tot": v_tot,
        "f_acc_geometric": v_acc / v_tot if v_tot > 0 else float("nan"),
        "f_u_below_1": float(np.trapezoid(P[m], u[m])),
    }


def level_set_geometry(T_nK: float, n_1d: float, lambda_cut: float = 6.0,
                       n: int = 1400):
    """Geometry of the Delta E = kB T level set inside |k| <= lambda_cut.

    G_min = min |grad_(k_h,k_p) Delta E| on the set, with
    grad Delta E = (-eps'(k_h), eps'(k_p)).
    """
    st = build_yang_yang_state(T_nK, n_1d, momentum_points=2001)
    T = st.T_reduced
    g = np.linspace(-lambda_cut, lambda_cut, n)
    eps = np.interp(g, st.k, st.epsilon)
    d1 = np.gradient(eps, g)

    F = (eps[None, :] - eps[:, None]) / T - 1.0        # zero on the level set
    grad = np.sqrt(d1[:, None] ** 2 + d1[None, :] ** 2) / T

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cs = plt.figure().gca().contour(g, g, F.T, levels=[0.0])
    segs = [p for c in cs.allsegs for p in c]
    plt.close("all")
    if not segs:
        return {"T_nK": T_nK, "length": 0.0, "G_min": float("nan"),
                "curvature_rms": float("nan"), "segments": 0}

    length, gmins, curv = 0.0, [], []
    for s in segs:
        if len(s) < 5:
            continue
        d = np.diff(s, axis=0)
        length += float(np.sum(np.hypot(d[:, 0], d[:, 1])))
        gv = np.hypot(np.interp(s[:, 0], g, d1), np.interp(s[:, 1], g, d1)) / T
        gmins.append(float(gv.min()))
        x, y = s[:, 0], s[:, 1]
        xp, yp = np.gradient(x), np.gradient(y)
        xpp, ypp = np.gradient(xp), np.gradient(yp)
        kappa = np.abs(xp * ypp - yp * xpp) / np.power(xp ** 2 + yp ** 2, 1.5)
        curv.append(float(np.sqrt(np.nanmean(kappa[np.isfinite(kappa)] ** 2))))
    return {"T_nK": float(T_nK), "length": length,
            "G_min": float(min(gmins)) if gmins else float("nan"),
            "curvature_rms": float(np.mean(curv)) if curv else float("nan"),
            "segments": len(segs)}


# =====================================================================
# Pass 3 -- the Omega = 1 anchor, the three separated objects, and the
# Gaussian saddle closure test.
# =====================================================================

SHELL_WIDTH = 1.0
"""Delta u defining the reference count.

Omega_J as built is a DENSITY in u (states per unit u), so 'Omega = 1' is not
scale-free until a shell width is fixed. The multiplicity in a shell of width
Delta u is N = Omega * Delta u, so the reference is Omega_ref = 1/Delta u.
Delta u = 1 -- one k_B T wide shell -- makes Omega_J dimensionless and gives
'Omega_J = 1' the meaning 'one accessible state per k_B T of excitation'.

The choice is a pure additive shift of S_acc = ln Omega_J and therefore does NOT
touch d ln Omega/du. The saddle condition is invariant under it; only the zero
of the entropy moves. That is what makes the anchor safe to freeze.
"""


def normalise_to_reference(omega: np.ndarray, shell_width: float = SHELL_WIDTH):
    """Omega_J -> dimensionless multiplicity per shell. S_acc = ln of this."""
    return np.asarray(omega, float) * shell_width


def single_particle_dos(T_nK: float, n_1d: float, lambda_cut: float = 12.0):
    """g(e) = 2 rho_t / |eps'| on the positive branch -- the 1D van Hove form.

    Returned so the sign of d ln Omega/du can be traced to its origin rather
    than asserted: in one dimension g(e) FALLS with energy.
    """
    st = build_yang_yang_state(T_nK, n_1d, momentum_points=2001)
    k = st.k[st.k >= 0]
    e = st.epsilon[st.k >= 0]
    dedk = np.gradient(e, k)
    rho = st.rho_t[st.k >= 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        g = 2.0 * rho / np.abs(dedk)
    return e, g, st


def local_exponent(u: np.ndarray, omega: np.ndarray):
    """alpha(u) = d ln Omega / d ln u.  Returns the RUNNING exponent, an array.

    CORRECTED 6 Sep 2026. The previous docstring read:

        "For a power law Omega ~ u^alpha, d lnOmega/du = alpha/u, so the saddle
         condition d lnOmega/du = 1 has the solution u_* = alpha. A saddle
         therefore exists if and only if alpha > 0 somewhere."

    Both sentences hold only for CONSTANT alpha. Here alpha runs -- that is the
    headline of JWL_04A section A -- and then:

      * u_* = alpha is false. The saddle condition d lnOmega/du = 1 combined
        with alpha(u) = u d lnOmega/du gives alpha(u_*) = u_*, a FIXED-POINT
        condition on the running alpha, not a value to read off.
      * "alpha > 0 somewhere" is NOT sufficient for a saddle. Verified
        counterexample on the frozen data: 840 nK, n = 2, exclusion on,
        max_u alpha = +0.121 while max_u d lnOmega/du = 0.172, which never
        reaches 1. There is no saddle in that sector.

    CONSEQUENCE FOR D_eff. Evaluated AT the saddle, alpha(u_*) = u_*, hence

        D_eff(u_*) = 2[1 + alpha(u_*)] = 2(1 + u_*)   IDENTICALLY.

    So "D_eff > 2 at the saddle" reduces to "u_* > 0" and carries no information
    beyond the saddle location itself. Verified to 1e-8 on three closed-form
    Omega with running exponents, and to 0.4% (grid-limited) on the 840 nK n = 3
    sector: D_eff(u_*) = 2.977 against 2(1+u_*) = 2.990.

    Do NOT feed nanmax(alpha) into D_eff. That reports 2(1 + max_u alpha), an
    upper envelope over the whole grid, which on the 840 nK n = 3 sector reads
    3.284 against the true 2.977, and on exp(2 sqrt(u)) reads 14.65 against 4.00.
    Use saddle_exponent() below.
    """
    ln_o = np.log(np.where(omega > 0, omega, np.nan))
    return np.gradient(ln_o, np.log(u))


def saddle_exponent(u: np.ndarray, omega: np.ndarray, u_min: float = 0.05,
                    min_points: int = 20, edge_trim: int = 3):
    """The one correct reduction: find u_*, then evaluate alpha and D_eff THERE.

    Returns a dict. `has_saddle` False means d lnOmega/du never reaches 1 on the
    supported window -- report that, do not fall back to an envelope.
    `support_points` is how many grid points carry Omega > 0; below min_points
    no exponent is extracted and `enough_support` is False, so a thin or empty
    sector is reported as such instead of silently becoming NaN.

    EDGE TRIM. np.gradient uses a one-sided difference at each end of an array,
    and at the edge of the supported window Omega falls off a cliff, so those
    points do not carry a local exponent. Left in, they produced a spurious
    alpha = -3e-10 at the last retained point of the 840 nK n=1 sector, which
    printed as D_eff = 2.0000 while the interior maximum was alpha = -0.157
    (D_eff = 1.685). edge_trim points are dropped from each end before any
    exponent, derivative or saddle statistic is taken.
    """
    om = np.asarray(omega, float)
    good = om > 0
    out = {"support_points": int(good.sum()),
           "enough_support": bool(good.sum() >= min_points),
           "has_saddle": False, "u_star": None, "alpha_at_saddle": None,
           "D_eff_at_saddle": None, "identity_2_1_plus_u_star": None,
           "identity_abs_error": None, "max_dlnOmega_du": None,
           "alpha_max_envelope": None, "u_support_range": None,
           "edge_trim": int(edge_trim)}
    if not out["enough_support"]:
        return out
    uu, oo = u[good], om[good]
    if edge_trim > 0 and uu.size > 2 * edge_trim + min_points:
        uu, oo = uu[edge_trim:-edge_trim], oo[edge_trim:-edge_trim]
    out["u_support_range"] = [float(uu.min()), float(uu.max())]
    out["edge_trim"] = int(edge_trim)
    alpha = local_exponent(uu, oo)
    out["alpha_max_envelope"] = float(np.nanmax(alpha))
    ly, d1, d2 = log_omega_derivative(uu, oo)
    out["max_dlnOmega_du"] = float(np.nanmax(d1))
    s = find_saddles(uu, d1, d2, ly, u_min=u_min)
    if not s:
        return out
    us = float(s[0]["u_s"])
    a_at = float(np.interp(us, uu, alpha))
    out.update({"has_saddle": True, "u_star": us, "alpha_at_saddle": a_at,
                "D_eff_at_saddle": 2.0 * (1.0 + a_at),
                "identity_2_1_plus_u_star": 2.0 * (1.0 + us),
                "identity_abs_error": abs(2.0 * (1.0 + a_at) - 2.0 * (1.0 + us))})
    return out


def multi_pair_omega(u: np.ndarray, omega1: np.ndarray, n_pairs: int):
    """n-fold convolution of the single-pair spectral density, on a uniform grid.

    Omega_n(u) = (Omega_1 * ... * Omega_1)(u), n factors. This is the leading
    approximation to the n-particle-hole density of states: it counts the ways
    to partition u among n independent pairs and ignores indistinguishability
    and mutual exclusion between them, so it OVERestimates the multiplicity.
    That bias is the useful direction here -- if even the overestimate fails to
    produce a saddle, the exact count cannot.
    """
    du = u[1] - u[0]
    out = np.array(omega1, float)
    for _ in range(n_pairs - 1):
        out = np.convolve(out, omega1)[:u.size] * du
    return out


def direct_partition(u: np.ndarray, omega: np.ndarray):
    """Z_J = INT du Omega(u) e^{-u}, by quadrature."""
    return float(np.trapezoid(omega * np.exp(-u), u))


def gaussian_partition(u: np.ndarray, omega: np.ndarray, u_star: float):
    """Z_J^Gauss = e^{-Phi(u_*)} sqrt(2 pi / Phi''(u_*)), valid only at a saddle."""
    ln_o = np.log(np.where(omega > 0, omega, np.nan))
    d1 = np.gradient(ln_o, u)
    d2 = np.gradient(d1, u)
    phi = u_star - float(np.interp(u_star, u, ln_o))
    phi2 = -float(np.interp(u_star, u, d2))
    if not np.isfinite(phi2) or phi2 <= 0:
        return None, phi, phi2
    return float(np.exp(-phi) * math.sqrt(2.0 * math.pi / phi2)), phi, phi2


def gaussian_closure_selftest(alpha: float = 4.0, points: int = 20001,
                              u_max: float = 60.0):
    """Validate the Gaussian machinery on a case that DOES have a saddle.

    Omega(u) = u^alpha has d ln Omega/du = alpha/u = 1 at u_* = alpha, and
    Z = INT u^alpha e^{-u} du = Gamma(alpha+1) exactly. This proves the
    Gaussian code is correct, so a null result on the physical Omega is a
    statement about the physics and not about this implementation.
    """
    u = np.linspace(1e-6, u_max, points)
    omega = u ** alpha
    z_direct = direct_partition(u, omega)
    z_gauss, phi, phi2 = gaussian_partition(u, omega, alpha)
    z_exact = math.gamma(alpha + 1.0)
    return {
        "alpha": alpha, "u_star_expected": alpha,
        "Z_exact_gamma": z_exact, "Z_direct": z_direct, "Z_gauss": z_gauss,
        "R_G": (z_gauss / z_direct) if z_gauss else None,
        "direct_vs_exact_rel": abs(z_direct - z_exact) / z_exact,
        "Phi_at_saddle": phi, "Phi_2nd_at_saddle": phi2,
        "note": ("Stirling gives Z_gauss/Z_exact -> 1 as alpha grows; at alpha=4 "
                 "the Gaussian is expected a few percent low, which is the known "
                 "accuracy of the saddle approximation, not an error."),
    }
