"""JWL_04A pass 4 -- indistinguishability and exclusion in the n-pair count.

THREE LEVELS, in the order the corrections bite.

1. Raw ordered convolution        Omega_1^{*n}
2. Indistinguishability           Omega_1^{*n} / (n!)^2   (and /n! as a comparison)
3. Exclusion                      per-bin Haldane weight W_g(N_j, m), of which the
                                  exact fermionic count of n DISTINCT occupied and
                                  n DISTINCT empty orbitals is the g = 1 case

Level 2 is a u-independent divisor, so it CANNOT move the saddle at fixed n:
d/du ln[(n!)^{-2} Omega] = d/du ln Omega. It reweights the n sectors against one
another, and that is where it decides things.

Level 3 does move it. The key structural fact is that the total excitation
energy separates,

    Delta E_total = SUM_i eps(p_i) - SUM_i eps(h_i),

so the constrained count FACTORISES into two independent choose-n problems:

    Omega_n(U) = SUM_E  A_n(E) B_n(E + U)

with A_n(E) the weighted number of ways to pick n distinct OCCUPIED rapidity
states of total energy E, and B_n the same for EMPTY states. Each is the
standard fermionic generating function

    PROD_j ( SUM_m  C(N_j, m) x^m z^{m e_j} )

over energy bins j holding N_j orbitals.

GENERALISED EXCLUSION ENTERS HERE, AND ONLY HERE. Replace C(N_j,m) by Haldane's
weight at exclusion parameter g,

    W_g(N, m) = Gamma[N + (m-1)(1-g) + 1] / ( m! Gamma[N - g(m-1)] )

    g = 1 -> Gamma(N+1)/(m! Gamma(N-m+1))   = C(N, m)        Fermi   (verified exact)
    g = 0 -> Gamma(N+m)  /(m! Gamma(N))     = C(N+m-1, m)    Bose    (verified exact)

This is the ONLY admissible place for g. A factor X_g(n) multiplying an
already-counted Omega_n(u) is DYNAMICALLY INERT: it has no u-dependence, so

    d ln[X_g(n) Omega_n] / d ln u  =  d ln Omega_n / d ln u

identically, and the saddle and D_eff are unchanged. Haldane's global count
W_g(G,N) is such a factor -- W_g(G,N)/W_1(G,N) depends on (G,N) only -- so
feeding it in downstream would do nothing. Applied per energy bin and then
convolved, as here, g reshapes Omega_n(u) rather than rescaling it.

BASELINE NAMING, corrected. The `exclusion=False` branch uses N_j^m/m!, which is
the MAXWELL-BOLTZMANN limit, NOT the g = 0 Bose endpoint. It is the large-N_j
limit of C(N_j+m-1, m) and undercounts by up to 55% in sparsely populated bins
(N=3, m=3: 4.50 against 10.00). It is retained as an explicitly labelled MB
reference; `g=0.0` is the true Bose endpoint.

A HARD CAP falls out of this and is worth stating separately: the holes must come
from occupied states, so n <= (number of occupied rapidity states) ~ N_1D. For
the Wei conditions N_1D is 14-30, so n = 40 is not a physical sector at all.
"""

from __future__ import annotations

import math
import numpy as np

from dressed_accessibility import build_yang_yang_state


def orbital_spectrum(T_nK: float, n_1d: float, n_bins: int = 260,
                     e_span_over_T: float = 26.0, lambda_cut: float = 12.0):
    """Bin the single-particle band into orbitals, split occupied vs empty.

    THE COUNT IS DONE IN k, NOT IN e. The 1D DOS g(e) = 2 rho_t/|eps'| diverges
    as (e-e_min)^{-1/2} at the band bottom, so histogramming it into energy bins
    produces a spiky, resolution-dependent orbital inventory -- which is what
    reshaped the first DP and made its Omega_1 disagree with the continuum by a
    factor swinging 155-793. The number of orbitals between two energies is an
    integral in k with no singularity at all:

        N_j = 2 L_eff INT_{k(e_j)}^{k(e_{j+1})} rho_t(k) [theta or 1-theta] dk

    so only the BIN EDGES need the inversion k(e), n_bins of them, once.

    L_eff = N_1D / n(0) from the LDA central density is the only place a system
    size enters; it is what turns a density into a count.
    """
    st = build_yang_yang_state(T_nK, n_1d, momentum_points=2001)
    T = st.T_reduced
    k = st.k[st.k >= 0]
    e = st.epsilon[st.k >= 0]
    rho = st.rho_t[st.k >= 0]
    theta = st.theta[st.k >= 0]

    density = float(np.trapezoid(st.rho_t * st.theta, st.k))
    l_eff = n_1d / density if density > 0 else float("nan")

    e_rel = e - e[0]
    de = e_span_over_T * T / n_bins
    edges_e = np.arange(n_bins + 1) * de
    edges_k = np.interp(edges_e, e_rel, k)          # inversion, bin edges only

    cum_occ = np.concatenate(([0.0], np.cumsum(
        0.5 * (rho[1:] * theta[1:] + rho[:-1] * theta[:-1]) * np.diff(k))))
    cum_emp = np.concatenate(([0.0], np.cumsum(
        0.5 * (rho[1:] * (1 - theta[1:]) + rho[:-1] * (1 - theta[:-1])) * np.diff(k))))
    c_occ = np.interp(edges_k, k, cum_occ)
    c_emp = np.interp(edges_k, k, cum_emp)

    occ = 2.0 * l_eff * np.diff(c_occ)              # factor 2 for +-k
    emp = 2.0 * l_eff * np.diff(c_emp)

    return {
        "T_reduced": T, "T_nK": float(T_nK), "n_1d": float(n_1d),
        "L_eff": float(l_eff), "central_density": density,
        "de": float(de), "centres": 0.5 * (edges_e[1:] + edges_e[:-1]),
        "edges_e": edges_e, "n_bins": int(n_bins),
        "orbitals_occupied": occ, "orbitals_empty": emp,
        "n_occupied_total": float(occ.sum()), "n_empty_total": float(emp.sum()),
        "max_pairs_allowed": int(math.floor(occ.sum())),
    }


def omega1_discrete(spec: dict, u_grid: np.ndarray) -> np.ndarray:
    """One-pair Omega from the binned inventory, for the continuum unit test.

    The energy shift is interpolated rather than rounded to a whole bin: rounding
    made adjacent u values share a shift and put a staircase into the ratio.
    """
    occ, emp = spec["orbitals_occupied"], spec["orbitals_empty"]
    de, T, nb = spec["de"], spec["T_reduced"], spec["n_bins"]
    idx = np.arange(nb)
    out = np.empty_like(u_grid)
    for i, uu in enumerate(u_grid):
        shift = uu * T / de
        lo = np.floor(shift).astype(int)
        w = shift - lo
        j1, j2 = idx + lo, idx + lo + 1
        e1 = np.where(j1 < nb, emp[np.clip(j1, 0, nb - 1)], 0.0)
        e2 = np.where(j2 < nb, emp[np.clip(j2, 0, nb - 1)], 0.0)
        out[i] = float(np.sum(occ * ((1 - w) * e1 + w * e2))) / de
    return out


def _bin_weight(N: float, m: int, g: float) -> float:
    """Haldane per-bin weight W_g(N, m); g=1 -> C(N,m), g=0 -> C(N+m-1,m)."""
    if m == 0:
        return 1.0
    a = N + (m - 1) * (1.0 - g)
    b = N - g * (m - 1)
    if b <= 0.0 or a + 1.0 <= 0.0:
        return 0.0
    return math.exp(math.lgamma(a + 1.0) - math.lgamma(m + 1.0) - math.lgamma(b))


def _m_cap_legacy_floor(N: float, g: float, n_max: int) -> int:
    """LEGACY cap, m <= floor(N) at g=1. Retained only to reproduce frozen 4A.

    THIS CAP IS WRONG FOR FRACTIONAL BIN OCCUPANCIES and is not the default.

    The orbital counts here are real numbers -- occ_j = 2 L_eff INT rho_t theta dk
    -- and with 1040 bins over ~14-30 occupied orbitals the typical bin holds
    occ_j ~ 0.01. floor(0.01) = 0, so the whole bin is dropped, including its
    m = 1 term, whose weight C(N,1) = N is perfectly well defined for N < 1.

    The damage is not marginal. A_1(E) summed over E must equal the total
    occupied inventory exactly -- it is a plain sum of occ_j -- and under this
    cap it does not:

        T = 260 nK   A_1 = 2.117 of 13.673   15.5% kept   A_3 = 0 (sector empty)
        T = 840 nK   A_1 = 4.432 of 18.928   23.4% kept   A_3 low by 185x
        T = 3911 nK  A_1 = 11.315 of 30.052  37.7% kept   A_3 low by 24x

    The all-NaN 260 nK exclusion row in JWL_04A_exclusion_n2.json is this cap,
    not a physical absence of states. 260 nK is the only temperature the source
    certifies as deep Tonks-Girardeau, so the frozen exclusion result rested on
    two temperatures that the cap had also silently decimated.
    """
    if g <= 0.0:
        return n_max
    return min(n_max, max(0, int(math.floor(1.0 + (N - 1.0) / g))))


def _m_cap_for(N: float, g: float, n_max: int) -> int:
    """Default cap: largest m with N - g(m-1) > 0, the domain of W_g itself.

    m = 1 is always admissible (weight N), so no bin is discarded for being
    fractionally occupied, and the sum rule SUM_E A_1(E) = SUM_j occ_j holds
    exactly. At g = 1 this admits m up to ceil(N); at g = 0 it is unbounded.
    """
    if g <= 0.0:
        return n_max
    return min(n_max, max(0, int(math.ceil(1.0 + N / g)) - 1))


def _choose_n_spectrum(orbitals: np.ndarray, n_max: int, n_energy: int,
                       exclusion: bool = True, *, g: float | None = None,
                       statistics: str | None = None,
                       legacy_floor_cap: bool = False) -> np.ndarray:
    """A_n(E): weighted ways to pick n items from binned orbitals with total E.

    g may be a scalar or a per-bin array g_j = g(eps_j); see the note in the body.

    g=1.0            -> C(N_j, m) per bin, distinct states, Pauli-correct
    g=0.0            -> C(N_j+m-1, m) per bin, the true BOSE endpoint
    0 < g < 1        -> Haldane fractional exclusion, energy-locally applied
    statistics="mb"  -> N_j^m/m!, the MAXWELL-BOLTZMANN reference (not g=0)

    Legacy positional `exclusion` is honoured for the STATISTICS choice:
    True -> g=1.0, False -> "mb". It does NOT restore the legacy floor(N) bin
    cap, which was wrong for fractional occupancies -- pass legacy_floor_cap=True
    for that, and only to reproduce the pre-correction 4A outputs.

    Returns an array of shape (n_max+1, n_energy).
    """
    if statistics is None and g is None:
        statistics = "fermi" if exclusion else "mb"
    if statistics == "mb":
        g = None
    elif g is None:
        g = {"fermi": 1.0, "bose": 0.0}[statistics]
    use_mb = statistics == "mb"

    # g may be a SCALAR or a PER-BIN ARRAY g_j = g(eps_j). The array form is what
    # IHD requires once D_I is a field the geometry supplies: g_I = 1 - e^{-D_I(eps)}
    # varies across the spectrum but is NOT a functional of the occupations, which is
    # the case the H-theorem covers unconditionally (spec rev6 5g.3, route (c)).
    if not use_mb:
        g_arr = np.broadcast_to(np.asarray(g, dtype=float), (len(orbitals),))
        if np.any(g_arr < 0.0) or np.any(g_arr > 1.0):
            raise ValueError("per-bin g must lie in [0, 1]")
    else:
        g_arr = None

    A = np.zeros((n_max + 1, n_energy))
    A[0, 0] = 1.0
    for j, N in enumerate(orbitals):
        if N <= 0 or j >= n_energy:
            continue
        gj = None if use_mb else float(g_arr[j])
        cap_fn = _m_cap_legacy_floor if legacy_floor_cap else _m_cap_for
        m_cap = min(n_max,
                    n_max if use_mb else cap_fn(float(N), gj, n_max),
                    (n_energy - 1) // max(j, 1) if j > 0 else n_max)
        if m_cap < 1:
            continue
        coeff = np.zeros(m_cap + 1)
        coeff[0] = 1.0
        for m in range(1, m_cap + 1):
            coeff[m] = (N ** m / math.factorial(m) if use_mb
                        else _bin_weight(float(N), m, gj))
        new = np.zeros_like(A)
        for m in range(m_cap + 1):
            if coeff[m] == 0.0:
                continue
            shift = m * j
            if shift >= n_energy:
                break
            src = A[: n_max + 1 - m, : n_energy - shift]
            new[m:, shift:] += coeff[m] * src
        A = new
    return A

def constrained_omega(spec: dict, n_max: int = 12, u_grid: np.ndarray | None = None,
                      exclusion: bool = True, *, g_h: float | None = None,
                      g_p: float | None = None, statistics: str | None = None):
    """Omega_n(u) = SUM_E A_n(E) B_n(E + uT), on the binned energy grid.

    g_h and g_p are the hole-sector and particle-sector exclusion parameters.
    They are the ONLY two exclusion parameters this construction can carry, and
    that is a result, not a restriction -- see IDENTIFIABILITY below.

    IDENTIFIABILITY. A 2x2 mutual-exclusion matrix under the particle-hole
    constraint N_h = N_p = n gives

        Delta d_h = -(g_hh + g_hp) Delta n,   Delta d_p = -(g_ph + g_pp) Delta n

    so only the ROW SUMS ever appear. Four postulated parameters, two measurable
    combinations: g_h = g_hh + g_hp and g_p = g_ph + g_pp. The off-diagonals are
    not separable from the diagonals by any observable in this sector.

    Consequence for the Anghel-Wu dispute: any mutual-exclusion matrix here is
    observationally equivalent to diag(g_h, g_p), so the p-h constraint delivers
    the diagonal limit for free. The A/B factorisation enforces it structurally
    -- the two DPs never couple -- which is what makes gate J0 checkable rather
    than merely asserted. Do not "generalise" this by coupling A and B.

    NOTE the occupied/empty split is disjoint by construction: occ_j + emp_j =
    N_j exactly, so A drawing from occ_j and B from emp_j never overdraws a
    bin's capacity. The split is a mean-field one (fractional occupancies, not
    a sampled configuration) and is declared as such, not repaired here.
    """
    de, T = spec["de"], spec["T_reduced"]
    n_energy = spec["centres"].size
    A = _choose_n_spectrum(spec["orbitals_occupied"], n_max, n_energy, exclusion,
                           g=g_h, statistics=statistics)
    B = _choose_n_spectrum(spec["orbitals_empty"], n_max, n_energy, exclusion,
                           g=g_p, statistics=statistics)
    if u_grid is None:
        u_grid = np.linspace(0.05, 12.0, 240)

    out = np.zeros((n_max + 1, u_grid.size))
    for n in range(1, n_max + 1):
        for i, uu in enumerate(u_grid):
            # LINEAR INTERPOLATION, not int(round()). Rounding makes adjacent u
            # share a shift, which puts a staircase into Omega -- and alpha(u) =
            # d lnOmega/d ln u is a DERIVATIVE of it, so the staircase is fatal
            # exactly for the quantity D_eff depends on. omega1_discrete was
            # already fixed this way; this function was not.
            sh = uu * T / de
            lo = int(np.floor(sh))
            w = sh - lo
            if lo + 1 >= n_energy:
                continue
            out[n, i] = float(np.sum(
                A[n, : n_energy - lo - 1] * ((1 - w) * B[n, lo:n_energy - 1]
                                             + w * B[n, lo + 1:n_energy])))
    return u_grid, out


def sector_partition(u_grid: np.ndarray, omega_n: np.ndarray, factorial_power: int):
    """Z_n = INT du Omega_n(u) e^{-u} / (n!)^p, and the saddle of each sector.

    CORRECTED 6 Sep 2026. The previous version returned "alpha": nanmax(alpha)
    alongside a u_star taken from the correct d lnOmega/du = 1 crossing. Those are
    different quantities: a consumer forming D_eff = 2(1+alpha) from that field got
    2(1 + max_u alpha), an ENVELOPE over the whole grid, not the exponent at the
    saddle. At the saddle alpha(u_*) = u_* identically, so D_eff(u_*) = 2(1+u_*).

    Fields are now named for what they are:
      alpha_at_saddle / D_eff_at_saddle  -- None when no saddle exists
      alpha_max_envelope                 -- upper envelope, NEVER a D_eff
      has_saddle, max_dlnOmega_du        -- saddle existence, decided on d1 >= 1
    """
    from spectral_saddle import saddle_exponent
    rows = []
    for n in range(1, omega_n.shape[0]):
        om = omega_n[n]
        norm = math.factorial(n) ** factorial_power
        if not np.any(om > 0):
            rows.append({"n": n, "Z": 0.0, "has_saddle": False, "u_star": None,
                         "alpha_at_saddle": None, "D_eff_at_saddle": None,
                         "alpha_max_envelope": None, "max_dlnOmega_du": None})
            continue
        z = float(np.trapezoid(om * np.exp(-u_grid), u_grid)) / norm
        r = saddle_exponent(u_grid, om, u_min=float(u_grid[0]))
        rows.append({"n": n, "Z": z, "has_saddle": r["has_saddle"],
                     "u_star": r["u_star"], "alpha_at_saddle": r["alpha_at_saddle"],
                     "D_eff_at_saddle": r["D_eff_at_saddle"],
                     "alpha_max_envelope": r["alpha_max_envelope"],
                     "max_dlnOmega_du": r["max_dlnOmega_du"]})
    return rows
