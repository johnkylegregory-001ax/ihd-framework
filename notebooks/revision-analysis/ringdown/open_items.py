"""Open items N3, N6 and N4 of the Revision 16 draft: the quarter, the critical frequency, the film count.

N3  The quarter.  On a sheet at proper height h above a horizon:
        temperature     T = hbar kappa / (2 pi k alpha)          (2 pi)
        surface pressure p = kappa / (8 pi G alpha)              (8 pi, Einstein's equations at a sheet)
        Euler relation   p = T s   (surface energy density zero)  =>  s / k = 1 / (4 G hbar)
N6  A wave of horizon-frame frequency k has local wavelength 2 pi kappa h / k at height h.
    It reaches the top of the corpus's band, sqrt(2 pi) E_P, at the floor when k / kappa = sqrt(2 pi).
N4  films = ceil(log2(k T_sky / (hbar omega_c))),  omega_c = sqrt(2 pi) kappa.

Units G = c = M = 1 unless stated.

Run with:  uv run python open_items.py
"""

import json
import logging
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
logging.disable(logging.CRITICAL)
import qnm                                                   # noqa: E402

from film_depth import L_LOG, floor_bit, stack_from_floor, surface_gravity, bit_depth   # noqa: E402

HERE = Path(__file__).parent
ROOT_2PI = np.sqrt(2 * np.pi)


def horizon_quantities(a):
    rp = 1 + np.sqrt(1 - a * a)
    return rp, np.sqrt(1 - a * a) / (2 * rp), a / (2 * rp)          # r_+, kappa, Omega_H


def n3(out):
    print("N3  The quarter")
    print("   s / k = p / T in units of 1/(G hbar), at heights h = alpha / kappa (the height cancels):")
    for a in (0.0, 0.68, 0.95):
        _, kappa, _ = horizon_quantities(a)
        vals = []
        for alpha in (1e-3, 1e-20, 2.0 ** -134.31):
            temp = kappa / (2 * np.pi * alpha)                  # hbar = k = 1
            pressure = kappa / (8 * np.pi * alpha)
            vals.append(pressure / temp)
        print(f"   spin {a}: " + ", ".join(f"{v:.12f}" for v in vals))
    rows = []
    for a in (0.0, 0.3, 0.68, 0.95):
        rp, kappa, omega_h = horizon_quantities(a)
        area = 8 * np.pi * rp
        t_s = kappa / (2 * np.pi) * area / 4
        smarr = 2 * t_s + 2 * omega_h * a                        # J = a for M = 1
        rows.append((a, t_s, kappa * area / (8 * np.pi), smarr))
        print(f"   spin {a}: T S = {t_s:.9f}, p A = kappa A / 8 pi = {kappa * area / (8 * np.pi):.9f}; Smarr 2TS + 2 Omega J = {smarr:.9f}")
    print(f"   viscosity per entropy of the floor: (1/16 pi) / (1/4) = {1 / (16 * np.pi) / 0.25:.9f} = 1/(4 pi) = {1 / (4 * np.pi):.9f}")
    out["n3"] = {"s_over_k_G_hbar": 0.25, "smarr_rows": [[float(v) for v in r] for r in rows]}


def mode(l, m, n, a):
    return qnm.modes_cache(s=-2, l=l, m=m, n=n)(a=a)[0]


def n6(out):
    print("\nN6  The critical frequency  omega_c = sqrt(2 pi) kappa = %.6f kappa" % ROOT_2PI)
    spin_nr = 0.68642                                           # SXS:BBH:0389 remnant
    labels = ((2, 2, 0), (2, 2, 1), (3, 3, 0), (4, 4, 0), (2, 1, 0))
    spins = (0.0, 0.3, 0.5, 0.6, spin_nr, 0.75, 0.9, 0.98)
    print("   frequency at infinity over kappa, then horizon-frame frequency over kappa")
    print("   mode    " + "".join(f"{s:>16.4f}" for s in spins))
    table = {}
    for l, m, n in labels:
        row_w, row_k = [], []
        for a in spins:
            _, kappa, omega_h = horizon_quantities(a)
            w = mode(l, m, n, a).real
            row_w.append(w / kappa)
            row_k.append((w - m * omega_h) / kappa)
        table[f"{l}{m}{n}"] = {"omega_over_kappa": row_w, "k_over_kappa": row_k}
        print(f"   {l}{m}{n}     " + "".join(f"{w:8.4f}{k:8.4f}" for w, k in zip(row_w, row_k)))
    out["n6"] = {"spins": list(spins), "table": table}

    f = lambda a: mode(2, 2, 0, a).real / horizon_quantities(a)[1] - ROOT_2PI
    a_c = brentq(f, 0.5, 0.8, xtol=1e-10)
    slope = (f(a_c + 1e-4) - f(a_c - 1e-4)) / 2e-4
    ratio_nr = mode(2, 2, 0, spin_nr).real / horizon_quantities(spin_nr)[1]
    print(f"   220 at infinity: omega/kappa = sqrt(2 pi) at spin {a_c:.5f}; slope {slope:.3f} per unit spin")
    print(f"   remnant of the equal-mass merger, spin {spin_nr}: omega/kappa = {ratio_nr:.5f}; short of sqrt(2 pi) by {100 * (1 - ratio_nr / ROOT_2PI):.3f}%,"
          f" which is {a_c - spin_nr:+.5f} in spin")
    out["n6"].update({"crossing_spin_220": float(a_c), "ratio_at_nr_spin": float(ratio_nr)})
    # horizon-frame ratio: largest value over all spins, each mode
    grid = np.linspace(0.0, 0.995, 200)
    for l, m, n in labels:
        ks = [(mode(l, m, n, a).real - m * horizon_quantities(a)[2]) / horizon_quantities(a)[1] for a in grid]
        i = int(np.argmax(ks))
        above = [a for a, k in zip(grid, ks) if k > ROOT_2PI]
        note = f"above sqrt(2 pi) for spins {min(above):.3f} to {max(above):.3f}" if above else "never reaches sqrt(2 pi)"
        print(f"   {l}{m}{n} in the horizon frame: largest k/kappa = {ks[i]:.4f} at spin {grid[i]:.3f}; {note}")
    # local wavelength over height
    print("   local wavelength / height = 2 pi kappa / k:  " + ", ".join(f"k/kappa = {x:.4f}: {2 * np.pi / x:.4f}" for x in (0.6168, 1.4947, ROOT_2PI)))


def n4(out):
    print("\nN4  The film count")
    print(f"   log2((2 pi)^(3/2)) = {np.log2((2 * np.pi) ** 1.5):.4f} = log2(2 pi) + log2(sqrt(2 pi)) = {np.log2(2 * np.pi):.4f} + {np.log2(ROOT_2PI):.4f}")
    hbar, c, g = 1.054571817e-34, 2.99792458e8, 6.67430e-11
    e_h = np.sqrt(2 * np.pi * hbar * c ** 5 / g)
    e_max = ROOT_2PI * 1.380649e-23 * 1.416784e32
    print(f"   sqrt(h c^5 / G) = {e_h:.6e} J;  sqrt(2 pi) k T_P = {e_max:.6e} J;  ratio {e_h / e_max:.7f}")
    lam_t = 2 * np.pi * hbar * c / (1.380649e-23 * 2.72548)
    l_h = np.sqrt(2 * np.pi * hbar * g / c ** 3)
    print(f"   thermal wavelength h c / k T_gamma = {lam_t * 1e3:.4f} mm; sqrt(h G / c^3) = {l_h:.5e} m; ln of the ratio = {np.log(lam_t / l_h):.6f}; L_log = {L_LOG:.6f}")
    mass, spin, z = 62.7, 0.68, 0.09
    unit_ms = mass * 4.925491e-6 * (1 + z) * 1e3
    rows = []
    for name, width in (("top at sqrt(h c^5/G), as in the corpus", L_LOG), ("top at sqrt(hbar c^5/G)", L_LOG - np.log(ROOT_2PI))):
        span = floor_bit(spin, mass) - (width - np.log(1 + z)) / np.log(2)
        films = int(np.floor(span)) + 1
        n_out = floor_bit(spin, mass) - (films - 1)
        delay = 2 * bit_depth(spin, n_out)
        rows.append((name, films, n_out, delay, delay * unit_ms))
        print(f"   {name:42s}: {films} films, outermost at {n_out:.2f} bits, delay {delay:.2f} GM/c^3 = {delay * unit_ms:.1f} ms")
    print(f"   difference: {rows[0][3] - rows[1][3]:.2f} GM/c^3 = {rows[0][4] - rows[1][4]:.2f} ms; one bit of depth is 2 ln 2 / kappa = {2 * np.log(2) / surface_gravity(spin):.2f}")
    out["n4"] = {"rows": [{"rule": r[0], "films": r[1], "outermost_bit": float(r[2]), "delay": float(r[3]), "delay_ms": float(r[4])} for r in rows]}




def n1(out):
    """Strength of the films: natural normalisations of the adopted law, and a law anchored at the floor."""
    from scipy.optimize import brentq as root
    from echo_model import N, OMEGA, T_AXIS, Remnant
    from film_stack import geometric, stack_reflectivity
    from light_and_sources import comb_average
    from log_space import film_shares

    print("\nN1  The strength y0")
    rem = Remnant(62.7, 0.68, 0.09)
    step = np.log(2.0) / rem.kappa
    frac = rem.n_out - (L_LOG - np.log(1.09)) / np.log(2.0)      # bits by which the outermost film lies below the band's end
    print(f"   remnant: {rem.n_films} films, outermost {frac:.3f} bits below the end of the band")
    share = lambda y0: 1.0 - comb_average(y0, rem.n_films, step)[2] - comb_average(y0, rem.n_films, step)[0]
    half = root(lambda y0: share(y0) - 0.5, 0.05, 3.0)
    cands = (("total strength of the films equals the floor's, sum y = 1", 0.5 / (1 - 0.5 ** rem.n_films)),
             ("unit strength where the sky quantum tops the band", 2.0 ** -frac),
             ("a single film at its largest absorption", 2.0),
             ("the films absorb half of what passes (one bit of two)", half))
    rows = []
    for name, y0 in cands:
        refl, films, floor = comb_average(y0, rem.n_films, step)
        rows.append({"rule": name, "y0": float(y0), "returned": refl, "films": float(films.sum()), "floor": floor})
        print(f"   {name:58s} y0 = {y0:.3f}: returned {100 * refl:5.2f}%, films {100 * films.sum():5.1f}%, floor {100 * floor:5.1f}%")
    out["n1"] = {"candidates": rows}

    # A law anchored at the floor: film j at height 2^j l_P has 4^-j of the floor's cells per unit area.
    n_up = rem.n_films - 1                                        # films above the floor
    cells = [(rem.depth + step * (n_up - j), 4.0 ** -j, 0.0) for j in range(1, n_up + 1)]
    k_mode = rem.mode.real - rem.m_omega_h
    ks = np.linspace(0.02, 1.2, 600)
    rho = stack_reflectivity(ks.astype(complex), cells)
    print(f"   cells law, y_j = 4^-j above the floor: sum y = {sum(c[1] for c in cells):.6f}; outermost film y = {cells[-1][1] if cells[0][0] > cells[-1][0] else cells[0][1]:.2e}")
    print(f"      |reflectivity| over k = 0.02 to 1.2: {np.abs(rho).min():.4f} to {np.abs(rho).max():.4f}; at the 220 mode (k = {k_mode:.4f}): {abs(stack_reflectivity(np.array([k_mode + 0j]), cells)[0]):.4f}")
    r_c = [film_shares(k, cells) for k in 0.3 + np.pi / step * (np.arange(512) + 0.5) / 512]
    refl_c = float(np.mean([abs(r[0]) ** 2 for r in r_c]))
    films_c = float(np.mean([r[1].sum() for r in r_c]))
    print(f"      broadband: returned {100 * refl_c:.2f}%, absorbed in films {100 * films_c:.1f}%, floor {100 * np.mean([r[2] for r in r_c]):.1f}%")
    d_first = rem.depth + step * (n_up - 1)                      # the film just above the floor
    print(f"      depth of the film above the floor {d_first:.2f}, round trip {2 * d_first:.2f} GM/c^3 = {2 * d_first * rem.unit * 1e3:.1f} ms"
          f" (adopted stack: {2 * rem.depth:.2f} = {rem.delay * 1e3:.1f} ms); ratio {d_first / rem.depth:.4f}")

    def echo_of(films, source):
        w = OMEGA[rem.band]
        r = stack_reflectivity((w - rem.m_omega_h).astype(complex), films) * rem.sqrt_g(w) * rem.parity(w)
        tr = np.zeros(N, dtype=complex)
        rt = r * rem.r_bh(w)
        tr[rem.band] = rt / (1.0 - rt)
        return np.fft.ifft(tr * np.fft.fft(source))

    src = rem.source("peak")
    e_c = echo_of(cells, src)
    en_c = float(np.sum(np.abs(e_c) ** 2))
    y_grid = np.array([0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5])
    en = np.array([float(np.sum(np.abs(echo_of(rem.stack(y), src)) ** 2)) for y in y_grid])
    y_eq = float(np.interp(en_c, en, y_grid))
    t_c = T_AXIS[np.argmax(np.abs(e_c))]
    t_a = T_AXIS[np.argmax(np.abs(echo_of(rem.stack(0.2), src)))]
    print(f"      echo of the simulated waveform (source from the peak): peak {np.abs(e_c).max():.4f} of the signal's peak, at {t_c:.1f} GM/c^3"
          f" = {t_c * rem.unit * 1e3:.1f} ms after the strain peak (adopted stack peaks at {t_a * rem.unit * 1e3:.1f} ms)")
    print(f"      same echo energy as the adopted stack at y0 = {y_eq:.3f}")
    out["n1"]["cells_law"] = {"sum_y": float(sum(c[1] for c in cells)), "reflectivity_at_220": float(abs(stack_reflectivity(np.array([k_mode + 0j]), cells)[0])),
                              "returned_broadband": refl_c, "round_trip": float(2 * d_first), "round_trip_ms": float(2 * d_first * rem.unit * 1e3),
                              "echo_peak": float(np.abs(e_c).max()), "echo_peak_ms": float(t_c * rem.unit * 1e3), "equivalent_y0": y_eq}



def n8(out):
    """Spreading across the horizon: how much of a source's position survives, film by film."""
    from scipy.integrate import solve_ivp
    from scipy.special import eval_legendre
    print("\nN8  Spreading across the horizon")
    print("   Static electric multipoles on a non-spinning hole: (r^2 R')' = l(l+1) R / (1 - 2/r); horizon-regular solution g_l")
    rows = []
    for ell in (1, 2, 3, 4):
        lam = ell * (ell + 1)
        d = 1e-6
        c2 = lam / 4.0                                         # g = x + c2 x^2 + ..., x = r - 2
        sol = solve_ivp(lambda r, y: [y[1], (lam * y[0] / (1 - 2 / r) - 2 * r * y[1]) / r**2], (2 + d, 12.0), [d + c2 * d * d, 1 + 2 * c2 * d],
                        method="DOP853", rtol=1e-12, atol=1e-18, dense_output=True)
        dp = lambda x: (eval_legendre(ell, x + 1e-6) - eval_legendre(ell, x - 1e-6)) / 2e-6
        exact = lambda r: (r - 2) * dp(r - 1) / (lam / 2)
        errs = [abs(sol.sol(r)[0] / exact(r) - 1) for r in (2.01, 3.0, 6.0, 12.0)]
        ratio = [sol.sol(2 + x)[0] / x for x in (1e-4, 1e-3, 1e-2)]
        rows.append((ell, max(errs), ratio))
        print(f"   l = {ell}: g_l / (r - 2) at r - 2 = 1e-4, 1e-3, 1e-2: " + ", ".join(f"{v:.5f}" for v in ratio)
              + f"; against (r - 2) P_l'(r - 1) 2/(l(l+1)): largest difference {max(errs):.1e}")
    out["n8"] = {"multipole_rows": [{"l": r[0], "max_rel_err": float(r[1]), "g_over_x": [float(v) for v in r[2]]} for r in rows]}

    # A charge at rest in flat space is a charge falling freely past static (Rindler) observers.
    # On the surface at height h, at their time t, the normal field is q X / (X^2 + rho^2)^(3/2), X = h cosh(kappa t).
    print("   Falling source seen on a film at height h: patch radius h cosh(kappa t); peak falls as 1/cosh^2")
    for kt in (0.0, 1.0, 3.0, 6.0):
        x = np.cosh(kt)
        rho = np.linspace(0, 400 * x, 400001)
        dens = x / (x * x + rho * rho) ** 1.5 / (2 * np.pi)
        half = rho[np.searchsorted(-dens, -dens[0] / 2)]
        total = np.trapezoid(dens * 2 * np.pi * rho, rho)
        print(f"      kappa t = {kt:3.1f}: peak / first peak = {dens[0] * 2 * np.pi:.3e} (1/cosh^2 = {1 / x**2:.3e}); half-width / h = {half:.3f} ({0.7664 * x:.3f}); charge inside 400 widths {total:.4f}")
    mass, spin = 62.7, 0.68
    from film_depth import GM_SUN_OVER_C2, PLANCK_LENGTH
    rp, kappa, _ = horizon_quantities(spin)
    r_h = rp * mass * GM_SUN_OVER_C2
    n_floor = floor_bit(spin, mass)
    i_h = 8 * np.pi * rp * (mass * GM_SUN_OVER_C2) ** 2 / (4 * PLANCK_LENGTH**2)
    eps = 2.0 ** (-2 * n_floor)
    h_star = np.sqrt(PLANCK_LENGTH * r_h)
    print(f"   GW250114 remnant: floor at {n_floor:.2f} bits; (kappa l_P)^2 = {eps:.3e}; I_H = {i_h:.3e} nats; (kappa l_P)^2 I_H = {eps * i_h:.4f}"
          f" (2 pi r_+ kappa^2 = {2 * np.pi * rp * kappa**2:.4f}; pi/4 = {np.pi / 4:.4f} without spin)")
    print(f"   a deposit on the floor seen on film j: patch radius 4^j l_P / 2, contrast 4^-j")
    for j in (1, 13, 27):
        print(f"      film at 2^{j} l_P: radius {4.0**j / 2 * PLANCK_LENGTH:.2e} m = {2.0**j / 2:.3g} of its own cells; contrast {4.0**-j:.2e}")
    print(f"   height at which the patch covers the horizon, sqrt(l_P r_H) = {h_star:.2e} m = 2^{np.log2(h_star / PLANCK_LENGTH):.1f} l_P; outermost film at 2^27 l_P = {2.0**27 * PLANCK_LENGTH:.2e} m")
    one_way = n_floor * np.log(2) / kappa
    print(f"   time for a falling source to reach the floor: n_floor ln 2 / kappa = {one_way:.1f} GM/c^3; ln(I_H) / (2 kappa) = {np.log(i_h) / (2 * kappa):.1f}")
    out["n8"].update({"epsilon": float(eps), "epsilon_times_I_H": float(eps * i_h), "h_star_m": float(h_star), "one_way": float(one_way)})


def n2(out):
    """The wave entering the horizon: is the echo fixed by the settled mode, or by how the wave turns on?"""
    from echo_model import T_AXIS, Remnant, _switch
    print("\nN2  The wave entering the horizon after a merger")
    rem = Remnant(62.7, 0.68, 0.09)
    wq = rem.mode
    tau = -1 / wq.imag
    tone = np.exp(-1j * wq * np.clip(T_AXIS, 0, None))
    mode = lambda start, rise=6.0: _switch(start, rise) * np.where(T_AXIS >= 0, tone, 0.0)
    y0 = 0.1
    two_d = 2 * rem.depth
    print(f"   mode 220: omega = {wq.real:.5f} - {-wq.imag:.5f} i, damping rate {-wq.imag:.4f}; stack memory rate kappa/2 = {rem.kappa / 2:.4f}; echo delay {two_d:.2f}")

    # 1. If the echo were fixed by the settled mode, echoes of the same mode switched on at 0, 10, 20 would obey e_0 = 2 e_10 - e_20.
    e = {s: rem.echo(y0, mode(s)) for s in (0.0, 10.0, 20.0)}
    late = (T_AXIS > two_d + 60) & (T_AXIS < two_d + 280)
    resid = e[0.0][late] - (2 * e[10.0][late] - e[20.0][late])
    frac = np.linalg.norm(resid) / np.linalg.norm(e[0.0][late])
    print(f"   same mode switched on at 0, 10, 20: |e_0 - (2 e_10 - e_20)| / |e_0|, 60 to 280 after the echo begins: {frac:.3f}  (0 if the settled mode fixed the echo)")

    # 2. The same settled mode reached by different rises: all four sources are identical after t = 60.
    span = (T_AXIS > two_d) & (T_AXIS < two_d + 500)
    rows = []
    for rise in (6.0, 12.0, 24.0, 48.0):
        src = mode(60.0 - rise, rise)
        ech = rem.echo(y0, src)
        rows.append((rise, float(np.abs(ech[span]).max()), float(np.sum(np.abs(ech[span]) ** 2)), float(np.sum(np.abs(src) ** 2))))
    print("   same settled mode, different rise: rise, echo peak, echo energy, source energy (energies relative to the fastest rise)")
    for r in rows:
        print(f"      {r[0]:5.1f}   {r[1]:.3e}   {r[2] / rows[0][2]:.3f}   {r[3] / rows[0][3]:.3f}")

    # 3. The simulated waveform with the three starts used in the searches, and the single-mode stand-in.
    sims = {s: rem.echo(y0, rem.source(s)) for s in ("formation", "peak", "late")}
    ref = float(np.sqrt(np.sum(np.abs(sims["peak"][span]) ** 2)))
    print("   simulated waveform: echo amplitude (root of energy) relative to the source from the peak")
    for s, v in sims.items():
        print(f"      from {s:9s}: {np.sqrt(np.sum(np.abs(v[span]) ** 2)) / ref:.3f}")
    out["n2"] = {"second_difference": float(frac), "rise_rows": [{"rise": r[0], "echo_peak": r[1], "echo_energy_rel": r[2] / rows[0][2],
                                                                     "source_energy_rel": r[3] / rows[0][3]} for r in rows],
                 "nr_amplitude_rel": {s: float(np.sqrt(np.sum(np.abs(v[span]) ** 2)) / ref) for s, v in sims.items()}}


def n12(out):
    """Parity factor and common phase with spin: what can be checked now, and how far either can move an echo."""
    import kerr_kernel
    import kerr_response as kr
    from kerr_greybody import starobinsky_sq
    print("\nN12  The parity factor and the common phase, with spin")
    # 1. The modulus of the Teukolsky-Starobinsky constant, through energy conservation, at every cached spin.
    print("   energy check  g |R_bh|^2 = 1 - greybody  (g contains |C|^2), over the template band:")
    worst_all = 0.0
    for spin in (0.64, 0.66, 0.68, 0.70, 0.72):
        k = kerr_kernel.load(spin)
        r = np.array(k["r_bh"]["re"]) + 1j * np.array(k["r_bh"]["im"])
        gb, sg = np.array(k["greybody"]), np.array(k["sqrt_g"])
        par = np.array(k["parity"]["re"]) + 1j * np.array(k["parity"]["im"])
        keep = (1 - gb) > 1e-3
        worst = np.abs(sg[keep] ** 2 * np.abs(r[keep]) ** 2 / (1 - gb[keep]) - 1).max()
        worst_all = max(worst_all, worst)
        print(f"      spin {spin}: largest departure {worst:.1e}; | |parity factor| - 1 | at most {np.abs(np.abs(par) - 1).max():.1e}")
    # 2. Three ways of splitting |C|^2 that all reduce to 24 and 12 omega without spin.
    out["n12"] = {"energy_check": float(worst_all), "rows": []}
    print("   splits of |C|^2 at the real part of the 220 frequency (phase of -(X - iY)/(X + iY), and its slope in GM/c^3):")
    for spin in (0.0, 0.3, 0.68, 0.9):
        w_ref, sep_ref, _ = kr._MODE(a=spin)
        w0 = w_ref.real

        def parts(w):
            sep = kr.separation(spin, w, sep_ref)
            lam = (sep + spin * spin * w * w - 2.0 * spin * kr.M_AZ * w).real
            csq = starobinsky_sq(spin, w, lam).real
            al2 = spin * spin - spin * kr.M_AZ / w
            big_k = lam * (lam + 2) - 12 * al2 * w * w
            kap2 = np.sqrt(36 - 2 * lam * (al2 * (5 * lam + 6) - 12 * spin * spin) + 6 * al2 * lam * (lam + 2))
            d_ts = np.sqrt(csq - 144 * w * w)
            c_in, c_out, _ = kr.sn_horizon_constants(spin, w, lam)
            return csq, d_ts, big_k, kap2, np.angle(c_in / c_out)

        csq, d_ts, big_k, kap2, _ = parts(w0)
        phase = lambda x, y: np.degrees(np.pi - 2 * np.arctan2(y, x))
        h = 1e-4
        up, dn = parts(w0 + h), parts(w0 - h)
        slope = lambda f: (f(up) - f(dn)) / (2 * h)
        s_ts = slope(lambda q: np.pi - 2 * np.arctan2(12 * (w0 + (h if q is up else -h)), q[1]))
        s_cd = slope(lambda q: np.pi - 2 * np.arctan2(2 * (w0 + (h if q is up else -h)) * q[3], q[2]))
        s_sn = (np.unwrap([dn[4], up[4]])[1] - np.unwrap([dn[4], up[4]])[0]) / (2 * h)
        print(f"      spin {spin}: |C|^2 = {csq:.4f}; K^2 + 4 w^2 kappa2^2 = {big_k**2 + 4 * w0 * w0 * kap2**2:.4f}")
        print(f"         metric split (D = {d_ts:.3f}, 12 w = {12 * w0:.3f}): {phase(d_ts, 12 * w0):7.2f} deg, slope {s_ts:+.2f}")
        print(f"         transformation split (K = {big_k:.3f}, 2 w kappa2 = {2 * w0 * kap2:.3f}): {phase(big_k, 2 * w0 * kap2):7.2f} deg, slope {s_cd:+.2f}")
        print(f"         phase of the Sasaki-Nakamura horizon constants c_in / c_out: slope {s_sn:+.2f}")
        out["n12"]["rows"].append({"spin": spin, "C_sq": float(csq), "D": float(d_ts), "K": float(big_k), "kappa2": float(kap2),
                                   "phase_metric_deg": float(phase(d_ts, 12 * w0)), "phase_transformation_deg": float(phase(big_k, 2 * w0 * kap2)),
                                   "slope_metric": float(s_ts), "slope_transformation": float(s_cd), "slope_sn_constants": float(s_sn)})
    unit_ms = 62.7 * 1.09 * 4.925491e-3
    print(f"   one GM/c^3 is {unit_ms:.3f} ms for GW250114; the second search scanned +/- 9.4 ms = +/- {9.4 / unit_ms:.1f} GM/c^3")


if __name__ == "__main__":
    import sys
    sections = {"n3": n3, "n6": n6, "n4": n4, "n1": n1, "n8": n8, "n2": n2, "n12": n12}
    path = HERE / "open_items.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for name in (sys.argv[1:] or list(sections)):
        sections[name](out)
    path.write_text(json.dumps(out, indent=1))
