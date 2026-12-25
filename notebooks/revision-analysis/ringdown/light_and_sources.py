"""Light on the films, where two bits go, and the films as a source.

Author's decisions (2026-10-10): films sit at heights 2^j Planck lengths above a floor that absorbs
everything; each floor cell holds 1/4 nat; the films are held at the hole's temperature; the films
act on light as they do on gravitational waves; and the interior past the horizon edge is an
accessibility denial gate.

Light.  A thin sheet of surface conductance sigma, met head-on, has continuous E and a jump in H of
sigma E, so with y = sigma x 377 ohm it transmits 2/(2+y), reflects -y/(2+y) and absorbs
4y/(2+y)^2: the same rule as an even-parity film.  A sheet with nothing behind it and y = 1 (377
ohm, the membrane value of the horizon) absorbs everything.  Near the horizon infalling light is
radial for observers at rest, so head-on incidence is the case that matters.  Light has omega far
above kappa, so the comb is averaged over.

The ledger of the horizon.  M = 2 T_H S + 2 Omega_H J (Smarr 1973), with 2 T_H S / M = sqrt(1 - a^2).

Run with:  uv run python light_and_sources.py
"""

import json
from pathlib import Path

import numpy as np

import kerr_response as kr
from encoder import pulse_amplitudes
from film_depth import (GM_SUN_OVER_C2, GM_SUN_OVER_C3, L_LOG, PLANCK_LENGTH, bit_depth, floor_bit, stack_from_floor,
                        surface_gravity)
from film_stack import geometric
from log_space import film_shares, source_emission

HERE = Path(__file__).parent
HBAR, C, KB, EV, M_SUN = 1.054571817e-34, 2.99792458e8, 1.380649e-23, 1.602176634e-19, 1.98841e30
E_PLANCK_EV = 1.220890e28
T_CMB = 2.7255
MASS, SPIN, REDSHIFT = 62.7, 0.68, 0.09


def comb_average(y0, n_films, step, n=1024):
    """Fractions of a broadband wave reflected, absorbed film by film (outermost first) and reaching the floor."""
    ks = 0.3 + np.pi / step * (np.arange(n) + 0.5) / n          # one period of the comb
    stack = geometric(0.0, step, n_films, y0, 0.5)
    res = [film_shares(k, stack) for k in ks]
    return (float(np.mean([abs(r[0]) ** 2 for r in res])), np.mean([r[1] for r in res], axis=0), float(np.mean([r[2] for r in res])))


def bits(mass_solar, a):
    """Horizon entropy in bits."""
    rp = kr.horizon(a)[0]
    return 8 * np.pi * rp * (mass_solar * GM_SUN_OVER_C2) ** 2 / (4 * PLANCK_LENGTH**2) / np.log(2)


if __name__ == "__main__":
    out = {}
    kappa = surface_gravity(SPIN)
    length, time = MASS * GM_SUN_OVER_C2, MASS * GM_SUN_OVER_C3
    step = np.log(2) / kappa
    n_out, n_films, span = stack_from_floor(SPIN, MASS, REDSHIFT)
    t_h = HBAR * kappa / time / (2 * np.pi * KB)

    print("1. Light on the stack (broadband, averaged over the comb): where the energy goes")
    print("   y0     reflected   y0^2/3     absorbed in the films   reaches the floor   first film alone   second / first")
    out["light"] = {}
    for y0 in (0.1, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0):
        refl, films, floor = comb_average(y0, n_films, step)
        out["light"][str(y0)] = {"reflected": refl, "films": float(films.sum()), "floor": floor, "per_film": films[:8].tolist()}
        print(f"   {y0:<5}  {refl:.4f}      {y0**2 / 3:.4f}     {films.sum():.4f}                  {floor:.4f}              {films[0]:.4f}             {films[1] / films[0]:.3f}")
    refl7, films7, floor7 = comb_average(0.7, n_films, step)
    print("   y0 = 0.7, share deposited in films 1 to 8: " + " ".join(f"{100 * f:.1f}%" for f in films7[:8])
          + f"; films 9 to {n_films} together {100 * films7[8:].sum():.2f}%")

    print("\n2. Two bits")
    e_photon = 2.0                                                           # eV
    lam = 2 * np.pi * HBAR * C / (e_photon * EV)
    nats = e_photon * EV / (KB * t_h)
    n_top = np.log2(np.sqrt(2 * np.pi) * E_PLANCK_EV / e_photon)
    n_top_sky = np.log2(np.sqrt(2 * np.pi) * E_PLANCK_EV / (KB * T_CMB * (1 + REDSHIFT) / EV))
    h_out = 2.0**-n_out / kappa * length
    print(f"   one photon of {e_photon} eV ({lam * 1e9:.0f} nm), y0 = 0.7: comes back with probability {refl7:.3f}, ends in a film {films7.sum():.3f}"
          f" (the outermost {films7[0]:.3f}), on the floor {floor7:.3f}")
    print(f"   if it stays, the horizon gains E / k T_H = {nats:.2e} nats = {nats / np.log(2):.2e} bits: {4 * nats:.2e} new floor cells for a message of 2 bits")
    print(f"   its wavelength covers 1 / (kappa lambda) = {length / kappa / lam:.2e} wavelengths per cell height on every film")
    print(f"   one square wavelength across the sphere covers {(lam / h_out) ** 2:.1e} cells on the outermost film and {(lam / PLANCK_LENGTH) ** 2:.1e} on the floor")
    print(f"   it passes the top of the corpus's band at {n_top:.2f} bits, {n_out - n_top:.2f} bits above the outermost film ({n_out:.2f});"
          f" a background quantum does so at {n_top_sky:.2f}")
    out["two_bits"] = {"photon_eV": e_photon, "nats_added": float(nats), "floor_cells_added": float(4 * nats),
                       "wavelengths_per_cell_height": float(length / kappa / lam), "cells_per_square_wavelength_outermost": float((lam / h_out) ** 2),
                       "cells_per_square_wavelength_floor": float((lam / PLANCK_LENGTH) ** 2), "band_top_bit": float(n_top)}
    print("   two pulses one round trip apart; echo samples in units of the first film's reflection, y0 = 0.1 / 0.7:")
    out["two_bits"]["messages"] = {}
    for y0 in (0.1, 0.7):
        c = np.real(pulse_amplitudes(y0, n_films=n_films))
        c = c / c[0]
        for b1, b2 in ((0, 1), (1, 0), (1, 1)):
            s = np.zeros(8)
            s[0], s[1] = b1, b2
            e = np.convolve(s, c[:8])[:6]
            out["two_bits"]["messages"][f"y0={y0} bits={b1}{b2}"] = e.tolist()
            print(f"      y0 = {y0}, bits {b1}{b2}:  " + "  ".join(f"{v:.3f}" for v in e))
    photons = 1e20
    r1 = (0.7 / 2.7) ** 2
    print(f"   {photons:.0e} photons per pulse, y0 = 0.7: the four messages stay more than one photon apart for about"
          f" {0.5 * np.log2(photons * r1) - 1:.0f} round trips ({(0.5 * np.log2(photons * r1) - 1) * 2 * step * time * 1e3:.0f} ms)")

    print("\n3. Echoes of light: delay = round trip to the outermost film (same y0 for light as for gravitational waves)")
    print("   hole                      spin   films   delay, GM/c^3   delay")
    out["light_echo"] = []
    for name, m in (("10 solar masses", 10.0), ("GW250114 remnant", MASS), ("Sgr A*, 4.3e6", 4.3e6), ("M87*, 6.5e9", 6.5e9)):
        for a in (0.0, 0.68, 0.9):
            n_o, count, _ = stack_from_floor(a, m, 0.0)
            delay = 2 * bit_depth(a, n_o)
            sec = delay * m * GM_SUN_OVER_C3
            label = f"{sec * 1e3:.1f} ms" if sec < 10 else f"{sec / 3600:.2f} hours" if sec < 2e5 else f"{sec / 86400:.0f} days"
            out["light_echo"].append({"hole": name, "spin": a, "films": count, "delay": float(delay), "delay_s": float(sec)})
            print(f"   {name:24s}  {a:.2f}   {count}      {delay:8.1f}        {label}")

    print("\n4. The merger on the horizon's ledger (GW250114: 33.6 + 32.2 -> 62.7 solar masses, final spin 0.68; initial spins taken as zero)")
    m1, m2 = 33.6, 32.2
    s1, s2, sf = bits(m1, 0.0), bits(m2, 0.0), bits(MASS, SPIN)
    heat_f, rot_f = np.sqrt(1 - SPIN**2), SPIN**2 / kr.horizon(SPIN)[0]
    radiated = m1 + m2 - MASS
    print(f"   Smarr: 2 T_H S / M = sqrt(1 - a^2) = {heat_f:.4f}, 2 Omega_H J / M = {rot_f:.4f}, sum {heat_f + rot_f:.6f}")
    print(f"   before: {s1:.3e} + {s2:.3e} = {s1 + s2:.3e} bits; after: {sf:.3e} bits; written in the merger: {sf - s1 - s2:.3e} ({100 * (sf / (s1 + s2) - 1):.0f}% more)")
    print(f"   2 T S before: {m1 + m2:.1f} solar masses; after: {heat_f * MASS:.1f} in 2 T S, {rot_f * MASS:.1f} in rotation, {radiated:.1f} radiated"
          f" ({radiated * M_SUN * C**2:.2e} J, {100 * radiated / (m1 + m2):.1f}%)")
    bound = m1 + m2 - np.sqrt(m1**2 + m2**2)
    print(f"   most that could be radiated without erasing a bit (area law): {bound:.1f} solar masses ({100 * bound / (m1 + m2):.1f}%)")
    for label, m, a in (("first hole", m1, 0.0), ("second hole", m2, 0.0), ("remnant", MASS, SPIN)):
        n_o, count, sp = stack_from_floor(a, m, REDSHIFT)
        print(f"   {label:12s}: floor at {floor_bit(a, m):.2f} bits, {count} films")
    out["merger"] = {"bits_before": float(s1 + s2), "bits_after": float(sf), "bits_written": float(sf - s1 - s2), "heat_fraction_final": float(heat_f),
                     "rotation_fraction_final": float(rot_f), "radiated_solar": float(radiated), "area_law_bound_solar": float(bound)}

    print("\n5. If the films emit: what an outside observer receives from sources on the films, all switched on together,")
    print("   each source in proportion to its film's strength (pulses one depth step apart, first pulse = 1)")
    out["emitter"] = {}
    n = 512
    ks = 2 * np.pi / step * (np.arange(n) + 0.5) / n
    for y0 in (0.01, 0.1, 0.7):
        stack = geometric(0.0, step, n_films, y0, 0.5)
        up = np.array([sum(0.5**m * source_emission(k, stack, m) for m in range(n_films)) * (-2j * k) for k in ks])
        coef = np.array([np.mean(up * np.exp(-1j * ks * step * j)) for j in range(16)]).real
        coef = coef / coef[0]
        out["emitter"][str(y0)] = coef.tolist()
        print(f"   y0 = {y0:<5}: " + " ".join(f"{v:+.4f}" for v in coef[:9]) + f"   pulse 14 / pulse 12: {coef[14] / coef[12]:.3f}")
    print("   weak films: each pulse half the last, amplitude e^(-kappa t); with stronger films the part sent downward returns as echoes,")
    print("   and the tail goes over to the stack's own rate, half per two steps")
    print("   general relativity's horizon modes ring at m Omega_H and decay at kappa (Mino and Brink 2008) or 2 kappa (Zimmerman and Chen 2011)")
    print("\n6. The films carry the angular momentum (author, 2026-10-10)")
    from scipy.integrate import quad
    rp, rm, d = kr.horizon(SPIN)
    omega_h = SPIN / (2 * rp)
    zamo = lambda r, th: 2 * SPIN * r / ((r * r + SPIN**2) ** 2 - SPIN**2 * (r - rp) * (r - rm) * np.sin(th) ** 2)
    x = 1e-7
    lag_per_x = (omega_h - zamo(rp + x, np.pi / 2)) / x / omega_h                     # relative lag per unit r - r+
    alpha_sq_per_x = d * rp**2 / (rp * rp + SPIN**2) ** 2                              # lapse^2 per unit r - r+ on the equator
    lag = lag_per_x / alpha_sq_per_x * 4.0**-n_out
    hz = omega_h / time / (2 * np.pi)
    print(f"   every film turns with the horizon: Omega_H = {omega_h:.5f} c^3/GM = {omega_h / time:.0f} rad/s ({hz:.0f} turns per second, source frame)")
    print(f"   the outermost film lags the horizon by {lag:.1e} of that (frame dragging; lag = {lag_per_x / alpha_sq_per_x:.2f} x lapse^2)")
    print(f"   rim speed 2 M Omega_H = a / r+ = {SPIN / rp:.4f} c; a pattern with m = 2 carried round by the films is seen at"
          f" {2 * hz:.0f} Hz at the source, {2 * hz / (1 + REDSHIFT):.0f} Hz in the detector, where the barrier is closed")
    g_m_sun_sq_over_c = 6.67430e-11 * M_SUN**2 / C
    j_si = SPIN * MASS**2 * g_m_sun_sq_over_c
    s_nats = 8 * np.pi * rp * length**2 / (4 * PLANCK_LENGTH**2)
    per_nat = j_si / HBAR / s_nats
    print(f"   J = a M^2 = {j_si:.3e} J s = {j_si / HBAR:.3e} hbar; per nat {per_nat:.4f} hbar, per bit {per_nat * np.log(2):.4f}, per floor cell {per_nat / 4:.4f}")
    print(f"   identity: J = (hbar S / 2 pi) x (rim speed / c): {1 / (2 * np.pi) * SPIN / rp:.4f} hbar per nat; the most a nat can carry is hbar / 2 pi = {1 / (2 * np.pi):.4f}")
    print(f"   one hbar for every {1 / per_nat:.1f} nats ({1 / per_nat / np.log(2):.1f} bits); at the largest spin, one for every {2 * np.pi:.2f} nats ({2 * np.pi / np.log(2):.2f} bits)")
    big_f = lambda c: -(rp * rp - SPIN**2 * c * c) / (2 * SPIN * (rp * rp + SPIN**2 * c * c) ** 2)
    density = lambda c: 2 * (rp * rp + SPIN**2) * (big_f(1.0) - big_f(c)) / (8 * np.pi)       # angular momentum per unit area
    area_el = 2 * np.pi * (rp * rp + SPIN**2)
    total = quad(lambda c: density(c) * area_el, -1, 1)[0]
    half_band = np.degrees(np.arcsin(next(c for c in np.linspace(0, 1, 2001) if quad(lambda u: density(u) * area_el, -c, c)[0] >= 0.5 * total)))
    print(f"   where it sits: surface integral over the horizon = {total:.6f} (a M = {SPIN}); none at the poles, half of it within {half_band:.0f} degrees of the equator")
    m_irr = np.sqrt(rp / 2)
    print(f"   energy that stopping the rotation would free without erasing a bit: {100 * (1 - m_irr):.2f}% of the mass, {(1 - m_irr) * MASS:.2f} solar masses"
          f" (the Smarr rotation term is {rot_f * MASS:.1f})")
    out["rotation"] = {"omega_h": float(omega_h), "turns_per_second": float(hz), "outermost_film_lag": float(lag), "rim_speed": float(SPIN / rp),
                       "J_SI": float(j_si), "J_hbar": float(j_si / HBAR), "hbar_per_nat": float(per_nat), "komar_check": float(total),
                       "half_within_degrees": float(half_band), "extractable_fraction": float(1 - m_irr)}
    print("\n7. What is the same in every black hole (author, 2026-10-10: a hole is primarily information density, not mass)")
    m_planck, e_planck_j = 2.176434e-8, 1.956082e9
    per_area = 1 / (4 * PLANCK_LENGTH**2 * np.log(2))
    print(f"   information per unit horizon area: 1 / (4 l_P^2) = {per_area:.3e} bits per square metre, for every mass and spin; 1/4 nat per floor cell")
    print(f"   at the floor, every hole: temperature T_P / 2 pi; heat term 2 k T per nat = E_P / pi = {e_planck_j / np.pi:.2e} J; per floor cell E_P / 4 pi = {e_planck_j / (4 * np.pi):.2e} J")
    print("   hole                       spin   floor cells N    mass per area, kg/m^2   mean density, kg/m^3   bits per m^2")
    out["universal"] = {"bits_per_m2": float(per_area), "rows": []}
    for name, m, a in (("M_Planck / 4", m_planck / 4 / M_SUN, 0.0), ("10 solar masses", 10.0, 0.0), ("GW250114 remnant", MASS, SPIN),
                       ("Sgr A*, 4.3e6", 4.3e6, 0.0), ("M87*, 6.5e9", 6.5e9, 0.0)):
        rp_ = kr.horizon(a)[0]
        gm = m * GM_SUN_OVER_C2
        area_m2 = 8 * np.pi * rp_ * gm**2
        cells = area_m2 / PLANCK_LENGTH**2
        dens = m * M_SUN / (4 / 3 * np.pi * (rp_ * gm) ** 3)
        out["universal"]["rows"].append({"hole": name, "spin": a, "cells": float(cells), "mass_per_area": float(m * M_SUN / area_m2),
                                         "mean_density": float(dens)})
        print(f"   {name:24s}   {a:.2f}   {cells:.3e}        {m * M_SUN / area_m2:.2e}                {dens:.2e}               {per_area:.3e}")
    cells = 8 * np.pi * rp * length**2 / PLANCK_LENGTH**2
    j_hbar = j_si / HBAR
    m_from = np.sqrt(cells / (16 * np.pi) + 4 * np.pi * j_hbar**2 / cells) * m_planck / M_SUN
    print(f"   mass from the two counts, (M / M_P)^2 = N / 16 pi + 4 pi j^2 / N: remnant N = {cells:.3e}, j = {j_hbar:.3e} gives {m_from:.2f} solar masses")
    offset = floor_bit(SPIN, MASS) - 0.5 * np.log2(cells / np.pi)
    print(f"   information part alone, (M_P / 4) sqrt(N / pi): {np.sqrt(cells / (16 * np.pi)) * m_planck / M_SUN:.2f} solar masses;"
          f" depth of the well (1/2) log2(N / pi) + {offset:.2f} = {floor_bit(SPIN, MASS):.2f} bits (the offset is zero without spin)")
    print(f"   limit on j: N / 8 pi = {cells / (8 * np.pi):.3e}; the remnant has {j_hbar / (cells / (8 * np.pi)):.3f} of it")
    out["universal"]["remnant"] = {"cells": float(cells), "j_hbar": float(j_hbar), "mass_from_counts_solar": float(m_from)}
    (HERE / "light_and_sources.json").write_text(json.dumps(out, indent=1))
