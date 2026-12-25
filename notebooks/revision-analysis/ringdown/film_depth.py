"""Depth of the outermost film from the corpus's thermal-to-Planck band.

Revision 9.1 fixes the logarithmic width of the accessibility band from two energies,
    E_min = k T_gamma,   E_max = sqrt(2 pi) k T_P,   L_log = ln(E_max / E_min) = 73.94740646,
and requires only that physical and internal spectra be log-isometric.

Near a horizon the energy of an infalling quantum, measured by observers at rest, grows as
1/alpha with alpha the lapse, and ln(1/alpha) = kappa d + const with d the tortoise depth.
Depth in units of 1/kappa is therefore a logarithmic energy coordinate.  The band is used up,
its lowest energy blueshifted to its highest, where

    alpha = e^{-L_log}        that is        d_1 = (L_log + c) / kappa ,

with c = lim (ln alpha - kappa r*) a number of order one fixed by the tortoise convention.

An alternative takes the horizon's own temperature as the bottom of the band,
L_H = ln(sqrt(2 pi) T_P / T_H).  Both are evaluated.

Units G = c = M = 1 for geometry; SI for the last table.

Run with:  uv run python film_depth.py
"""

import json
from pathlib import Path

import numpy as np

from kerr_response import horizon, tortoise

HERE = Path(__file__).parent
L_LOG = 73.94740646
# Author, 2026-10-11: the top of the band is the Planck energy built with hbar, so the band is ln(T_P / T_gamma) wide.
# L_LOG (with sqrt(2 pi), as in Rev 9.1) stays the default so that the two frozen echo searches reproduce.
L_BAND_HBAR = 73.94740646 - 0.5 * np.log(2 * np.pi)
PLANCK_LENGTH = 1.616255e-35          # m
GM_SUN_OVER_C2 = 1476.625             # m
GM_SUN_OVER_C3 = 4.925491e-6          # s


def surface_gravity(a):
    rp, rm, d = horizon(a)
    return d / (4.0 * rp)


def lapse_constant(a, theta):
    """c = ln(alpha) - kappa r* at the horizon, for observers with zero angular momentum."""
    rp, rm, d = horizon(a)
    vals = []
    for x in (1e-8, 1e-9):
        r = rp + x
        delta = x * (x + d)
        sigma = r * r + (a * np.cos(theta)) ** 2
        big_a = (r * r + a * a) ** 2 - a * a * delta * np.sin(theta) ** 2
        vals.append(0.5 * np.log(delta * sigma / big_a) - surface_gravity(a) * tortoise(r, a))
    assert abs(vals[0] - vals[1]) < 1e-6
    return vals[1]


def depth(a, log_width, theta=0.0):
    return (log_width + lapse_constant(a, theta)) / surface_gravity(a)


def bit_depth(a, n, theta=0.0):
    """Tortoise depth of the surface where the blueshift is 2^n, that is alpha = 2^-n."""
    return depth(a, n * np.log(2.0), theta)


def outermost_bit(redshift=0.0):
    """First whole bit at or beyond the end of the band, for a source at the given redshift."""
    return int(np.ceil((L_LOG - np.log(1.0 + redshift)) / np.log(2.0)))


def floor_bit(a, mass_solar):
    """Bits of blueshift at the floor of the well, one Planck length above the horizon: log2(1 / (kappa l_P))."""
    return float(np.log2(mass_solar * GM_SUN_OVER_C2 / (surface_gravity(a) * PLANCK_LENGTH)))


def stack_from_floor(a, mass_solar, redshift=0.0, log_width=L_LOG):
    """Films at heights 2^j Planck lengths, j = 0 at the floor, up to the end of the band.

    Returns (bits of blueshift at the outermost film, number of films, bits between floor and band end).
    The number of films is zero when the band ends below the floor.
    """
    span = floor_bit(a, mass_solar) - (log_width - np.log(1.0 + redshift)) / np.log(2.0)
    if span < 0:
        return None, 0, float(span)
    j1 = int(np.floor(span))
    return floor_bit(a, mass_solar) - j1, j1 + 1, float(span)


def hawking_log(a, mass_solar):
    """ln(sqrt(2 pi) T_P / T_H) with T_H = hbar kappa / (2 pi k)."""
    return np.log(np.sqrt(2 * np.pi) * 2 * np.pi * mass_solar * GM_SUN_OVER_C2 / (PLANCK_LENGTH * surface_gravity(a)))


if __name__ == "__main__":
    out = {"L_log": L_LOG}
    print("Constant c = ln(alpha) - kappa r* (tortoise convention of kerr_response.py)")
    for a in (0.0, 0.68):
        print(f"   spin {a}: pole {lapse_constant(a, 0.0):+.4f}, equator {lapse_constant(a, np.pi / 2):+.4f}   1/kappa = {1 / surface_gravity(a):.4f}")
    mass, spin = 62.7, 0.68
    unit = mass * GM_SUN_OVER_C3
    print(f"\nOutermost film for a remnant of {mass} solar masses (GM/c^3 = {unit * 1e3:.3f} ms)")
    print(f"{'rule':46s}{'spin':>6s}{'e-folds':>9s}{'depth d1':>10s}{'delay 2 d1':>12s}{'delay, s':>10s}{'height above horizon':>26s}")
    rows = []
    for a in (0.0, spin):
        for name, width in (("band bottom at the CMB temperature (L_log)", L_LOG),
                            ("band bottom at the Hawking temperature", hawking_log(a, mass))):
            d1 = depth(a, width)
            height = np.exp(-width) / surface_gravity(a) * mass * GM_SUN_OVER_C2        # proper distance, alpha / kappa
            rows.append({"rule": name, "spin": a, "log_width": float(width), "depth": float(d1), "delay": float(2 * d1),
                         "delay_seconds": float(2 * d1 * unit), "height_m": float(height),
                         "height_planck_lengths": float(height / PLANCK_LENGTH),
                         "depth_equator": float(depth(a, width, np.pi / 2))})
            print(f"{name:46s}{a:6.2f}{width:9.3f}{d1:10.2f}{2 * d1:12.2f}{2 * d1 * unit:10.4f}"
                  f"{height:14.2e} m = {height / PLANCK_LENGTH:8.2e} l_P")
    out["rows"] = rows
    d_ref = depth(spin, L_LOG)
    print("\nSensitivities, CMB rule at spin 0.68:")
    print(f"   pole to equator: {depth(spin, L_LOG, np.pi / 2) - d_ref:+.3f} in depth")
    print(f"   source at redshift 0.1 (hotter CMB): {depth(spin, L_LOG - np.log(1.1)) - d_ref:+.3f}")
    print(f"   dropping the sqrt(2 pi): {depth(spin, L_LOG - 0.5 * np.log(2 * np.pi)) - d_ref:+.3f}")
    out["sensitivity"] = {"pole_to_equator": float(depth(spin, L_LOG, np.pi / 2) - d_ref),
                          "redshift_0p1": float(depth(spin, L_LOG - np.log(1.1)) - d_ref),
                          "without_sqrt_2pi": float(depth(spin, L_LOG - 0.5 * np.log(2 * np.pi)) - d_ref)}
    print("\nScaling: delay = 2 (L_log + c) / kappa.  Under the CMB rule it is proportional to the mass at fixed spin.")

    print("\nWhole bits: films where the blueshift is a whole power of two, alpha = 2^-n")
    bits = L_LOG / np.log(2.0)
    print(f"   band width {bits:.3f} bits today; one bit is ln 2 / kappa = {np.log(2) / surface_gravity(spin):.4f} in depth at spin {spin}")
    out["bits"] = {"band_width_bits": float(bits), "rows": []}
    for z in (0.0, 0.09, 0.5, 0.7, 2.0, 2.5):
        n1 = outermost_bit(z)
        d1 = bit_depth(spin, n1)
        edge = depth(spin, L_LOG - np.log(1 + z))
        out["bits"]["rows"].append({"redshift": z, "band_bits": float(bits - np.log2(1 + z)), "outermost_bit": n1,
                                    "depth": float(d1), "depth_at_band_edge": float(edge)})
        print(f"   source at z = {z:4.2f}: band {bits - np.log2(1 + z):7.3f} bits, outermost film at bit {n1}, depth {d1:.2f}"
              f" (band edge {edge:.2f}), delay {2 * d1:.2f} GM/c^3")
    print("\nFloor of the well at exactly one Planck length (author, 2026-10-10): films at heights 2^j Planck lengths")
    HBAR_C_OVER_K = 2.289885e-3            # m K
    out["floor"] = {"rows": []}
    for m_, a_, z_ in ((mass, spin, 0.09), (mass, 0.0, 0.09), (10.0, 0.0, 0.0), (1e6, 0.0, 0.0), (1e9, 0.0, 0.0)):
        n_out, count, span = stack_from_floor(a_, m_, z_)
        d1 = bit_depth(a_, n_out)
        out["floor"]["rows"].append({"mass": m_, "spin": a_, "redshift": z_, "floor_bit": floor_bit(a_, m_), "films": count,
                                     "span_bits": span, "outermost_bit": float(n_out), "depth": float(d1)})
        print(f"   {m_:9.3g} solar masses, spin {a_}, z = {z_}: floor at {floor_bit(a_, m_):.2f} bits; {count} films over {span:.2f} bits;"
              f" outermost at {n_out:.2f} bits, depth {d1:.2f}, delay {2 * d1:.2f} GM/c^3")
    ratio = (2 * np.pi) ** 1.5
    print(f"   films exist only while T_background > (2 pi)^(3/2) T_H = {ratio:.2f} T_H; their number is log2(T_background / T_H) - {np.log2(ratio):.2f}, rounded up")
    for a_ in (0.0, spin):
        inv_kappa_m = np.sqrt(2 * np.pi) * HBAR_C_OVER_K / 2.7255         # 1/kappa at which the stack is empty today
        m_min = inv_kappa_m * surface_gravity(a_) / GM_SUN_OVER_C2
        out["floor"][f"min_mass_solar_spin_{a_}"] = float(m_min)
        print(f"   today the stack is empty below {m_min:.2e} solar masses ({m_min * 1.98841e30:.1e} kg) at spin {a_}")

    frac = bits - np.floor(bits)
    print(f"\n   (whole bits counted from infinity instead:) the outermost bit steps down by one at 1 + z = 2^{frac:.3f} x 2^j: z = {2 ** frac - 1:.3f}, {2 ** (frac + 1) - 1:.3f}, {2 ** (frac + 2) - 1:.3f}")
    out["bits"]["step_redshifts"] = [float(2 ** (frac + j) - 1) for j in range(3)]
    (HERE / "film_depth.json").write_text(json.dumps(out, indent=1))
