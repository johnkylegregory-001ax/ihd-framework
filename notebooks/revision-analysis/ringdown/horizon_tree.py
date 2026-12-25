"""Spreading across the horizon, and the energy cost of erasure, in the binary film stack.

Geometry.  Film n sits where the lapse is alpha_n = 2^-n; its proper height above the horizon
is h_n = alpha_n / kappa.  A signal of exterior frequency of order kappa has local frequency
kappa / alpha_n there, so the film can hold transverse structure down to a scale of order h_n.
Taking the cell to be h_n across, film n has

    cells(n) = A / h_n^2 = A kappa^2 4^n :

four times as many as the film above it.  The stack is a quad-tree.

Thermodynamics.  Erasing one bit at temperature T costs at least k T ln 2 (Landauer); IHD postulates
that the cost is exactly this minimum.  At the Hawking temperature that energy, once absorbed, raises
the horizon entropy by exactly ln 2: one bit of area, 4 ln 2 Planck areas (Hawking's 1/4, counted per
bit by 't Hooft 1993; Bekenstein 1973's own coefficient gives 8 pi Planck areas per bit).

Run with:  uv run python horizon_tree.py
"""

import json
from pathlib import Path

import numpy as np

from film_depth import GM_SUN_OVER_C2, GM_SUN_OVER_C3, PLANCK_LENGTH, outermost_bit, surface_gravity
from kerr_response import horizon

HERE = Path(__file__).parent
HBAR, C, KB, EV = 1.054571817e-34, 2.99792458e8, 1.380649e-23, 1.602176634e-19

if __name__ == "__main__":
    mass, spin, z = 62.7, 0.68, 0.09
    out = {"remnant": {"mass": mass, "spin": spin, "redshift": z}}
    rp = horizon(spin)[0]
    kappa = surface_gravity(spin)
    length, time = mass * GM_SUN_OVER_C2, mass * GM_SUN_OVER_C3      # GM/c^2 in m, GM/c^3 in s (source frame)
    area = 8 * np.pi * rp                                            # horizon area in (GM/c^2)^2
    info = area * length**2 / (4 * PLANCK_LENGTH**2)                 # I_H in nats
    step = np.log(2) / kappa
    n1 = outermost_bit(z)

    print("1. The stack as a quad-tree (GW250114 remnant)")
    print("   film n     height above the horizon      cells on the film      log2(cells)")
    out["tree"] = {"rows": []}
    n_planck = 0.5 * np.log2(info / (area * kappa**2))
    for n in (1, 2, 10, 50, n1, 120, n_planck):
        h = 2.0**-n / kappa * length
        cells = area * kappa**2 * 4.0**n
        out["tree"]["rows"].append({"n": float(n), "height_m": float(h), "log2_cells": float(np.log2(cells))})
        tag = "  (outermost film)" if n == n1 else "  (as many cells as units of horizon information)" if n == n_planck else ""
        print(f"   {n:7.2f}    {h:10.3e} m                {cells:10.3e}             {np.log2(cells):7.2f}{tag}")
    print(f"   cells = I_H at film n_P = (1/2) log2(I_H / A kappa^2) = {n_planck:.2f}; the cell there is {2.0**-n_planck / kappa * length / PLANCK_LENGTH:.2f} Planck lengths across")
    print(f"   from the outermost film to that one: {n_planck - n1:.1f} steps, {1e3 * (n_planck - n1) * step * time:.1f} ms (source frame)")
    t_scr = np.log(info) / kappa
    print(f"   down to film n_P and back: {2 * n_planck * step:.1f} GM/c^3; scrambling time ln(I_H)/kappa = {t_scr:.1f}")
    out["tree"].update({"n_planck": float(n_planck), "steps_below_outermost": float(n_planck - n1),
                        "round_trip": float(2 * n_planck * step), "t_scr": float(t_scr)})

    print("\n2. Mixing across the sphere if a film's transverse transport is diffusion with its own viscosity")
    print("   local diffusion constant 1/(4 pi T_local); in exterior time D_n = alpha_n^2 / (2 kappa)")
    cross = 2.0 / kappa
    print(f"   one cell is crossed in 2/kappa = {cross:.2f} GM/c^3 = {cross / step:.2f} depth steps, on every film")
    out["diffusion"] = {"cell_time": float(cross), "rows": []}
    for n in (1, 5, 20, n1):
        t_sphere = 2 * kappa * rp**2 * 4.0**n                         # (r_H / h_n)^2 cell times
        out["diffusion"]["rows"].append({"n": n, "log10_sphere_time_s": float(np.log10(t_sphere * time))})
        print(f"   film {n:3d}: whole sphere in {t_sphere:.3e} GM/c^3 = 10^{np.log10(t_sphere * time):.1f} s")
    n_mix = 0.5 * np.log2(t_scr / (2 * kappa * rp**2))
    print(f"   only films above n = {n_mix:.1f} would mix the whole sphere within the scrambling time; the stack starts at {n1}")
    out["diffusion"]["deepest_film_mixing_within_t_scr"] = float(n_mix)

    print("\n3. The cost of erasure")
    t_h = HBAR * kappa / time / (2 * np.pi * KB)
    e_bit = KB * t_h * np.log(2)
    w220, k220 = 0.52398, 0.52398 - 2 * spin / (2 * rp)
    out["landauer"] = {"hawking_temperature_K": float(t_h), "energy_per_bit_J": float(e_bit), "energy_per_bit_eV": float(e_bit / EV),
                       "area_per_bit_planck_areas": float(4 * np.log(2)),
                       "entropy_per_220_quantum_nats": float(2 * np.pi * k220 / kappa),
                       "entropy_per_220_quantum_bits": float(2 * np.pi * k220 / kappa / np.log(2)),
                       "threshold_frequency_hz_detector": float(kappa * np.log(2) / (2 * np.pi) / (2 * np.pi * time * (1 + z))),
                       "heat_to_scramble_J": float(KB * t_h * np.log(info)), "power_one_bit_per_step_W": float(KB * t_h * kappa / time)}
    L = out["landauer"]
    print(f"   Hawking temperature {t_h:.3e} K; one bit costs k T_H ln 2 = {e_bit:.3e} J = {e_bit / EV:.2e} eV")
    print(f"   absorbing that energy raises the horizon entropy by ln 2, an area of 4 ln 2 = {4 * np.log(2):.3f} Planck areas")
    print(f"   one absorbed 220 quantum (horizon-frame frequency {k220:.4f}) adds 2 pi k/kappa = {L['entropy_per_220_quantum_nats']:.2f} nats = {L['entropy_per_220_quantum_bits']:.1f} bits")
    print(f"   a quantum adds less than one bit only below k = kappa ln 2 / 2 pi: {L['threshold_frequency_hz_detector']:.1f} Hz in the horizon frame (detector-frame units)")
    print(f"   erasing down to one part in I_H: {np.log2(info):.1f} bits, {L['heat_to_scramble_J']:.2e} J; at one bit per step, {L['power_one_bit_per_step_W']:.2e} W")

    print("\n4. Against the horizon's own thermal emission")
    hawking = HBAR * C**6 / (15360 * np.pi * (6.67430e-11) ** 2 * (mass * 1.98841e30) ** 2)
    pendry_power = np.pi / 12 * (KB * t_h) ** 2 / HBAR
    out["emission"] = {"blackbody_estimate_W": float(hawking), "one_channel_power_W": float(pendry_power),
                       "one_channel_entropy_rate_over_kappa": 1.0 / 12.0,
                       "erasure_power_over_one_channel": float(L["power_one_bit_per_step_W"] / pendry_power)}
    print(f"   blackbody estimate of the Hawking power for this mass (no spin): {hawking:.2e} W")
    print(f"   most a single thermal channel at T_H can carry: {pendry_power:.2e} W, and kappa/12 nats of entropy per unit time")
    print(f"   erasure at one bit per step releases {L['power_one_bit_per_step_W'] / pendry_power:.0f} times the single-channel power,"
          " so the heat cannot leave as fast as it is made: it is banked as horizon area")
    (HERE / "horizon_tree.json").write_text(json.dumps(out, indent=1))
