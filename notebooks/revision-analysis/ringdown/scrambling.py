"""Scrambling in the binary film stack.

Stack (author, 2026-10-10): films where the blueshift is a whole power of two, each half as
strong as the one before.  Depth step a = ln 2 / kappa.

In the weak-film limit a signal that falls in comes back as pulses at delays 2 j a with
amplitudes proportional to 2^-j.  Horizon sector Rev2 (postulate 4) takes information to be
quadratic in the carrier, so the returning information falls as 4^-j: one bit per depth step,

    I(t) proportional to 2^(-t/a) = e^(-kappa t).

Rev2 eq. 122 defines the scrambling time as the time for this contrast to fall to a resolution
epsilon.  With epsilon = 1 / I_H (one unit out of the horizon's information),

    t_scr = a log2(I_H) = ln(I_H) / kappa.

Run with:  uv run python scrambling.py
"""

import json
from pathlib import Path

import numpy as np

from film_depth import GM_SUN_OVER_C2, GM_SUN_OVER_C3, PLANCK_LENGTH, bit_depth, outermost_bit, surface_gravity
from film_stack import geometric, stack_reflectivity
from kerr_response import horizon

HERE = Path(__file__).parent

if __name__ == "__main__":
    out = {}
    print("1. Pulse train of the binary stack, exact (all internal reflections), from the stack rule")
    print("   y0     ratio of successive pulse amplitudes (weak-film value 0.5)       returned energy fraction")
    a = np.log(2.0) / surface_gravity(0.68)
    n = 4096
    k = np.pi * np.arange(n) / (a * n)                       # one period of rho in k
    out["pulses"] = {}
    for y0 in (0.01, 0.1, 0.5, 1.0):
        rho = stack_reflectivity(k.astype(complex), geometric(0.0, a, 60, y0, 0.5))
        c = np.fft.fft(rho) / n                              # pulse amplitudes: rho = sum_j c_j e^{2 i k a j}
        c = np.abs(c[::-1][:12][::-1]) if abs(c[1]) < abs(c[-1]) else np.abs(c[:12])
        ratios = c[1:7] / c[:6]
        out["pulses"][str(y0)] = {"ratios": ratios.tolist(), "returned_energy": float(np.sum(np.abs(np.fft.fft(rho) / n) ** 2))}
        print(f"   {y0:<5}  " + " ".join(f"{r:.4f}" for r in ratios) + f"          {out['pulses'][str(y0)]['returned_energy']:.5f}")
    print("   weak-film returned energy fraction: y0^2 / 3")

    print("\n2. Clocks of the stack against the ringdown")
    import qnm
    out["clocks"] = {}
    for spin in (0.0, 0.68):
        kappa = surface_gravity(spin)
        w0 = qnm.modes_cache(s=-2, l=2, m=2, n=0)(a=spin)[0]
        out["clocks"][str(spin)] = {"depth_step": float(np.log(2) / kappa), "amplitude_memory_time": float(2 / kappa),
                                    "information_time": float(1 / kappa), "ringdown_damping_time": float(1 / abs(w0.imag))}
        print(f"   spin {spin}: one bit of depth ln2/kappa = {np.log(2) / kappa:.3f}; amplitude memory 2/kappa = {2 / kappa:.3f};"
              f" information e-folding 1/kappa = {1 / kappa:.3f}; ringdown damping time {1 / abs(w0.imag):.3f}")

    print("\n3. Scrambling time for the GW250114 remnant (62.7 solar masses, spin 0.68)")
    mass, spin, z = 62.7, 0.68, 0.09
    rp = horizon(spin)[0]
    kappa = surface_gravity(spin)
    info = 2 * np.pi * rp * (mass * GM_SUN_OVER_C2 / PLANCK_LENGTH) ** 2          # A / 4 l_P^2, in nats
    unit = mass * GM_SUN_OVER_C3
    t_scr = np.log(info) / kappa
    n1 = outermost_bit(z)
    delay = 2 * bit_depth(spin, n1)
    out["gw250114"] = {"horizon_information_nats": float(info), "ln_I": float(np.log(info)), "log2_I": float(np.log2(info)),
                       "t_scr_geometric": float(t_scr), "t_scr_source_s": float(t_scr * unit), "t_scr_detector_s": float(t_scr * unit * (1 + z)),
                       "echo_delay_geometric": float(delay), "delay_over_t_scr": float(delay / t_scr),
                       "bit_step_ms_source": float(np.log(2) / kappa * unit * 1e3),
                       "hawking_temperature_K": float(1.0546e-34 * 2.998e8 * kappa / (2 * np.pi * 1.3807e-23 * mass * GM_SUN_OVER_C2))}
    g = out["gw250114"]
    print(f"   horizon information I_H = {info:.3e} nats: ln I_H = {g['ln_I']:.2f}, log2 I_H = {g['log2_I']:.1f} bits of contrast to erase")
    print(f"   one depth step takes {g['bit_step_ms_source']:.3f} ms (source frame)")
    print(f"   t_scr = ln(I_H)/kappa = {t_scr:.1f} GM/c^3 = {g['t_scr_source_s']:.3f} s (source frame), {g['t_scr_detector_s']:.3f} s (detector frame)")
    print(f"   echo delay 2 d_1 = {delay:.1f} GM/c^3 = 2 x {n1} depth steps; delay / t_scr = {g['delay_over_t_scr']:.3f}")
    print(f"   information decay rate kappa = 2 pi T_H, with T_H = {g['hawking_temperature_K']:.2e} K")
    (HERE / "scrambling.json").write_text(json.dumps(out, indent=1))
