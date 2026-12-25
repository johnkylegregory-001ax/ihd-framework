"""Which ringdown modes a fading stack reflects, with and without spin.

The stack sees the horizon-frame frequency k = omega - m Omega_H.  |rho| does not depend on
the parity convention, so this part of the spinning problem is already determined.

Agreed stack family: equal steps a in tortoise depth, strength fading by a fixed ratio per
film, no memory per film.

Run with:  uv run python stack_selectivity.py
"""

import json
from pathlib import Path

import numpy as np
import qnm

from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent
SECONDS_PER_SOLAR_MASS = 4.925491e-6
MODES = ((2, 2), (3, 3), (4, 4))


def horizon_frequency(spin, ell, m):
    omega = qnm.modes_cache(s=-2, l=ell, m=m, n=0)(a=spin)[0]
    r_plus = 1.0 + np.sqrt(1.0 - spin * spin)
    return omega, omega.real - m * spin / (2.0 * r_plus)


if __name__ == "__main__":
    out = {}
    spacings = (2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0)
    for spin in (0.0, 0.68):
        print(f"\nRemnant spin {spin}: |rho| of a fading stack (y0 = 0.12, ratio 0.7, 8 films) at each mode's horizon-frame frequency")
        ks = {}
        for ell, m in MODES:
            omega, k = horizon_frequency(spin, ell, m)
            ks[f"{ell}{m}0"] = k
            print(f"   {ell}{m}0: M omega = {omega.real:.4f},  M k = {k:.4f},  strongest reflection at spacing pi/k = {np.pi / k:.1f}")
        print("   spacing   " + "      ".join(ks))
        rows = {}
        for a in spacings:
            vals = [float(abs(stack_reflectivity(np.array([k]), geometric(40.0, a, 8, 0.12, 0.7))[0])) for k in ks.values()]
            rows[str(a)] = dict(zip(ks, vals))
            print(f"   {a:6.1f}    " + "    ".join(f"{v:.3f}" for v in vals))
        out[str(spin)] = {"k": ks, "reflectivity_by_spacing": rows}

    mass = 62.7                                   # solar masses, GW250114 remnant, source frame
    unit = mass * SECONDS_PER_SOLAR_MASS
    print(f"\nGW250114 remnant ({mass} solar masses): GM/c^3 = {unit * 1e3:.3f} ms")
    print("   spacing a   pulse spacing 2a   comb spacing in frequency, 1/(2a)")
    out["units"] = {"mass": mass, "gm_over_c3_seconds": unit, "rows": {}}
    for a in (4.0, 8.0, 16.0, 24.0):
        out["units"]["rows"][str(a)] = {"pulse_spacing_ms": 2 * a * unit * 1e3, "comb_spacing_hz": 1 / (2 * a * unit)}
        print(f"   {a:6.1f}      {2 * a * unit * 1e3:8.2f} ms       {1 / (2 * a * unit):8.1f} Hz")
    (HERE / "stack_selectivity.json").write_text(json.dumps(out, indent=1))
