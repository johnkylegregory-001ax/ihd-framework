"""Light returned by the film stack: how large the signal is and where it could be seen.

CORRECTION, 2026-10-12: the geometry paragraph below is wrong (the hole is not a retro-reflector); see
returned_light_direction.py.  The numbers of sections 1, 3 and 5 are unaffected; in section 4 the first column is.

The films act on light with the same strengths as on gravitational waves (author, 2026-10-10), so a
black hole returns the fraction R(y0) of the light that falls in (LIGHT_AND_SOURCES.md section 4),
after the round trip to the outermost film.

Geometry.  Near the films every infalling ray is radial for an observer at rest, so it is turned
straight back and retraces its path: the hole acts as a retro-reflector, not as a mirror ball.
Light from a source comes back to the source and carries on outward in the direction opposite to
the one it left in.  So:
  - a compact source seen through the hole's capture cone (the source between observer and hole)
    is followed, one delay later, by a copy of strength R;
  - a source spread evenly round the hole gives every observer a copy of strength R x g, with g the
    fraction of its light that the hole captures.
For a source at rest at radius r outside a hole without spin, the capture cone has
sin(theta_c) = (3 sqrt(3) M / r) sqrt(1 - 2M/r) for r > 3M, and g = (1 - cos(theta_c)) / 2.

A delayed copy of strength f multiplies the power spectrum of the light curve by
1 + 2 f cos(2 pi nu tau) + f^2: a ripple of period 1/tau in frequency.

Run with:  uv run python returned_light.py
"""

import json
from pathlib import Path

import numpy as np

from film_depth import GM_SUN_OVER_C3, bit_depth, stack_from_floor
from light_and_sources import comb_average
from film_depth import surface_gravity

HERE = Path(__file__).parent


def returned_fraction(y0, n_films=28):
    return comb_average(y0, n_films, np.log(2) / surface_gravity(0.0))[0]


def capture(r):
    """Half-angle of the capture cone (degrees) and captured fraction for an isotropic source at rest at radius r (no spin)."""
    s = 3 * np.sqrt(3) / r * np.sqrt(1 - 2 / r)
    theta = np.arcsin(min(s, 1.0)) if r >= 3 else np.pi - np.arcsin(min(s, 1.0))
    return float(np.degrees(theta)), float((1 - np.cos(theta)) / 2)


def delay(mass, spin):
    n_out, count, _ = stack_from_floor(spin, mass, 0.0)
    return 2 * bit_depth(spin, n_out) * mass * GM_SUN_OVER_C3, count


if __name__ == "__main__":
    out = {}
    print("1. Fraction of infalling light returned, against y0 (does not depend on the hole)")
    out["returned"] = {}
    for y0 in (0.1, 0.15, 0.2, 0.3, 0.5, 0.54, 0.7):
        out["returned"][str(y0)] = returned_fraction(y0)
        print(f"   y0 = {y0:<5}: {100 * out['returned'][str(y0)]:.2f}%")

    print("\n2. Capture cone of a source at rest at radius r (no spin)")
    print("   r, GM/c^2   half-angle of the cone   fraction captured")
    out["capture"] = {}
    for r in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 20.0):
        th, g = capture(r)
        out["capture"][str(r)] = {"half_angle_deg": th, "fraction": g}
        print(f"   {r:5.1f}       {th:5.1f} deg                {g:.3f}")

    print("\n3. Delay of the copy, and the period of the ripple it puts in a power spectrum")
    print("   source                         mass     spin     films   delay         ripple period")
    out["sources"] = []
    cases = (("Cyg X-1", 21.2, (0.95, 0.99, 0.998)), ("GRS 1915+105", 12.4, (0.95, 0.98, 0.99)), ("MAXI J1820+070", 8.5, (0.1, 0.5, 0.8)),
             ("GX 339-4", 9.0, (0.5, 0.9, 0.95)), ("Sgr A*", 4.3e6, (0.0, 0.5, 0.9)), ("M87*", 6.5e9, (0.5, 0.9)))
    for name, mass, spins in cases:
        for a in spins:
            tau, count = delay(mass, a)
            label = f"{tau * 1e3:.0f} ms" if tau < 10 else f"{tau / 3600:.2f} h" if tau < 4e5 else f"{tau / 86400:.0f} d"
            period = f"{1 / tau:.2f} Hz" if tau < 10 else f"{1e6 / tau:.1f} microHz" if tau < 4e5 else f"{1e9 / tau:.1f} nHz"
            out["sources"].append({"name": name, "mass": mass, "spin": a, "films": count, "delay_s": float(tau)})
            print(f"   {name:16s}             {mass:<8g} {a:<6}   {count}      {label:>10s}    {period}")

    print("\n4. Size of the ripple in the power spectrum, 2 f, with f = R x (geometry)")
    print("   y0      compact source in the cone (f = R)   source spread at r = 5 (f = 0.20 R)   at r = 10 (f = 0.057 R)")
    out["ripple"] = {}
    for y0 in (0.15, 0.3, 0.54):
        r_ = returned_fraction(y0)
        out["ripple"][str(y0)] = {"compact": 2 * r_, "r5": 2 * r_ * capture(5.0)[1], "r10": 2 * r_ * capture(10.0)[1]}
        print(f"   {y0:<5}   {200 * r_:5.2f}%                               {200 * r_ * capture(5.0)[1]:5.2f}%                               {200 * r_ * capture(10.0)[1]:5.2f}%")

    print("\n5. How much data a ripple of that size needs")
    print("   A ripple of fractional size d in the source's power, measured in bands half a ripple period wide over a total")
    print("   bandwidth B, is found at 3 standard deviations with an exposure T of about 2 (3 / d)^2 / (B s), where s is the share of the")
    print("   measured power that comes from the source and not from counting noise.")
    for d, band, share in ((0.10, 20.0, 0.9), (0.03, 20.0, 0.9), (0.01, 20.0, 0.9), (0.01, 100.0, 0.3)):
        t = 2 * (3 / d) ** 2 / (band * share**2)
        print(f"   d = {100 * d:.0f}%, B = {band:.0f} Hz, source share {share}: about {t:.0f} s")
    (HERE / "returned_light.json").write_text(json.dumps(out, indent=1))
