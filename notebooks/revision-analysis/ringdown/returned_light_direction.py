"""Where the light returned by the films goes.  Correction of 2026-10-11 to returned_light.py.

returned_light.py took the hole to be a retro-reflector: "every infalling ray is radial for an observer at rest, so
it is turned straight back and retraces its path".  The first half is right and the second does not follow.  A film
is a uniform sheet (LIGHT_AND_SOURCES.md section 3), so it cannot change a ray's angular momentum L.  For a ray to
retrace its path L would have to change sign.  The ray leaves with the L it came with: it goes on round the hole in
the same sense.  Seen by the observer at rest the difference between the two is an angle of order the lapse, 10^-40;
by the time the ray is back at large radius it is the whole of L.

No spin, units GM/c^2 = 1.  A ray of impact parameter b sweeps the azimuth

    phi(b; u1, u2) = integral of b du / sqrt(1 - b^2 u^2 (1 - 2u)),      u = 1/r,

so light sent in from a source at radius r_s leaves, after its return at the horizon, at azimuth
Phi(b) = phi(b; 1/r_s, 1/2) + phi(b; 0, 1/2) from the source's own direction.  A retro-reflector would give Phi = 0.

What an observer then receives from a compact source depends on the angle chi, seen from the hole, between the
observer and the source:

  - Rays that leave after a whole turn (Phi = 2 pi, near b = 4.5) all cross the line through the source, whatever
    their orientation round it.  Close to that line the copy grows as 1 / sin(chi): a glory.  Within 10 degrees of it
    the copy averages about R for a source at 5; exactly on it, the nearly radial rays alone give R / (r_s - 1)^2.
  - Away from the line the copy is between 0.2 R and 0.4 R for a source at 5, in every direction.  It is not zero for
    a source "outside the cone as seen by the observer", as returned_light.py had it.
  - Averaged over all observers it is R times the captured fraction, so the rows for a source spread round the hole
    are unchanged.

Run with:  uv run python returned_light_direction.py
"""

import json
from pathlib import Path

import numpy as np

from returned_light import capture, returned_fraction

HERE = Path(__file__).parent
NODES, WEIGHTS = np.polynomial.legendre.leggauss(240)
B_CRIT = 3 * np.sqrt(3)


def sweep(b, u1, u2):
    """Azimuth swept between u1 and u2 by rays with no turning point there (b an array)."""
    b = np.atleast_1d(b)[:, None]
    u = 0.5 * (u2 + u1) + 0.5 * (u2 - u1) * NODES[None, :]
    return np.sum(WEIGHTS * b / np.sqrt(1 - b * b * u * u * (1 - 2 * u)), axis=1) * 0.5 * (u2 - u1)


def sweep_to_turn(b, u1):
    """Azimuth swept from u1 to the turning point (b an array, b > B_CRIT)."""
    b = np.atleast_1d(b)
    up = 1 / b                                                   # Newton for the smallest root of 1 - b^2 u^2 (1 - 2u)
    for _ in range(60):
        up = up - (1 - b * b * up * up * (1 - 2 * up)) / (-2 * b * b * up * (1 - 3 * up))
    w_max = np.sqrt(np.clip(1 - u1 / up, 0, None))
    w = 0.5 * w_max[:, None] * (1 + NODES[None, :])
    u = up[:, None] * (1 - w * w)
    val = 2 * up[:, None] * w * b[:, None] / np.sqrt(np.clip(1 - b[:, None] ** 2 * u * u * (1 - 2 * u), 1e-300, None))
    return np.sum(WEIGHTS * val, axis=1) * 0.5 * w_max


def in_chunks(func, b, *args, size=4000):
    return np.concatenate([func(b[i:i + size], *args) for i in range(0, len(b), size)]) if len(b) else np.zeros(0)


def directions(r_s, n=120000):
    """Exit angle chi (from the source's direction) of light emitted evenly in all directions by a source at rest at r_s.

    Returns (chi of the returned rays, chi of the direct rays), each ray carrying the same solid angle of emission.
    """
    mu = -1 + 2 * (np.arange(n) + 0.5) / n                       # cosine of the angle from the outward radial direction
    b = r_s * np.sqrt(1 - mu * mu) / np.sqrt(1 - 2 / r_s)
    out, caught = mu >= 0, (mu < 0) & (b < B_CRIT)
    turn = (mu < 0) & (b >= B_CRIT)
    phi = np.empty(n)
    phi[out] = in_chunks(sweep, b[out], 0.0, 1 / r_s)
    phi[caught] = in_chunks(sweep, b[caught], 1 / r_s, 0.5) + in_chunks(sweep, b[caught], 0.0, 0.5)
    phi[turn] = in_chunks(sweep_to_turn, b[turn], 1 / r_s) + in_chunks(sweep_to_turn, b[turn], 0.0)
    chi = np.arccos(np.cos(phi))
    return chi[caught], chi[~caught], phi[caught], b[caught]


if __name__ == "__main__":
    out = {}
    print("1. Azimuth at which a returned ray leaves, source far away (0 deg: back the way it came; 180 deg: straight on)")
    bs = np.array([0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 4.5, 5.0])
    turn = np.degrees(2 * sweep(bs, 0.0, 0.5))
    print("   b:        " + ", ".join(f"{v:7.2f}" for v in bs))
    print("   azimuth:  " + ", ".join(f"{v % 360:7.1f}" for v in turn) + "   (whole turns: " + ", ".join(f"{int(v // 360)}" for v in turn) + ")")
    out["exit_azimuth_deg"] = dict(zip(map(str, bs), turn.tolist()))

    print("\n2. Strength of the returned copy relative to the direct light, f / R, for a compact source at rest at r_s,")
    print("   against the angle between observer and source seen from the hole")
    edges = np.radians([0, 5, 10, 20, 35, 60, 90, 120, 150, 170, 180])
    print("   r_s      " + "".join(f"{np.degrees(lo):4.0f}-{np.degrees(hi):<4.0f}" for lo, hi in zip(edges[:-1], edges[1:])) + "  deg   all (cone)       22-32 deg")
    at27 = {}
    for r_s in (4.0, 5.0, 6.0, 8.0, 10.0, 20.0):
        ret, direct, _, _ = directions(r_s)
        row = np.histogram(ret, edges)[0] / np.maximum(np.histogram(direct, edges)[0], 1)
        frac = len(ret) / (len(ret) + len(direct))
        near = lambda c: np.sum((c > np.radians(22)) & (c < np.radians(32)))
        at27[r_s] = near(ret) / near(direct)
        out[str(r_s)] = {"f_over_R_by_angle": row.tolist(), "bin_edges_deg": np.degrees(edges).tolist(), "captured_fraction": frac, "f_over_R_22_32_deg": at27[r_s]}
        print(f"   {r_s:4.1f}    " + "".join(f"{v:9.3f}" for v in row) + f"        {frac:.3f} ({capture(r_s)[1]:.3f})     {at27[r_s]:.3f}")
    small = np.array([0.01])
    for r_s in (5.0, 10.0):
        ratio = (sweep(small, 0.0, 1 / r_s) / (sweep(small, 1 / r_s, 0.5) + sweep(small, 0.0, 0.5))) ** 2
        print(f"   r_s = {r_s}: the nearly radial rays alone, exactly on the line: f / R = {ratio[0]:.5f} (1 / (r_s - 1)^2 = {1 / (r_s - 1) ** 2:.5f})")

    print("\n3. What the Cyg X-1 limit (copy below 0.72% of the direct light) then says.  Cyg X-1 is seen 27 degrees from its axis.")
    grid = np.linspace(0.05, 3.0, 60)
    rr = np.array([returned_fraction(y) for y in grid])
    for label, f in (("compact, on the axis at 5 GM/c^2, seen at 27 deg", at27[5.0]), ("the same at 10 GM/c^2", at27[10.0]),
                     ("spread round the hole at 5 GM/c^2 (unchanged)", capture(5.0)[1]), ("spread round the hole at 10 GM/c^2 (unchanged)", capture(10.0)[1]),
                     ("as first written: compact in the cone, f = R", 1.0)):
        r_lim = 0.0072 / f
        y_lim = float(np.interp(r_lim, rr, grid)) if r_lim < rr[-1] else None
        out[label] = {"f_over_R": f, "R_limit": r_lim, "y0_limit": y_lim}
        print(f"   {label:52s} f = {f:.3f} R;  R below {100 * r_lim:5.1f}%;  y0 below " + ("no limit" if y_lim is None else f"{y_lim:.2f}"))
    print(f"   the cells law returns 1.14%: a copy of {1.14 * at27[5.0]:.2f}% for a compact source on the axis at 5 GM/c^2 and {1.14 * at27[10.0]:.2f}% at 10, against the limit of 0.72%")
    (HERE / "returned_light_direction.json").write_text(json.dumps(out, indent=1))
