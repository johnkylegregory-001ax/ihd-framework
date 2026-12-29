"""Prepare the merger film's data from the simulation SXS:BBH:0389 (equal masses, no spin), scaled to GW250114.

Writes merger.npz: for each frame, the positions and areal radii of the horizons, the count of bits on them, and the
(2,2) strain for the wave pattern.  Times are the simulation's own labels, in units of the total mass, from the strain peak.

Run with:  uv run python prepare.py
"""

import sys
from pathlib import Path

import numpy as np
import sxs

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[1] / "notebooks" / "revision-analysis" / "ringdown"))
from film_depth import GM_SUN_OVER_C2, GM_SUN_OVER_C3, L_BAND_HBAR, PLANCK_LENGTH, stack_from_floor   # noqa: E402

REMNANT_SOLAR, REDSHIFT = 62.7, 0.09
sim = sxs.load("SXS:BBH:0389", progress=False)
m_rem, chi_rem = float(sim.metadata["remnant_mass"]), float(sim.metadata["remnant_dimensionless_spin"][2])
unit_solar = REMNANT_SOLAR / m_rem                                   # one unit of simulation mass, in solar masses
h = sim.h
t_w, h22 = np.asarray(h.t), np.asarray(h[:, h.index(2, 2)])
t_peak = t_w[np.argmax(np.abs(h22))]

frames = np.concatenate([np.linspace(-600.0, -60.0, 200, endpoint=False), np.linspace(-60.0, 90.0, 190, endpoint=False), np.full(30, 90.0)])
arr = lambda q: np.asarray(q, dtype=float)
bits_of = lambda m_irr: 16 * np.pi * (m_irr * unit_solar * GM_SUN_OVER_C2) ** 2 / (4 * PLANCK_LENGTH**2 * np.log(2))
out = {"t": frames, "unit_ms": unit_solar * GM_SUN_OVER_C3 * 1e3, "unit_km": unit_solar * GM_SUN_OVER_C2 / 1e3}
for name in "ABC":
    hz = getattr(sim.horizons, name)
    tt, pos, mass = arr(hz.time) - t_peak, arr(hz.coord_center_inertial), arr(hz.areal_mass).reshape(-1)
    alive = (frames >= tt[0]) & (frames <= tt[-1])
    out[f"alive_{name}"] = alive
    out[f"pos_{name}"] = np.stack([np.interp(frames, tt, pos[:, k]) for k in range(3)], axis=1)
    out[f"radius_{name}"] = 2 * np.interp(frames, tt, mass)
    out[f"bits_{name}"] = bits_of(np.interp(frames, tt, mass))
    print(f"horizon {name}: t from {tt[0]:.1f} to {tt[-1]:.1f}; areal mass {mass[0]:.4f} to {mass[-1]:.4f}; bits {bits_of(mass[0]):.3e} to {bits_of(mass[-1]):.3e}")
t_form = arr(sim.horizons.C.time)[0] - t_peak
fine = np.arange(-720.0, 100.0, 0.25)
out["t_fine"], out["h22_fine"] = fine, np.interp(fine, t_w - t_peak, h22.real) + 1j * np.interp(fine, t_w - t_peak, h22.imag)
out["t_form"], out["chi_rem"], out["m_rem"] = t_form, chi_rem, m_rem
m1 = float(arr(sim.horizons.A.christodoulou_mass).reshape(-1)[0]) * unit_solar
films_before = stack_from_floor(0.0, m1, REDSHIFT, L_BAND_HBAR)[1]
films_after = stack_from_floor(round(chi_rem, 2), REMNANT_SOLAR, REDSHIFT, L_BAND_HBAR)[1]
out["films_before"], out["films_after"], out["m1_solar"] = films_before, films_after, m1
np.savez(HERE / "merger.npz", **out)
before = out["bits_A"][0] + out["bits_B"][0]
after = bits_of(arr(sim.horizons.C.areal_mass).reshape(-1)[-1])
print(f"unit: {unit_solar:.3f} solar masses = {out['unit_ms']:.4f} ms = {out['unit_km']:.2f} km; each hole {m1:.2f} solar masses; common horizon forms at {t_form:.2f}")
print(f"bits before {before:.4e}, after {after:.4e}, written {after - before:.4e}; films {films_before} + {films_before} -> {films_after}; peak |h22| = {np.abs(h22).max():.4f}")
