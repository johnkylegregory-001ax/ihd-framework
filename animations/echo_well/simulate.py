"""A wave falling into the well and coming back as echoes: time-domain solution with the film stack.

    psi_tt - psi_xx + V(x) psi + sum_j y_j delta(x - x_j) psi_t = 0

x is the tortoise coordinate (G = c = M = 1), V the l = 2 Zerilli potential of a non-spinning hole.
Films sit at whole bits of blueshift counted up from a floor one Planck length above the horizon, with
strengths halving inward (LEAF_FILM_STACK.md section 13; band top with hbar, Revision 16.1).  The floor absorbs.

The film strength is set to y0 = 0.5 so that the echoes can be seen.  The searches limit y0 to below about 0.1 to 0.5.

Run with:  uv run python simulate.py
"""

import sys
from pathlib import Path

import numpy as np
from scipy.special import lambertw

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[1] / "notebooks" / "revision-analysis" / "ringdown"))
from film_depth import L_BAND_HBAR, bit_depth, floor_bit, stack_from_floor   # noqa: E402

MASS, REDSHIFT, Y0 = 62.7, 0.09, 0.5
DX, DT, T_END, SAVE_EVERY, KEEP_EVERY = 0.04, 0.02, 1080.0, 1.5, 6
X_MAX, X_OBS, X_START, SIGMA = 300.0, 200.0, 40.0, 1.5

n_out, n_films, _ = stack_from_floor(0.0, MASS, REDSHIFT, L_BAND_HBAR)
bits = n_out + np.arange(n_films)
x_films = -np.array([bit_depth(0.0, b) for b in bits])
y_films = Y0 * 0.5 ** np.arange(n_films)
x_floor = -bit_depth(0.0, floor_bit(0.0, MASS))
x = np.arange(x_floor - 2 * DX, X_MAX + DX, DX)

r = 2 * (1 + np.real(lambertw(np.exp(np.clip(x / 2 - 1, -700, 700)))))
lam, f = 2.0, 1 - 2 / r
v = f * (2 * lam**2 * (lam + 1) * r**3 + 6 * lam**2 * r**2 + 18 * lam * r + 18) / (r**3 * (lam * r + 3) ** 2)
v[x < -60] = 0.0

i_film = np.rint((x_films - x[0]) / DX).astype(int)
g = np.zeros_like(x)
np.add.at(g, i_film, y_films / DX)
plus, minus = 1 + 0.5 * g * DT, 1 - 0.5 * g * DT

pulse = lambda s: np.exp(-0.5 * (s / SIGMA) ** 2)
prev, cur = pulse(x - X_START - DT), pulse(x - X_START)          # moving toward smaller x
mur = (DT - DX) / (DT + DX)
steps, every = int(T_END / DT), int(round(SAVE_EVERY / DT))
frames, times, obs = [], [], []
i_obs = int(np.argmin(np.abs(x - X_OBS)))
for n in range(steps):
    nxt = np.empty_like(cur)
    nxt[1:-1] = (2 * cur[1:-1] - minus[1:-1] * prev[1:-1]
                 + DT**2 * ((cur[2:] - 2 * cur[1:-1] + cur[:-2]) / DX**2 - v[1:-1] * cur[1:-1])) / plus[1:-1]
    nxt[0] = cur[1] + mur * (nxt[1] - cur[0])
    nxt[-1] = cur[-2] + mur * (nxt[-2] - cur[-1])
    prev, cur = cur, nxt
    obs.append(cur[i_obs])
    if n % every == 0:
        frames.append(cur[::KEEP_EVERY].astype(np.float32))
        times.append((n + 1) * DT)
obs = np.array(obs, dtype=np.float32)
np.savez_compressed(HERE / "echo_well.npz", x=x[::KEEP_EVERY], t=np.array(times), psi=np.array(frames), v=v[::KEEP_EVERY], obs=obs,
                    t_obs=DT * (1 + np.arange(steps)), x_films=x_films, y_films=y_films, bits=bits, x_floor=x_floor, x_obs=X_OBS,
                    mass=MASS, y0=Y0)
t_obs = DT * (1 + np.arange(steps))
direct = np.abs(obs[t_obs < 500]).max()
echo = np.abs(obs[t_obs > 700]).max()
print(f"{n_films} films from {bits[0]:.2f} to {bits[-1]:.2f} bits; depths {-x_films[0]:.2f} to {-x_films[-1]:.2f}; floor at {-x_floor:.2f} GM/c^3")
print(f"grid {len(x)} points, {steps} steps, {len(frames)} frames; direct signal peak {direct:.4f}, largest echo {echo:.5f} ({echo / direct:.4f} of it)")
print(f"first echo expected at the observer at t = {X_START + 2 * -x_films[0] + X_OBS:.1f}; largest late value at t = {t_obs[t_obs > 700][np.argmax(np.abs(obs[t_obs > 700]))]:.1f}")
