"""Paint shadow_map.npz (from trace.py): the remnant against a painted sky, and the light the film stack would return.

The camera circles the spin axis.  The hole and the sky do not change, so one traced map serves every frame:
moving the camera in azimuth only shifts the sky's azimuth.

Returned light (the model's addition).  Each film returns a share of the light that reaches it and passes the
rest (LIGHT_AND_SOURCES.md section 3); film j, strength y_j = y0 / 2^(j-1), returns

    W_j = (y_j / (2 + y_j))^2  x  product over i < j of (2 / (2 + y_i))^4

of the light falling in.  Its copy of the sky is turned about the spin axis by Omega_H times the time the light
spends below, which grows by 2 ln 2 x Omega_H / kappa for each film further down.

Run with:  uv run python render.py            (stills and kerr_shadow.mp4)
           uv run python render.py still      (stills only)
"""

import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parents[1] / "analysis" / "ringdown"))
from film_depth import L_BAND_HBAR, stack_from_floor  # noqa: E402

FFMPEG = "/path/to/ihd-wrk/miniforge3/envs/ihd-paraview/bin/ffmpeg"
INK, DIM, GOLD_TXT = "#e8ecf4", "#aab3c7", "#ffd27a"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})
MASS, REDSHIFT, Y0, N_COPIES, GAIN = 62.7, 0.09, 0.3, 5, 30.0
FPS, SECONDS, TURN_RATE = 30, 24.0, 6.0          # camera azimuth, degrees per second
T_RING = 6.5                                      # when the gold star is straight behind the hole

d = np.load(HERE / "shadow_map.npz")
a, r_cam, th_cam, x_max = float(d["a"]), float(d["r_cam"]), float(d["th_cam"]), float(d["x_max"])
W, H, S = int(d["width"]), int(d["height"]), int(d["samples"])
kind = d["kind"]
m0, m1 = kind == 0, kind == 1
th1, ph1 = d["th1"][m0].astype(float), d["ph1"][m0].astype(float)
th2, ph2, th_h = d["th2"][m1].astype(float), d["ph2"][m1].astype(float), d["th_h"][m1].astype(float)

rp, rm = 1 + np.sqrt(1 - a * a), 1 - np.sqrt(1 - a * a)
kappa, om_h = (rp - rm) / (4 * rp), a / (2 * rp)
n_out, n_films, _ = stack_from_floor(a, MASS, REDSHIFT, L_BAND_HBAR)
turn = lambda off: 2 * a / (rp - rm) * (np.log(rp - rm) - np.log(off))
sig_h = rp * rp + (a * np.cos(th_h)) ** 2
y = Y0 / 2.0 ** np.arange(N_COPIES)
weights = (y / (2 + y)) ** 2 * np.concatenate([[1.0], np.cumprod((2 / (2 + y[:-1])) ** 4)])
# film j lies where the lapse is 2^-(n_out + j): r - r_+ = 4^-n x 2 r_+ / (r_+ - r_-) at the pole, and in proportion to 1 / Sigma_+ elsewhere
turns = [turn(4.0 ** -(n_out + j) * 2 * rp / (rp - rm) * 2 * rp / sig_h) - turn(float(d["r_c_off"])) for j in range(N_COPIES)]
STEP_TURN = np.degrees(2 * np.log(2) * om_h / kappa)

QUAD = np.array([[0.09, 0.20, 0.40], [0.26, 0.13, 0.40], [0.07, 0.30, 0.30], [0.38, 0.21, 0.10]])
LINE = np.clip(QUAD * 2.6 + 0.08, 0, 1)
GOLD, CYAN, ROSE, WHITE = np.array([1.0, 0.80, 0.42]), np.array([0.45, 0.85, 1.0]), np.array([1.0, 0.55, 0.75]), np.array([0.95, 0.96, 1.0])
PHI_STAR = np.radians(TURN_RATE * T_RING + 180.0)
DISCS = ((np.pi - th_cam, PHI_STAR, 1.0, GOLD), (np.radians(58), PHI_STAR + np.radians(38), 1.6, CYAN),
         (np.radians(143), PHI_STAR - np.radians(55), 1.6, ROSE), (np.radians(24), PHI_STAR + np.radians(150), 1.4, WHITE),
         (np.radians(96), PHI_STAR + np.radians(118), 1.3, CYAN), (np.radians(75), PHI_STAR - np.radians(125), 1.3, GOLD))
NC, NP = 120, 240
_rng = np.random.default_rng(11)
STAR_ON = _rng.random((NC, NP)) < 0.22
STAR_U, STAR_V = _rng.uniform(0.22, 0.78, (NC, NP)), _rng.uniform(0.22, 0.78, (NC, NP))
STAR_B = _rng.uniform(0.35, 1.0, (NC, NP)) * STAR_ON
STAR_W = np.radians(_rng.uniform(0.09, 0.15, (NC, NP)))


def sky(th, ph):
    """Colour of the painted sky in the direction (th, ph): 15-degree squares in four hues, grid lines, the equator, discs, small stars."""
    ph = np.mod(ph, 2 * np.pi)
    td, pd = np.degrees(th), np.degrees(ph)
    quad = (pd // 30).astype(int) % 4
    shade = np.where((td // 15 + pd // 15) % 2 == 0, 1.0, 0.58) * np.where(td < 90, 1.12, 0.90)
    col = QUAD[quad] * shade[:, None]
    s = np.sin(th)
    d_t = np.abs((td + 7.5) % 15 - 7.5)
    d_p = np.abs((pd + 7.5) % 15 - 7.5) * s
    line = np.maximum(np.exp(-(d_t / 0.13) ** 2), np.exp(-(d_p / 0.13) ** 2))
    col += (0.75 * line)[:, None] * (LINE[quad] - col)
    col += np.exp(-((td - 90) / 0.28) ** 2)[:, None] * (GOLD - col)
    c = np.cos(th)
    for t0, p0, rad, colour in DISCS:
        ang = np.degrees(np.arccos(np.clip(c * np.cos(t0) + s * np.sin(t0) * np.cos(ph - p0), -1, 1)))
        near = ang < 4 * rad
        if near.any():
            core = np.clip((rad - ang[near]) / 0.3, 0, 1)
            glow = 0.35 * np.exp(-(ang[near] / (1.5 * rad)) ** 2)
            col[near] += np.maximum(core, glow)[:, None] * (1.25 * colour - col[near])
    ci = np.clip(((c + 1) * 0.5 * NC).astype(int), 0, NC - 1)
    pj = np.clip((ph / (2 * np.pi) * NP).astype(int), 0, NP - 1)
    th_s = np.arccos(np.clip(-1 + 2 * (ci + STAR_U[ci, pj]) / NC, -1, 1))
    ph_s = 2 * np.pi * (pj + STAR_V[ci, pj]) / NP
    dist2 = (th - th_s) ** 2 + (s * (ph - ph_s)) ** 2
    col += (STAR_B[ci, pj] * np.exp(-dist2 / STAR_W[ci, pj] ** 2))[:, None] * (WHITE - col)
    return col


def picture(delta, strength=0.0, gain=1.0):
    """The camera's picture with the camera at azimuth delta (radians); strength switches the returned light on."""
    img = np.zeros(kind.shape + (3,))
    img[m0] = sky(th1, ph1 + delta)
    if strength > 0:
        img[m1] = strength * gain * sum(w * sky(th2, ph2 - t + delta) for w, t in zip(weights, turns))
    img = img.reshape(H, S, W, S, 3).mean(axis=(1, 3))
    rows = np.arange(H)[:, None, None] * 720.0 / H                 # the darkened bands behind the text, laid out for 720 rows
    img *= 1 - 0.62 * np.clip((86 - rows) / 60, 0, 1) - 0.62 * np.clip((rows - (720 - 78)) / 50, 0, 1)
    return np.clip(img, 0, 1)


ease = lambda v: 0.5 - 0.5 * np.cos(np.pi * np.clip(v, 0.0, 1.0))
STAGES = ((0.0, "light from the sky is bent round the hole"),
          (3.0, "rays traced back from inside this edge end on the horizon: the shadow"),
          (5.4, "a star passing behind the hole is drawn into a ring"),
          (9.5, "in general relativity the shadow is black"),
          (12.0, "in the model the films return part of the light that falls in"),
          (14.3, f"here {100 * weights.sum():.0f}% of it: the whole sky, faint, inside the shadow"),
          (16.5, f"the same, brightened {GAIN:.0f} times"),
          (20.0, f"each film further down adds a fainter copy, turned {STEP_TURN:.0f}° further round the spin axis"))
PX = lambda x: (x / x_max + 1) * 0.5 * W
PY = lambda y_: (1 - y_ / (x_max * H / W)) * 0.5 * H


def frame(t, path):
    strength = float(ease((t - 12.0) / 1.2))
    gain = 1.0 + (GAIN - 1.0) * float(ease((t - 16.5) / 1.2))
    img = picture(np.radians(TURN_RATE * t), strength, gain)
    fig = plt.figure(figsize=(12.8, 7.2), dpi=W / 12.8)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, extent=(0, W, H, 0), interpolation="nearest")
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    rim_alpha = float(ease((t - 3.0) / 0.6) * (1 - ease((t - 5.2) / 0.6)))
    if rim_alpha > 0:
        ax.plot(PX(d["rim_x"]), PY(d["rim_y"]), color="white", lw=1.2, ls=(0, (5, 4)), alpha=0.9 * rim_alpha)
        ax.text(PX(d["rim_x"].max()) + 14 * W / 1280, H / 2, "edge in closed form,\nfrom the orbits of\ntrapped light", color=INK, fontsize=10.5, va="center", alpha=rim_alpha)
    fig.text(0.03, 0.935, "What a camera would see", fontsize=17, weight="bold")
    fig.text(0.97, 0.938, [s_ for t0, s_ in STAGES if t >= t0][-1], fontsize=13, ha="right", color=GOLD_TXT if t >= 12.0 else INK)
    fig.text(0.03, 0.045, f"The remnant of GW250114, spin {a}.  Camera {r_cam:.0f} GM/c² away (2,800 km), {np.degrees(th_cam):.0f}° from the spin axis, circling it.", fontsize=10.5, color=INK)
    if t < 12.0:
        fig.text(0.03, 0.018, "The sky is painted: squares of 15° in four hues, a gold equator, a few stars.  Rays traced through the Kerr geometry; brightness and colour are not shifted.",
                 fontsize=9.3, color=DIM)
    else:
        fig.text(0.03, 0.018, f"Returned light: each film a uniform sheet at fixed height, turning with the horizon; halving law, y₀ = {Y0}.  The echo searches allow 0.5% to 5% returned.",
                 fontsize=9.3, color=GOLD_TXT, alpha=max(strength, 0.05))
    fig.savefig(path, dpi=W / 12.8)
    plt.close(fig)


def _job(i):
    path = HERE / "frames" / f"f{i:04d}.png"
    if not path.exists():
        frame(i / FPS, path)
    return i


if __name__ == "__main__":
    print(f"outermost film at {n_out:.2f} bits, {n_films} films; shares returned by the first {N_COPIES} films: "
          + ", ".join(f"{100 * w:.3f}%" for w in weights) + f" (sum {100 * weights.sum():.2f}%); turn per film {STEP_TURN:.2f} deg;"
          f" turn of the outermost film's copy, at the equator, {np.degrees(turn(4.0 ** -n_out * 2 * rp / (rp - rm) * 2 * rp / rp**2)) % 360:.1f} deg modulo 360")
    frame(T_RING, HERE / "kerr_shadow.png")
    frame(19.0, HERE / "kerr_shadow_returned.png")
    if "still" not in sys.argv:
        (HERE / "frames").mkdir(exist_ok=True)
        n = int(FPS * SECONDS)
        with Pool(3 if W > 1500 else 7) as pool:
            for i in pool.imap_unordered(_job, range(n), chunksize=4):
                if i % 60 == 0:
                    print("frame", i, flush=True)
        subprocess.run([FFMPEG, "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", str(HERE / "frames" / "f%04d.png"), "-c:v", "libx264",
                        "-pix_fmt", "yuv420p", "-crf", "18", str(HERE / "kerr_shadow.mp4")], check=True)
        print(f"wrote kerr_shadow.mp4 ({n} frames, {SECONDS:.0f} s)")
