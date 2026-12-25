"""Blender scene: the spinning remnant of GW250114 (62.7 solar masses, spin 0.68).

Drawn to scale in units of GM/c^2 (92.6 km): the horizon, the ergosphere, and five orbits of trapped light computed in
orbits.py.  Lengths use the oblate coordinates in which the hole's geometry is usually written
(x = sqrt(r^2 + a^2) sin(theta) cos(phi), z = r cos(theta)).

The horizon turns 101 times a second; here it is slowed 675 times, and the light moves at the matching slowed rate.
Brightness on the horizon follows the share of angular momentum each latitude carries.  The stripes only make the
turning visible.  The film stack and the floor lie within 1e-26 m of this surface and cannot be drawn at this scale.

Run with:  flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still|anim [CYCLES|EEVEE]
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/kerr_remnant"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
import kit                                                    # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "CYCLES")
N_FRAMES, T_TOTAL = 300, 48.0                                 # frames, and the span in GM/c^3 they cover
d = np.load(f"{HERE}/orbits.npz")
A, RP, OMEGA_H = float(d["a"]), float(d["r_plus"]), float(d["omega_h"])

kit.reset()
sc = kit.setup(1920, 1080, samples=64 if MODE == "still" else 40, engine=ENGINE)
if MODE == "still":
    sc.render.resolution_x, sc.render.resolution_y = 1920, 1080


def spheroid(radius_of_theta, n_theta=96, n_phi=192):
    th = np.linspace(0, np.pi, n_theta)
    ph = np.linspace(0, 2 * np.pi, n_phi, endpoint=False)
    verts, faces = [], []
    for t in th:
        r = radius_of_theta(t)
        for p in ph:
            verts.append((math.sqrt(r * r + A * A) * math.sin(t) * math.cos(p), math.sqrt(r * r + A * A) * math.sin(t) * math.sin(p), r * math.cos(t)))
    for i in range(n_theta - 1):
        for k in range(n_phi):
            faces.append((i * n_phi + k, i * n_phi + (k + 1) % n_phi, (i + 1) * n_phi + (k + 1) % n_phi, (i + 1) * n_phi + k))
    return verts, faces, th, ph


# --- horizon: brightness = share of angular momentum per latitude; stripes show the turning
verts, faces, th, ph = spheroid(lambda t: RP)
horizon = kit.mesh("horizon", verts, faces, kit.attr_emission("horizon", strength=1.25, use_alpha=False))
w = np.sin(th) ** 2 / (RP**2 + A**2 * np.cos(th) ** 2) ** 2
w /= w.max()
band = np.sin(th) ** 3 / (RP**2 + A**2 * np.cos(th) ** 2) ** 2
near = np.abs(th - np.pi / 2) < math.radians(19)
print(f"share of the angular-momentum weighting within 19 degrees of the equator: {band[near].sum() / band.sum():.3f}")
stripe = np.where((np.floor(ph / (2 * np.pi) * 16) % 2) == 0, 1.0, 0.55)
col = np.zeros((len(th), len(ph), 4), dtype=np.float32)
col[..., 0] = 1.00 * (0.16 + 0.84 * w[:, None]) * stripe[None, :]
col[..., 1] = 0.52 * (0.16 + 0.84 * w[:, None]) * stripe[None, :]
col[..., 2] = 0.10 * (0.16 + 0.84 * w[:, None]) * stripe[None, :]
col[..., 3] = 1.0
kit.colour_layer(horizon).data.foreach_set("color", col.reshape(-1))

# --- ergosphere: the surface inside which nothing can stand still
verts, faces, _, _ = spheroid(lambda t: 1 + math.sqrt(1 - A * A * math.cos(t) ** 2), 64, 128)
kit.mesh("ergosphere", verts, faces, kit.emission("ergo", (0.35, 0.30, 0.95), 0.9, alpha=0.13))
kit.ring("ergo_rim", math.sqrt(4 + A * A), 0.0, (0.55, 0.45, 1.0), 1.6, minor=0.012)

# --- trapped light
colours = [(1.0, 0.42, 0.08), (1.0, 0.75, 0.25), (0.92, 0.95, 1.0), (0.35, 0.80, 1.0), (0.20, 0.45, 1.0)]
orbits = []
for k, colour in enumerate(colours):
    r = float(d["radii"][k])
    t, theta, phi = d[f"t{k}"], d[f"theta{k}"], d[f"phi{k}"]
    rho = math.sqrt(r * r + A * A)
    xyz = np.stack([rho * np.sin(theta) * np.cos(phi), rho * np.sin(theta) * np.sin(phi), r * np.cos(theta)], axis=1)
    keep = t <= 42.0
    kit.polyline(f"orbit_{k}", [tuple(p) for p in xyz[keep][::2]], colour, 1.3, thickness=0.009, alpha=0.7)
    bead = kit.ball(f"photon_{k}", 0.085, colour, 3.2)
    orbits.append((t, xyz, bead))

# --- camera, and labels fixed to it so that they stay put while it moves
cam, target = kit.camera((0, -21, 6), (0, 0, -0.1), lens=42)
DIM, GOLD, VIOLET = (0.62, 0.68, 0.84), (1.0, 0.66, 0.25), (0.66, 0.58, 1.0)


def hud(text, x, y, size=0.105, colour=(0.92, 0.94, 1.0), align="LEFT"):
    ob = kit.label(text, (x, y, -10.0), size=size, colour=colour, align=align, rot=(0, 0, 0))
    ob.parent = cam
    return ob


hud("The remnant of GW250114", -4.1, 2.12, size=0.19)
hud("62.7 solar masses, spin 0.68, drawn to scale", -4.1, 1.90, colour=DIM)
hud("the horizon", -4.1, 1.42, size=0.125, colour=GOLD)
hud("345 km across; 101 turns a second;\nits rim moves at 0.39 of the speed of light", -4.1, 1.24, colour=DIM)
hud("the ergosphere", -4.1, 0.80, size=0.125, colour=VIOLET)
hud("inside it nothing can stand still", -4.1, 0.62, colour=DIM)
hud("trapped light", 4.1, 1.42, size=0.125, align="RIGHT")
hud("circling with the spin, at 2.05 GM/c²", 4.1, 1.24, colour=colours[0], align="RIGHT")
hud("passing over the poles, at 2.77", 4.1, 1.07, colour=colours[2], align="RIGHT")
hud("circling against the spin, at 3.71", 4.1, 0.90, colour=colours[4], align="RIGHT")
hud("The films and the floor lie within 10⁻²⁶ m of the horizon and turn with it.\nBrightness on the horizon: where its angular momentum sits (half within 19° of the equator).", 4.1, -2.02, colour=DIM, align="RIGHT")
clock = hud("", -4.1, -2.14, colour=DIM)


def update(i):
    t = T_TOTAL * i / N_FRAMES
    horizon.rotation_euler = (0, 0, OMEGA_H * t)
    for tt, xyz, bead in orbits:
        j = np.searchsorted(tt, t % tt[-1])
        bead.location = tuple(xyz[min(j, len(xyz) - 1)])
    az = math.radians(-72 + 44 * i / N_FRAMES)
    cam.location = (21.0 * math.cos(az) * math.cos(math.radians(17)), 21.0 * math.sin(az) * math.cos(math.radians(17)), 21.0 * math.sin(math.radians(17)))
    clock.data.body = f"{t * 62.7 * 4.925491e-3:5.2f} ms   (slowed 675 times)"
    bpy.context.view_layer.update()


if MODE == "still":
    update(96)
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/kerr_remnant.blend")
    sc.render.filepath = f"{HERE}/kerr_remnant.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames")
print("done", MODE, ENGINE)
