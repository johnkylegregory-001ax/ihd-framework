"""Blender film: the cutaway of the well of the spinning remnant, with the wave of solve.py running on its wall.

The wave is the l = m = 2 Sasaki-Nakamura function on the remnant of GW250114 (spin 0.68), built frequency by frequency
from Teukolsky's equation with the 30 films of Revision 16.1 inside (see solve.py).  It turns with the hole, so it is
painted with its two lobes round the tube, in the frame that turns with the horizon; there a wave going down and a wave
coming up wind opposite ways.

Scale, as in ../well_wave: the tube's length is depth in bits (first 100 bits drawn short); film strength y0 = 0.5 for
visibility.  The mouth is drawn with the shape it has for a hole without spin; its rings carry the spinning hole's own
radial coordinate.

Run with:  ../run_anim.sh well_spin     or     flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still EEVEE 135
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/well_spin"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
import kit                                                    # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "EEVEE")
d = np.load(f"{HERE}/well_spin.npz")
psi, ts, obs, t_obs = d["psi"], d["t"], d["obs"], d["t_obs"]
ring_bits, n_tube, mouth_r = d["ring_bits"], int(d["n_tube"]), d["mouth_r"]
film_bits, n_floor, n_join = d["film_bits"], float(d["n_floor"]), float(d["n_join"])
unit_ms, m_omega_h, rp, delay = float(d["unit_ms"]), float(d["m_omega_h"]), float(d["rp"]), float(d["delay"])
R_H, R_JOIN = 2.0, 2.02
N_FRAMES = len(ts)

z_bits = lambda n: -6.0 * n / 100.0 if n <= 100 else -6.0 - 0.50 * (n - 100.0)
Z_JOIN = math.sqrt(8 * (R_JOIN - 2))
z_tube = lambda n: Z_JOIN + z_bits(n) - z_bits(n_join)

kit.reset()
sc = kit.setup(1920, 1080, samples=32, engine=ENGINE)
root = bpy.data.objects.new("root", None)
bpy.context.collection.objects.link(root)

# --- the wall: the tube ring by ring in bits, then the mouth by radius (drawn radius 2 r / r_+)
prof = [(R_H, z_tube(n)) for n in ring_bits] + [(2 * r / rp, math.sqrt(8 * (2 * r / rp - 2))) for r in mouth_r]
SEG, GAP = 96, math.radians(118)
phis = np.array([-math.pi / 2 + GAP / 2 + (2 * math.pi - GAP) * k / SEG for k in range(SEG + 1)])
verts = [(r * math.cos(p), r * math.sin(p), z) for r, z in prof for p in phis]
faces = [(i * (SEG + 1) + k, i * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k) for i in range(len(prof) - 1) for k in range(SEG)]
wall = kit.mesh("wall", verts, faces, kit.attr_emission("wall", strength=2.1))
layer = kit.colour_layer(wall)
wall.parent = root

guide_bits = [n_floor] + list(np.arange(130, 100, -5.0)) + list(np.arange(100, 0, -20.0))
gprof = [(R_H, z_tube(n)) for n in guide_bits] + [(r, math.sqrt(8 * (r - 2))) for r in (2.02, 2.2, 2.6, 3.0, 3.6, 4.4, 5.4, 6.2, 7.0)]
gseg = 36
gphis = [-math.pi / 2 + GAP / 2 + (2 * math.pi - GAP) * k / gseg for k in range(gseg + 1)]
gv = [(r * math.cos(p), r * math.sin(p), z) for r, z in gprof for p in gphis]
gf = [(i * (gseg + 1) + k, i * (gseg + 1) + k + 1, (i + 1) * (gseg + 1) + k + 1, (i + 1) * (gseg + 1) + k) for i in range(len(gprof) - 1) for k in range(gseg)]
guide = kit.mesh("guide", gv, gf, kit.emission("guide", (0.16, 0.36, 0.80), 0.7))
guide.modifiers.new("w", "WIREFRAME").thickness = 0.014
guide.parent = root


def disc(name, z, material, radius=R_H * 0.985, seg=128):
    v = [(0, 0, z)] + [(radius * math.cos(2 * math.pi * k / seg), radius * math.sin(2 * math.pi * k / seg), z) for k in range(seg)]
    ob = kit.mesh(name, v, [(0, 1 + k, 1 + (k + 1) % seg) for k in range(seg)], material)
    ob.parent = root
    return ob


disc("floor", z_tube(n_floor), kit.checker_emission("floor", (1.0, 0.60, 0.16), 2.0, 1.0, 24.0))
n_f = len(film_bits)
for j, n in enumerate(film_bits[:-1]):                       # the last of the films is the floor itself
    depth = j / (n_f - 2)
    colour = (0.50 + 0.50 * depth, 0.36 + 0.50 * depth, 1.0 - 0.30 * depth)
    disc(f"film_{j:02d}", z_tube(n), kit.checker_emission(f"film_{j:02d}", colour, 0.7 + 0.6 * depth, 0.42 - 0.34 * (1 - depth) ** 0.0 * depth**0.6, max(1.5, 24.0 / 2 ** ((n_f - 1 - j) / 4.5))))
r_light = 2 * 2.0502 / rp                                     # the orbit of trapped light that turns with the hole
lr = kit.ring("light_ring", r_light, math.sqrt(8 * (r_light - 2)), (1.0, 0.36, 0.06), 3.0, minor=0.06)
lr.parent = root
root.rotation_euler = (0, math.radians(90), 0)

# --- camera and labels
x_left, x_right = z_tube(n_floor), math.sqrt(8 * (7.0 - 2))
cam, target = kit.camera((0.5 * (x_left + x_right) + 1.5, -36.0, 12.0), (0.5 * (x_left + x_right) + 0.6, 0, -1.2), lens=37)
DIM = (0.62, 0.68, 0.84)
stamp = kit.hud(cam, "", -4.65, 2.42, size=0.17)
stage = kit.hud(cam, "", 4.65, 2.44, size=0.15, align="RIGHT")
kit.hud(cam, "the floor, one Planck length\nabove the horizon", -4.65, 1.55, colour=(1.0, 0.66, 0.25))
kit.hud(cam, f"{n_f} films, one per bit of depth", -2.6, 1.72, colour=(0.75, 0.62, 1.0))
kit.hud(cam, "100 bits of fall, drawn short", 0.55, 1.42, colour=DIM)
kit.hud(cam, "the barrier: trapped light\nthat turns with the hole", 2.30, 1.98, colour=(1.0, 0.50, 0.18))
kit.hud(cam, "to the observer", 4.65, 1.30, colour=DIM, align="RIGHT")
kit.hud(cam, "what a distant observer records", -4.65, -1.52, colour=DIM)
kit.hud(cam, "The remnant of GW250114, spin 0.68: the wave with two lobes that turns with the hole, solved frequency by frequency (Teukolsky's equation) with the films of Revision 16.1.\n"
        "Painted in the frame that turns with the horizon; the two colours are the wave's two signs.  Film strength y₀ = 0.5 for visibility; the searches allow at most about 0.1 to 0.5.",
        4.65, -2.44, size=0.074, colour=DIM, align="RIGHT")
echo_tag = kit.hud(cam, "", 0, -1.62, colour=(1.0, 0.82, 0.48), align="CENTER")

trace_cu = bpy.data.curves.new("trace", "CURVE")
trace_cu.dimensions, trace_cu.bevel_depth = "3D", 0.008
trace = bpy.data.objects.new("trace", trace_cu)
bpy.context.collection.objects.link(trace)
trace.data.materials.append(kit.emission("trace", (0.25, 0.80, 1.0), 2.6))
trace.parent = cam
sub = max(1, len(t_obs) // 1500)
tr_t, tr_y = t_obs[::sub], obs.real[::sub] / np.abs(obs).max()
tx = lambda t: -4.65 + 9.3 * t / ts[-1]

t_film, t_back = 60 + 0.5 * delay, 60 + delay
stages = ((0, "a pulse falls toward the spinning remnant"), (70, "part is turned back at the barrier; the rest falls down the well"),
          (t_film - 15, "each film returns a copy, half as strong as the last"), (t_film + 110, "the copies climb back up the well"),
          (t_back - 25, f"they cross the barrier: the echo, {delay * unit_ms:.0f} ms after the first signal"))
base = np.array([0.020, 0.045, 0.110, 0.30], dtype=np.float32)
plus, minus = np.array([0.20, 0.82, 1.00], dtype=np.float32), np.array([0.78, 0.42, 1.00], dtype=np.float32)
lobes = np.exp(2j * phis)[None, :]
buf = np.empty((len(prof), SEG + 1, 4), dtype=np.float32)


def update(i):
    t = float(ts[i])
    s = (psi[i][:, None] * np.exp(1j * m_omega_h * t) * lobes).real / 0.95        # the wave in the frame turning with the horizon
    inten = np.clip(np.abs(s), 0, 1) ** 0.75
    buf[..., :3] = base[:3] + inten[..., None] * np.where(s[..., None] >= 0, plus, minus)
    buf[..., 3] = base[3] + 0.68 * inten
    layer.data.foreach_set("color", buf.reshape(-1))
    wall.data.update()
    stamp.data.body = f"t = {t:4.0f} GM/c³  =  {t * unit_ms:5.1f} ms"
    stage.data.body = [s_ for t0, s_ in stages if t >= t0][-1]
    echo_tag.data.body = "the echo" if t > t_back + 105 else ""
    echo_tag.location.x = tx(t_back + 150)
    m = tr_t <= t
    trace_cu.splines.clear()
    if m.sum() > 1:
        sp = trace_cu.splines.new("POLY")
        sp.points.add(int(m.sum()) - 1)
        sp.points.foreach_set("co", np.stack([tx(tr_t[m]), -2.00 + 0.36 * tr_y[m], np.full(m.sum(), -10.0), np.ones(m.sum())], axis=1).reshape(-1))
    bpy.context.view_layer.update()


if MODE == "still":
    update(int(ARGS[2]) if len(ARGS) > 2 else 135)
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/well_spin.blend")
    sc.render.filepath = f"{HERE}/well_spin_poster.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames")
print("done", MODE, ENGINE, len(prof), "rings", N_FRAMES, "frames")
