"""Blender film: the cutaway of the well with the solver's wave running on its wall.

The wave is the time-domain solution stored in ../echo_well/echo_well.npz (see ../echo_well/simulate.py): a pulse
falls in, rings off the barrier, descends 106 bits, is copied back by 29 films, and climbs out as the echo.

Scale, as in ../well_anatomy: Flamm's paraboloid above the barrier is the true embedding; the tube's length is depth in
bits (first 100 bits drawn short, last 34 enlarged); film strength y0 = 0.5 for visibility; no spin.
The well lies on its side, floor at the left and the observer to the right, as in the flat film.

Run with:  ../run_anim.sh well_wave     or     flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/well_wave"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
import kit                                                    # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "EEVEE")
d = np.load("/path/to/ihd-wrk/Projects/IHD/visuals/echo_well/echo_well.npz")
xs, ts, psi, obs, t_obs = d["x"], d["t"], d["psi"], d["obs"], d["t_obs"]
x_films, bits, x_floor = d["x_films"], d["bits"], float(d["x_floor"])
STEP_BITS = math.log(2) / 0.25
R_H, R_JOIN, R_TOP, STRIDE = 2.0, 2.02, 7.0, 2
N_FRAMES = len(ts)
unit_ms = float(d["mass"]) * 4.925491e-3

bit_of_x = lambda x: (2.0 - x) / STEP_BITS
z_bits = lambda n: -6.0 * n / 100.0 if n <= 100 else -6.0 - 0.50 * (n - 100.0)
N_JOIN = -0.5 * math.log2(1 - 2 / R_JOIN)
Z_JOIN = math.sqrt(8 * (R_JOIN - 2))
z_tube = lambda n: Z_JOIN + z_bits(n) - z_bits(N_JOIN)
tort = lambda r: r + 2 * math.log(r / 2 - 1)

kit.reset()
sc = kit.setup(1920, 1080, samples=32, engine=ENGINE)
root = bpy.data.objects.new("root", None)
bpy.context.collection.objects.link(root)

# --- profile of the wall, each ring tagged with its tortoise coordinate
n_floor = bit_of_x(x_floor)
ring_bits = np.concatenate([np.arange(n_floor, 100.0, -0.04), np.arange(100.0, N_JOIN, -0.33)])
prof = [(R_H, z_tube(n), 2.0 - n * STEP_BITS) for n in ring_bits]
prof += [(r, math.sqrt(8 * (r - 2)), tort(r)) for r in np.geomspace(R_JOIN, R_TOP, 70)]
ring_x = np.array([p[2] for p in prof])
SEG, GAP = 72, math.radians(118)
phis = [-math.pi / 2 + GAP / 2 + (2 * math.pi - GAP) * k / SEG for k in range(SEG + 1)]
verts = [(r * math.cos(p), r * math.sin(p), z) for r, z, _ in prof for p in phis]
faces = [(i * (SEG + 1) + k, i * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k) for i in range(len(prof) - 1) for k in range(SEG)]
wall = kit.mesh("wall", verts, faces, kit.attr_emission("wall", strength=2.6))
layer = kit.colour_layer(wall)
wall.parent = root

# sparse guide lines so the shape reads
guide_bits = [n_floor] + list(np.arange(130, 100, -5.0)) + list(np.arange(100, 0, -20.0))
gprof = [(R_H, z_tube(n)) for n in guide_bits] + [(r, math.sqrt(8 * (r - 2))) for r in (2.02, 2.2, 2.6, 3.0, 3.6, 4.4, 5.4, 6.2, 7.0)]
gseg = 36
gphis = [-math.pi / 2 + GAP / 2 + (2 * math.pi - GAP) * k / gseg for k in range(gseg + 1)]
gv = [(r * math.cos(p), r * math.sin(p), z) for r, z in gprof for p in gphis]
gf = [(i * (gseg + 1) + k, i * (gseg + 1) + k + 1, (i + 1) * (gseg + 1) + k + 1, (i + 1) * (gseg + 1) + k) for i in range(len(gprof) - 1) for k in range(gseg)]
guide = kit.mesh("guide", gv, gf, kit.emission("guide", (0.16, 0.36, 0.80), 0.8))
guide.modifiers.new("w", "WIREFRAME").thickness = 0.016
guide.parent = root


def disc(name, z, material, radius=R_H * 0.985, seg=128):
    v = [(0, 0, z)] + [(radius * math.cos(2 * math.pi * k / seg), radius * math.sin(2 * math.pi * k / seg), z) for k in range(seg)]
    ob = kit.mesh(name, v, [(0, 1 + k, 1 + (k + 1) % seg) for k in range(seg)], material)
    ob.parent = root
    return ob


disc("floor", z_tube(n_floor), kit.checker_emission("floor", (1.0, 0.60, 0.16), 2.0, 1.0, 24.0))
for j in range(1, len(bits)):
    depth = j / (len(bits) - 1)
    colour = (1.0 - 0.50 * depth, 0.86 - 0.50 * depth, 0.70 + 0.30 * depth)
    disc(f"film_{j:02d}", z_tube(n_floor - j), kit.checker_emission(f"film_{j:02d}", colour, 1.3 - 0.6 * depth, 0.08 + 0.34 * depth**1.6, max(1.5, 24.0 / 2 ** (j / 4.5))))
lr = kit.ring("light_ring", 3.0, math.sqrt(8.0), (1.0, 0.36, 0.06), 3.0, minor=0.06)
lr.parent = root
root.rotation_euler = (0, math.radians(90), 0)                 # the well lies on its side: floor left, observer right

# --- camera and labels fixed to it
x_left, x_right = z_tube(n_floor), math.sqrt(8 * (R_TOP - 2))
cam, target = kit.camera((0.5 * (x_left + x_right) + 1.5, -36.0, 12.0), (0.5 * (x_left + x_right) + 0.6, 0, -1.2), lens=37)
DIM = (0.62, 0.68, 0.84)
stamp = kit.hud(cam, "", -4.65, 2.42, size=0.17)
stage = kit.hud(cam, "", 4.65, 2.44, size=0.15, align="RIGHT")
kit.hud(cam, "the floor, one Planck length\nabove the horizon", -4.65, 1.55, colour=(1.0, 0.66, 0.25))
kit.hud(cam, "29 films, one per bit of depth", -2.6, 1.72, colour=(0.75, 0.62, 1.0))
kit.hud(cam, "100 bits of fall, drawn short", 0.55, 1.42, colour=DIM)
kit.hud(cam, "the barrier\n(the light ring)", 2.45, 1.95, colour=(1.0, 0.50, 0.18))
kit.hud(cam, "to the observer", 4.65, 1.30, colour=DIM, align="RIGHT")
kit.hud(cam, "what a distant observer records", -4.65, -1.52, colour=DIM)
kit.hud(cam, "Solution of the wave equation with the film stack of Revision 16.1, no spin.  Film strength y₀ = 0.5 for visibility; the searches allow at most about 0.1 to 0.5.",
        4.65, -2.52, size=0.078, colour=DIM, align="RIGHT")
echo_tag = kit.hud(cam, "", 0, -1.62, colour=(1.0, 0.82, 0.48), align="CENTER")

trace_cu = bpy.data.curves.new("trace", "CURVE")
trace_cu.dimensions, trace_cu.bevel_depth = "3D", 0.008
trace = bpy.data.objects.new("trace", trace_cu)
bpy.context.collection.objects.link(trace)
trace.data.materials.append(kit.emission("trace", (0.25, 0.80, 1.0), 2.6))
trace.parent = cam
sub = max(1, len(t_obs) // 1500)
tr_t, tr_y = t_obs[::sub], obs[::sub]
tx = lambda t: -4.65 + 9.3 * t / ts[-1]

stages = ((0, "a pulse falls toward the black hole"), (55, "part rings off the barrier and escapes; the rest falls down the well"),
          (318, "each film returns a copy, half as strong as the last"), (460, "the copies climb back up the well"),
          (640, "they cross the barrier: the echo"))
base = np.array([0.020, 0.045, 0.110, 0.30], dtype=np.float32)
glow = np.array([0.20, 0.82, 1.00], dtype=np.float32)
buf = np.empty((len(prof), SEG + 1, 4), dtype=np.float32)


def update(i):
    amp = np.interp(ring_x, xs, psi[i])
    inten = np.clip(np.abs(amp) / 0.42, 0, 1) ** 0.6
    buf[..., :3] = base[:3] + inten[:, None, None] * glow
    buf[..., 3] = base[3] + 0.68 * inten[:, None]
    layer.data.foreach_set("color", buf.reshape(-1))
    wall.data.update()
    t = float(ts[i])
    stamp.data.body = f"t = {t:4.0f} GM/c³  =  {t * unit_ms:5.1f} ms"
    stage.data.body = [s for t0, s in stages if t >= t0][-1]
    echo_tag.data.body = "the echo" if t > 835 else ""
    echo_tag.location.x = tx(868)
    m = tr_t <= t
    trace_cu.splines.clear()
    if m.sum() > 1:
        sp = trace_cu.splines.new("POLY")
        sp.points.add(int(m.sum()) - 1)
        sp.points.foreach_set("co", np.stack([tx(tr_t[m]), -2.02 + 1.05 * tr_y[m], np.full(m.sum(), -10.0), np.ones(m.sum())], axis=1).reshape(-1))
    bpy.context.view_layer.update()


if MODE == "still":
    update(int(np.argmin(np.abs(ts - 405))))
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/well_wave.blend")
    sc.render.filepath = f"{HERE}/well_wave_poster.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames", step=STRIDE)
print("done", MODE, ENGINE, len(prof), "rings")
