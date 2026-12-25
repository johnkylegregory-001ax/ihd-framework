"""Blender film: evaporation in levels.

The well of a black hole drawn as a ladder: one ring for each bit of depth, the floor at the left, the mouth at the right.
Counted up from the floor the ladder is the same on every hole (each ring half as hot as the one below it; the floor at
T_Planck / 2 pi); holes differ only in how many rings there are.

Three acts, with the numbers of levels.py (analysis/EVAPORATION_LOG_SPACE.md sections 2 to 5):
  1. The sky cools.  Each halving of its temperature takes one film out of the band, from the top.
  2. Once the sky is colder than the hole, the hole shrinks.  Each halving of the mass removes one level.
  3. The last levels, to a quarter of the Planck mass, where the well has no depth left.

To scale: the count of levels and of films, and every number shown.  Not to scale: the ladder is drawn in bits, so the
hole's size (which halves at every level) is not shown; time runs by levels, not by the clock.

Run with:  ../run_anim.sh evaporation     or     flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still EEVEE 300
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/evaporation"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
sys.path.insert(0, HERE)
import kit                                                    # noqa: E402
import levels as lv                                           # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "EEVEE")
FPS = 30
T_HOLD, T_COOL, T_SHRINK, T_LAST, T_END = 2.0, 6.5, 17.0, 7.0, 2.5      # seconds: today, the sky cools, the hole shrinks, the last levels, hold
LAST = 12.0                                                             # levels shown slowly at the end
N_FRAMES = int(FPS * (T_HOLD + T_COOL + T_SHRINK + T_LAST + T_END))
S_BIT, R_TUBE = 0.16, 2.0
N_RINGS = int(math.floor(lv.D0))
FILMS_NOW = math.ceil(lv.FILMS0)

kit.reset()
sc = kit.setup(1920, 1080, samples=32, engine=ENGINE)

# --- the ladder: a cut-away tube, one ring per bit counted from the floor, coloured by its temperature
SEG, GAP = 72, math.radians(118)
P_CAM = math.pi - 0.32                                                  # the opening faces the camera
phis = [P_CAM + GAP / 2 + (2 * math.pi - GAP) * k / SEG for k in range(SEG + 1)]
SUB = 4                                                                 # rings of the mesh per bit
rows = np.arange(0, N_RINGS * SUB + 1) / SUB
verts = [(n * S_BIT, R_TUBE * math.cos(p), R_TUBE * math.sin(p)) for n in rows for p in phis]
faces = [(i * (SEG + 1) + k, i * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k) for i in range(len(rows) - 1) for k in range(SEG)]
wall = kit.mesh("wall", verts, faces, kit.attr_emission("wall", strength=2.2))
layer = kit.colour_layer(wall)
heat = np.clip(1 - rows / lv.D0, 0, 1)                                  # 1 at the floor, 0 at today's mouth
cold, warm, hot = np.array([0.03, 0.07, 0.20]), np.array([0.55, 0.20, 0.55]), np.array([1.0, 0.72, 0.30])
wall_rgb = np.where(heat[:, None] < 0.5, cold + (warm - cold) * (heat[:, None] / 0.5), warm + (hot - warm) * ((heat[:, None] - 0.5) / 0.5))
on_ring = np.abs(rows - np.round(rows)) < 1e-9
tenth = on_ring & (np.round(rows) % 10 == 0)
wall_rgb = wall_rgb * np.where(tenth, 2.6, np.where(on_ring, 1.25, 0.45))[:, None]
buf = np.empty((len(rows), SEG + 1, 4), dtype=np.float32)

floor = kit.mesh("floor", [(0, 0, 0)] + [(0, 0.985 * R_TUBE * math.cos(2 * math.pi * k / 128), 0.985 * R_TUBE * math.sin(2 * math.pi * k / 128)) for k in range(128)],
                 [(0, 1 + k, 1 + (k + 1) % 128) for k in range(128)], kit.checker_emission("floor", (1.0, 0.60, 0.16), 2.0, 1.0, 24.0))
films = []
for j in range(1, FILMS_NOW):
    depth = 1 - j / (FILMS_NOW - 1)
    colour = (1.0 - 0.50 * depth, 0.86 - 0.50 * depth, 0.70 + 0.30 * depth)
    ob = kit.mesh(f"film_{j:02d}", [(j * S_BIT, 0, 0)] + [(j * S_BIT, 0.97 * R_TUBE * math.cos(2 * math.pi * k / 96), 0.97 * R_TUBE * math.sin(2 * math.pi * k / 96)) for k in range(96)],
                  [(0, 1 + k, 1 + (k + 1) % 96) for k in range(96)], kit.checker_emission(f"film_{j:02d}", colour, 1.9 - 0.6 * depth, 0.22 + 0.34 * depth**1.6, max(1.5, 24.0 / 2 ** (j / 4.5))))
    films.append(ob)

# --- the mouth: Flamm's paraboloid and the light ring, carried along as the ladder shortens
mouth = bpy.data.objects.new("mouth", None)
bpy.context.collection.objects.link(mouth)
prof = [(r, math.sqrt(8 * (r - 2)) - math.sqrt(8 * 0.02)) for r in np.geomspace(2.02, 7.0, 60)]
mv = [(z, r / 2.02 * R_TUBE * math.cos(p), r / 2.02 * R_TUBE * math.sin(p)) for r, z in prof for p in phis]
mf = [(i * (SEG + 1) + k, i * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k) for i in range(len(prof) - 1) for k in range(SEG)]
flare = kit.mesh("flare", mv, mf, kit.emission("flare", (0.05, 0.12, 0.32), 1.5, 0.55))
flare.parent = mouth
gprof = [prof[i] for i in (0, 8, 16, 24, 32, 40, 48, 59)]
gv = [(z, r / 2.02 * R_TUBE * math.cos(p), r / 2.02 * R_TUBE * math.sin(p)) for r, z in gprof for p in phis[::2]]
ng = len(phis[::2])
gf = [(i * ng + k, i * ng + k + 1, (i + 1) * ng + k + 1, (i + 1) * ng + k) for i in range(len(gprof) - 1) for k in range(ng - 1)]
guide = kit.mesh("guide", gv, gf, kit.emission("guide", (0.16, 0.36, 0.80), 0.9))
guide.modifiers.new("w", "WIREFRAME").thickness = 0.016
guide.parent = mouth
lr = kit.ring("light_ring", 3.0 / 2.02 * R_TUBE, 0.0, (1.0, 0.36, 0.06), 3.0, minor=0.06)
lr.rotation_euler = (0, math.radians(90), 0)
lr.location = (math.sqrt(8.0) - math.sqrt(0.16), 0, 0)
lr.parent = mouth

# --- camera and labels
X_FULL = lv.D0 * S_BIT
X_MID = 0.5 * X_FULL + 2.9
cam, target = kit.camera((X_MID + 0.3, -36.0, 12.0), (X_MID, 0, -1.2), lens=37)
DIM, WARM, VIOLET = (0.62, 0.68, 0.84), (1.0, 0.82, 0.48), (0.80, 0.68, 1.0)
kit.hud_panel(cam, -5.2, 5.2, -3.0, -1.15)
kit.hud(cam, "Evaporation in levels", -4.65, 2.42, size=0.19)
stage = kit.hud(cam, "", 4.65, 2.45, size=0.125, align="RIGHT", colour=WARM)
kit.hud(cam, "the floor: one Planck length above the horizon,\nat 2.3 × 10³¹ K on every black hole", -4.65, 1.62, size=0.095, colour=(1.0, 0.66, 0.25))
kit.hud(cam, "one ring for each bit of depth;\neach ring half as hot as the one to its left", -4.65, 1.22, size=0.095, colour=DIM)
rows_hud = {}
for k, (key, x) in enumerate((("depth", -4.65), ("mass", -2.55), ("temp", -0.20), ("bits", 1.75), ("left", 3.35))):
    kit.hud(cam, {"depth": "depth of the well", "mass": "mass", "temp": "temperature seen from far away", "bits": "bits it holds", "left": "time left"}[key],
            x, -1.42, size=0.088, colour=DIM)
    rows_hud[key] = kit.hud(cam, "", x, -1.78, size=0.15, colour=WARM if key == "depth" else (0.92, 0.94, 1.0))
sky_line = kit.hud(cam, "", -4.65, -2.16, size=0.105, colour=VIOLET)
kit.hud(cam, "A hole without spin that began at 62.7 solar masses, counting photons and gravitons only; a real hole emits more kinds of particle once hot, and ends sooner.\n"
        "The ladder is drawn in bits: the hole itself halves in size at every level.  By its own clock it loses one bit every 265 ticks at every size.",
        -4.65, -2.47, size=0.074, colour=DIM)

ease = lambda v: 0.5 - 0.5 * math.cos(math.pi * min(max(v, 0.0), 1.0))
MARKS = sorted(lv.LANDMARKS, key=lambda m: m[1])
NOTES = {"as hot as the sky is today": "as hot as the sky is today, 2.7 K: 0.6 of the Moon's mass",
         "room temperature": "room temperature: a horizon smaller than a bacterium",
         "as hot as the surface of the Sun": "as hot as the surface of the Sun",
         "time left: the present age of the universe": "time left: the present age of the universe.  The mass of a large hill",
         "one year left": "one year left",
         "one second left": "one second left: 280 tonnes",
         "no depth left": "no depth left: a quarter of the Planck mass, as hot as its own floor.  The model says nothing beyond"}


def state(i):
    """(halvings of the sky's temperature, level of the hole) at frame i."""
    t = i / FPS
    if t < T_HOLD:
        return 0.0, 0.0
    t -= T_HOLD
    if t < T_COOL:
        return (lv.EQUAL + 0.6) * t / T_COOL, 0.0
    t -= T_COOL
    k_slow = lv.D0 - LAST
    if t < T_SHRINK:
        return lv.EQUAL + 0.6, k_slow * (t / T_SHRINK) ** 1.15
    t -= T_SHRINK
    return lv.EQUAL + 0.6, k_slow + LAST * min(t / T_LAST, 1.0)


def update(i):
    h, k = state(i)
    depth = lv.D0 - k
    # the ladder: rings beyond the mouth are gone
    alpha = np.clip((depth - rows) * 4 + 1, 0, 1)
    buf[..., :3] = wall_rgb[:, None, :]
    buf[..., 3] = (np.where(tenth, 0.95, np.where(on_ring, 0.62, 0.22)) * alpha)[:, None]
    layer.data.foreach_set("color", buf.reshape(-1))
    wall.data.update()
    mouth.location = (depth * S_BIT, 0, 0)
    # films: those still in the band, counted from the floor; they leave from the top
    n_films = max(0, math.ceil(lv.FILMS0 - h)) if k == 0 else 0
    for j, ob in enumerate(films, start=1):
        f = ease((lv.FILMS0 - h - j) / 0.35 + 1) if k == 0 else 0.0
        ob.scale = (1, f, f)
        ob.hide_render = f < 0.01
    # the last levels: move in on the floor
    z = ease((k - (lv.D0 - LAST - 6)) / 8)
    target.location = (X_MID + (3.4 - X_MID) * z, 0, -1.2 - 1.3 * z)
    cam.location = (X_MID + 0.3 + (3.8 - X_MID - 0.3) * z, -36.0 + 12.0 * z, 12.0 - 4.0 * z)
    rows_hud["depth"].data.body = f"{depth:.1f} bits" if depth > 0.05 else "0 bits"
    rows_hud["mass"].data.body = lv.mass_text(lv.mass(k))
    rows_hud["temp"].data.body = f"{lv.sci(lv.temperature(k))} K"
    rows_hud["bits"].data.body = lv.sci(lv.bits(k))
    rows_hud["left"].data.body = lv.time_text(lv.time_left(k)) if h >= lv.EQUAL else "not shrinking yet"
    t_sky = lv.T_SKY / 2**h
    when = "today" if h == 0 else f"{lv.cooling_time_gyr(h):.0f} billion years from now"
    if k == 0:
        sky_line.data.body = f"the sky: {lv.sci(t_sky)} K, {when};   films in the band: {n_films}"
    else:
        sky_line.data.body = f"horizon {lv.length_text(lv.radius(k))} in radius;   level {k:.0f} of {lv.D0:.0f}"
    if i / FPS < T_HOLD:
        text = "today: a black hole of 62.7 solar masses, colder than the sky round it"
    elif k == 0 and h < lv.FILMS0:
        text = "the sky cools as space expands; each halving takes one film out of the band"
    elif k == 0 and h < lv.EQUAL:
        text = f"no films left, so no more echoes: {lv.cooling_time_gyr(lv.FILMS0):.0f} billion years from now"
    elif k < 4:
        text = "the sky is now colder than the hole, and the hole begins to shrink"
    else:
        passed = [name for name, level in MARKS if k >= level - 0.02]
        fresh = [name for name, level in MARKS if level - 0.02 <= k < level + (7 if level < 100 else 99)]
        text = NOTES[fresh[-1]] if fresh else ("each halving of the mass removes one level, erases three quarters of the bits and divides the time left by 8"
                                              if not passed or k < 31 else "each halving: one level less, a quarter of the bits, an eighth of the time")
    stage.data.body = text
    bpy.context.view_layer.update()


if MODE == "still":
    update(int(ARGS[2]) if len(ARGS) > 2 else 60)
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/evaporation.blend")
    sc.render.filepath = f"{HERE}/evaporation_poster.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames")
print("done", MODE, ENGINE, N_FRAMES, "frames")
