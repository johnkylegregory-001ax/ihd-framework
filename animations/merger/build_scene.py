"""Blender film: two black holes become one, from the simulation SXS:BBH:0389 scaled to GW250114 (prepare.py).

From the simulation: the horizons' positions and areal radii, the moment the common horizon forms, the count of bits on the
horizons (area over 4 Planck areas ln 2), and the (2,2) strain that shapes the surface.
Drawn, not simulated: the horizons as spheres (their true shapes are not in the public data); the surface's height, which
is the strain in the orbital plane enlarged, falling as 1/distance; the stripes on the final hole, which only show its turning.
Time runs slower in the film near the merger.

Run with:  ../run_anim.sh merger     or     flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/merger"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
import kit                                                    # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "EEVEE")
d = np.load(f"{HERE}/merger.npz")
T, UNIT_MS = d["t"], float(d["unit_ms"])
N_FRAMES = len(T)
GAIN, K_Y = 55.0, 0.25 * math.sqrt(5 / math.pi)
chi, m_rem = float(d["chi_rem"]), float(d["m_rem"])
OMEGA_H = chi / (2 * m_rem * (1 + math.sqrt(1 - chi * chi)))

kit.reset()
sc = kit.setup(1920, 1080, samples=32, engine=ENGINE)

# --- the surface: tiles on a polar grid in the orbital plane
r_edges, n_phi = np.linspace(4.0, 80.0, 58), 120
p_edges = np.linspace(0, 2 * np.pi, n_phi + 1)
cr, cp = [], []
for i in range(len(r_edges) - 1):
    dr = 0.07 * (r_edges[i + 1] - r_edges[i])
    for k in range(n_phi):
        dp = 0.07 * (p_edges[1] - p_edges[0])
        cr += [r_edges[i] + dr, r_edges[i + 1] - dr, r_edges[i + 1] - dr, r_edges[i] + dr]
        cp += [p_edges[k] + dp, p_edges[k] + dp, p_edges[k + 1] - dp, p_edges[k + 1] - dp]
cr, cp = np.array(cr), np.array(cp)
co = np.stack([cr * np.cos(cp), cr * np.sin(cp), np.zeros_like(cr)], axis=1).astype(np.float32)
faces = [(4 * q, 4 * q + 1, 4 * q + 2, 4 * q + 3) for q in range(len(cr) // 4)]
sheet = kit.mesh("sheet", [tuple(v) for v in co], faces, kit.attr_emission("sheet", strength=1.45), smooth=False)
sheet_col = kit.colour_layer(sheet)
buf = np.zeros((len(cr), 4), dtype=np.float32)
phase = np.exp(2j * cp)


def sphere(name, n_t=40, n_p=80, stripes=False):
    th, ph = np.linspace(0, np.pi, n_t), np.linspace(0, 2 * np.pi, n_p, endpoint=False)
    v = [(math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)) for t in th for p in ph]
    f = [(i * n_p + k, i * n_p + (k + 1) % n_p, (i + 1) * n_p + (k + 1) % n_p, (i + 1) * n_p + k) for i in range(n_t - 1) for k in range(n_p)]
    ob = kit.mesh(name, v, f, kit.attr_emission(name, strength=1.5, use_alpha=False))
    c = np.zeros((n_t, n_p, 4), dtype=np.float32)
    shade = (0.45 + 0.55 * np.sin(th) ** 2)[:, None] * (np.where((np.floor(ph / (2 * np.pi) * 12) % 2) == 0, 1.0, 0.6)[None, :] if stripes else 1.0)
    c[..., 0], c[..., 1], c[..., 2], c[..., 3] = 1.0 * shade, 0.55 * shade, 0.12 * shade, 1.0
    kit.colour_layer(ob).data.foreach_set("color", c.reshape(-1))
    return ob


hole = {"A": sphere("hole_A"), "B": sphere("hole_B"), "C": sphere("remnant", stripes=True)}

cam, target = kit.camera((0, -95, 55), (0, 0, 0), lens=37)
DIM, WARM, CYAN = (0.62, 0.68, 0.84), (1.0, 0.70, 0.30), (0.35, 0.82, 1.0)
kit.hud_panel(cam, -5.2, 5.2, 2.05, 3.0)
kit.hud_panel(cam, -5.2, -2.25, 0.92, 2.05)
kit.hud_panel(cam, -5.2, 5.2, -3.0, -1.22)
kit.hud(cam, "Two black holes become one", -4.65, 2.42, size=0.19)
kit.hud(cam, f"Numerical relativity (SXS:BBH:0389: equal masses, no spin), scaled to GW250114: two holes of {float(d['m1_solar']):.1f} solar masses", -4.65, 2.20, size=0.09, colour=DIM)
clock = kit.hud(cam, "", 4.65, 2.44, size=0.15, align="RIGHT")
kit.hud(cam, "information on the horizons", -4.65, 1.60, colour=DIM)
ledger = kit.hud(cam, "", -4.65, 1.36, size=0.19, colour=WARM)
films = kit.hud(cam, "", -4.65, 1.12, colour=DIM)
kit.hud(cam, "the wave a distant observer records", -4.65, -1.42, colour=DIM)
closing = kit.hud(cam, "", 4.65, -1.42, colour=WARM, align="RIGHT")
kit.hud(cam, "Horizons are drawn as spheres of their areal radius, at the simulation's coordinates.  The surface is the wave's strain in the orbital plane, enlarged; it falls as 1/distance.  Time runs slower here near the merger.",
        4.65, -2.52, size=0.074, colour=DIM, align="RIGHT")

trace_cu = bpy.data.curves.new("trace", "CURVE")
trace_cu.dimensions, trace_cu.bevel_depth = "3D", 0.008
trace = bpy.data.objects.new("trace", trace_cu)
bpy.context.collection.objects.link(trace)
trace.data.materials.append(kit.emission("trace", CYAN, 2.6))
trace.parent = cam
h_at = lambda t: np.interp(t, d["t_fine"], d["h22_fine"].real) + 1j * np.interp(t, d["t_fine"], d["h22_fine"].imag)
tr_x = -4.65 + 9.3 * np.arange(N_FRAMES) / (N_FRAMES - 1)
tr_y = -2.02 + 1.15 * h_at(T).real
bits0 = float(d["bits_A"][0] + d["bits_B"][0])


def update(i):
    t = float(T[i])
    hret = h_at(t - cr)
    w = GAIN * K_Y * (hret * phase).real / cr
    co[:, 2] = w
    sheet.data.vertices.foreach_set("co", co.reshape(-1))
    inten = np.clip(np.abs(w) / 0.5, 0, 1) ** 0.7
    up = w > 0
    buf[:, 0] = 0.02 + inten * np.where(up, 0.20, 0.55)
    buf[:, 1] = 0.05 + inten * np.where(up, 0.78, 0.38)
    buf[:, 2] = 0.12 + inten * np.where(up, 1.00, 1.00)
    buf[:, 3] = 0.16 + 0.60 * inten
    sheet_col.data.foreach_set("color", buf.reshape(-1))
    sheet.data.update()
    merged = bool(d["alive_C"][i])
    for name, ob in hole.items():
        show = bool(d[f"alive_{name}"][i]) and not (merged and name != "C")
        r = float(d[f"radius_{name}"][i]) if show else 0.0
        ob.scale = (r, r, r)
        ob.location = tuple(d[f"pos_{name}"][i]) if show else (0, 0, -500)
    hole["C"].rotation_euler = (0, 0, OMEGA_H * max(t - float(d["t_form"]), 0.0))
    bits = float(d["bits_C"][i]) if merged else float(d["bits_A"][i] + d["bits_B"][i])
    ledger.data.body = f"{bits / 1e80:.3f} × 10⁸⁰ bits"
    films.data.body = (f"one horizon, {int(d['films_after'])} films;  {(bits - bits0) / 1e80:.2f} × 10⁸⁰ bits written so far" if merged
                       else f"two horizons, {int(d['films_before'])} films each")
    clock.data.body = f"{abs(t) * UNIT_MS:5.1f} ms {'before' if t < 0 else 'after'} the peak of the wave"
    closing.data.body = "IHD: if the films reflect, an echo follows 232 ms later.  Four searches have found none." if i >= N_FRAMES - 32 else ""
    s = min(i / 390.0, 1.0)
    dist, az, el = 110.0 - 62.0 * s**1.5, math.radians(-90 + 28 * s), math.radians(31)
    cam.location = (dist * math.cos(az) * math.cos(el), dist * math.sin(az) * math.cos(el), dist * math.sin(el))
    trace_cu.splines.clear()
    if i > 0:
        sp = trace_cu.splines.new("POLY")
        sp.points.add(i)
        sp.points.foreach_set("co", np.stack([tr_x[:i + 1], tr_y[:i + 1], np.full(i + 1, -10.0), np.ones(i + 1)], axis=1).reshape(-1))
    bpy.context.view_layer.update()


if MODE == "still":
    update(int(ARGS[2]) if len(ARGS) > 2 else 300)
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/merger.blend")
    sc.render.filepath = f"{HERE}/merger_poster.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames")
print("done", MODE, ENGINE)
