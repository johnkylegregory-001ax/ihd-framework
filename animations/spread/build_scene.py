"""Blender film: how a deposit on the floor looks from each film above it.

Seven lowest layers of the stack, drawn over one patch of horizon 64 Planck lengths wide: the floor (cells 1 Planck
length across) and the films at heights 2, 4, 8, 16, 32 and 64 Planck lengths, whose cells are as wide as the films are high.

A charge falls in.  On a film at height h that it has passed, its image at the film's time t is (the field of a charge at
rest in flat space, seen by accelerated observers; MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md section 6)

    sigma(rho) = X / (2 pi (X^2 + rho^2)^(3/2)),     X = (h^2 / z + z) / 2,     z = height the charge has reached.

Each cell shows the mean of sigma over it.  Within a layer brightness follows the square root of the image; from layer
to layer it falls with the logarithm of the image's peak, so the fading with height is shown but compressed.
The layers are drawn equally spaced; their true heights double from one to the next.

Run with:  ../run_anim.sh spread     or     flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- still
"""

import math
import sys

import bpy
import numpy as np

HERE = "/path/to/ihd-wrk/Projects/IHD/visuals/spread"
sys.path.insert(0, "/path/to/ihd-wrk/Projects/IHD/visuals/_lib")
import kit                                                    # noqa: E402

ARGS = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else ["still"]
MODE, ENGINE = ARGS[0], (ARGS[1] if len(ARGS) > 1 else "EEVEE")
N_LAYERS, WINDOW, TILE, GAP_Z, N_FRAMES = 7, 64.0, 6.4, 1.45, 300
SRC = (0.5, 0.5)                                              # the deposit sits at the centre of one floor cell

kit.reset()
sc = kit.setup(1920, 1080, samples=32, engine=ENGINE)
scale = TILE / WINDOW
layers = []
for k in range(N_LAYERS):
    n = int(WINDOW / 2**k)
    cell = WINDOW / n
    edges = -WINDOW / 2 + cell * np.arange(n + 1)
    cx = 0.5 * (edges[:-1] + edges[1:])
    verts, faces = [], []
    inset = 0.06 * cell if n > 1 else 0.02 * cell
    for i in range(n):
        for j in range(n):
            b = len(verts)
            x0, x1, y0, y1 = edges[i] + inset, edges[i + 1] - inset, edges[j] + inset, edges[j + 1] - inset
            verts += [(x0 * scale, y0 * scale, k * GAP_Z), (x1 * scale, y0 * scale, k * GAP_Z), (x1 * scale, y1 * scale, k * GAP_Z), (x0 * scale, y1 * scale, k * GAP_Z)]
            faces.append((b, b + 1, b + 2, b + 3))
    ob = kit.mesh(f"layer_{k}", verts, faces, kit.attr_emission(f"layer_{k}", strength=1.7), smooth=False)
    layer = kit.colour_layer(ob)
    # sub-sample each cell so that its value is the mean of sigma over it
    s = max(1, int(round(8 / max(1, n // 8))))
    off = (np.arange(s) + 0.5) / s - 0.5
    gx = (cx[:, None] + off[None, :] * cell).reshape(-1)
    rho2 = ((gx[:, None] - SRC[0]) ** 2 + (gx[None, :] - SRC[1]) ** 2).reshape(n, s, n, s)
    layers.append({"h": 2.0**k, "n": n, "rho2": rho2, "layer": layer, "ob": ob, "buf": np.zeros((n, n, 4, 4), dtype=np.float32)})

bead = kit.ball("deposit", 0.11, (1.0, 0.85, 0.45), 4.0)
kit.polyline("axis", [(SRC[0] * scale, SRC[1] * scale, -0.2), (SRC[0] * scale, SRC[1] * scale, (N_LAYERS + 0.6) * GAP_Z)], (0.5, 0.55, 0.7), 0.6, thickness=0.006, alpha=0.5)

cam, target = kit.camera((15.5, -18.5, 14.5), (0.2, 0, 0.47 * (N_LAYERS - 1) * GAP_Z), lens=37)
DIM, WARM = (0.62, 0.68, 0.84), (1.0, 0.70, 0.30)
kit.hud(cam, "How a deposit on the floor looks from each film above it", -4.6, 2.40, size=0.165)
stage = kit.hud(cam, "", -4.6, 2.10, size=0.125, colour=WARM)
names = ["the floor, 1 Planck length up: cells 1 across", "film at 2 Planck lengths: cells 2 across", "film at 4: cells 4 across", "film at 8: cells 8 across",
         "film at 16: cells 16 across", "film at 32: cells 32 across", "film at 64: one cell covers the patch"]
for k, text in enumerate(names):
    ob = kit.label(text, (-TILE / 2 - 0.35, -TILE / 2, k * GAP_Z), size=0.24, colour=DIM, align="RIGHT")
    kit.face_camera(ob, cam)
readout = kit.hud(cam, "", 4.6, 0.6, size=0.105, colour=DIM, align="RIGHT")
kit.hud(cam, "One patch of horizon 64 Planck lengths wide, on the seven lowest layers of the stack.  Layers are drawn equally spaced; their heights double.\n"
        "Each cell shows the image of the falling charge averaged over it.  The fading from layer to layer is compressed (logarithmic).", -4.6, -2.38, size=0.082, colour=DIM)

LOW = np.array([0.020, 0.040, 0.100], dtype=np.float32)
HOT = np.array([1.00, 0.72, 0.30], dtype=np.float32)
SIGMA_REF = 1.0                                                # one unit of charge in one floor cell


def height(i):
    """Height of the falling charge in Planck lengths: one bit of depth every 30 frames, from 128 down to 1."""
    return 2.0 ** float(np.clip(7.0 - (i - 30) / 30.0, 0.0, 7.0))


def update(i):
    z = height(i)
    lines = []
    for k, L in enumerate(layers):
        if k == 0:
            val = np.zeros((L["n"], L["n"]))
            if z <= 1.0:
                val[L["n"] // 2, L["n"] // 2] = SIGMA_REF
        elif z <= L["h"]:
            X = 0.5 * (L["h"] ** 2 / z + z)
            val = (X / (2 * np.pi * (X * X + L["rho2"]) ** 1.5)).mean(axis=(1, 3))
            c2 = (X / L['h']) ** 2
            lines.append(f"film at {int(L['h'])}: image {X / L['h']:.1f} cells in radius, contrast 1/{c2:.1f}" if c2 < 10 else f"film at {int(L['h'])}: image {X / L['h']:.1f} cells in radius, contrast 1/{c2:.0f}")
        else:
            val = np.zeros((L["n"], L["n"]))
        peak = float(val.max())
        gain = float(np.clip(1 + math.log10(max(peak, 1e-30) / SIGMA_REF) / 9.0, 0.16, 1.0)) if peak > 0 else 0.0
        b = gain * np.sqrt(val / peak) if peak > 0 else val
        L["buf"][..., :3] = (LOW + b[..., None] * (HOT - LOW))[:, :, None, :]
        L["buf"][..., 3] = (0.14 + 0.80 * b)[:, :, None]
        L["layer"].data.foreach_set("color", L["buf"].reshape(-1))
        L["ob"].data.update()
    bead.location = (SRC[0] * scale, SRC[1] * scale, math.log2(z) * GAP_Z + 0.03)
    stage.data.body = ("a charge falls toward the floor" if z > 64 else
                       "each film it has passed sees its image spread" if z > 1 else
                       "it rests in one floor cell; each film up sees it twice as wide in its own cells, and a quarter as sharp")
    readout.data.body = "\n".join(lines[::-1])
    bpy.context.view_layer.update()


if MODE == "still":
    update(N_FRAMES - 1)
    bpy.ops.wm.save_as_mainfile(filepath=f"{HERE}/spread.blend")
    sc.render.filepath = f"{HERE}/spread_poster.png"
    bpy.ops.render.render(write_still=True)
else:
    kit.render_frames(update, N_FRAMES, f"{HERE}/frames")
print("done", MODE, ENGINE)
