"""Blender scene: a cutaway of the well of a non-spinning black hole, with the film stack and the floor.

What is to scale and what is not:
  - Above the barrier the surface is the true embedding of the equatorial plane (Flamm's paraboloid), in units of GM/c^2.
  - Below it the tube has the horizon's radius, which is right: the sphere does not shrink on the way down.
  - The tube's length is depth in BITS of blueshift, not distance.  The first 100 bits are compressed; the last 34 are drawn larger.
  - Cell sizes on the films are symbolic.  In the model each film's cells are twice as wide as those of the film below.

Run with:  flatpak run org.blender.Blender -b -P /abs/path/build_scene.py -- [still|turn]
"""

import math
import sys

import bpy

OUT = "/path/to/ihd-wrk/Projects/IHD/visuals/well_anatomy"
MODE = sys.argv[sys.argv.index("--") + 1] if "--" in sys.argv else "still"
FLOOR_BIT, FIRST_BIT, N_FILMS = 134.07, 106.07, 29
R_H = 2.0


def z_of_bit(n):
    return -6.0 * n / 100.0 if n <= 100 else -6.0 - 0.50 * (n - 100.0)


Z_FLOOR = z_of_bit(FLOOR_BIT)

bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete()
for block in (bpy.data.meshes, bpy.data.materials, bpy.data.curves):
    for b in list(block):
        block.remove(b)


def emission(name, colour, strength, alpha=1.0, checker=None):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = (*colour, 1)
    em.inputs["Strength"].default_value = strength
    if checker:
        tc = nt.nodes.new("ShaderNodeTexCoord")
        ch = nt.nodes.new("ShaderNodeTexChecker")
        ch.inputs["Scale"].default_value = checker
        ch.inputs["Color1"].default_value = (1, 1, 1, 1)
        ch.inputs["Color2"].default_value = (0.22, 0.22, 0.22, 1)
        mul = nt.nodes.new("ShaderNodeMath")
        mul.operation = "MULTIPLY"
        mul.inputs[1].default_value = strength
        nt.links.new(tc.outputs["Object"], ch.inputs["Vector"])
        nt.links.new(ch.outputs["Fac"], mul.inputs[0])
        nt.links.new(ch.outputs["Color"], em.inputs["Color"])
        mixc = nt.nodes.new("ShaderNodeMixRGB")
        mixc.blend_type = "MULTIPLY"
        mixc.inputs["Fac"].default_value = 1.0
        mixc.inputs["Color1"].default_value = (*colour, 1)
        nt.links.new(ch.outputs["Color"], mixc.inputs["Color2"])
        nt.links.new(mixc.outputs["Color"], em.inputs["Color"])
    if alpha < 1.0:
        tr = nt.nodes.new("ShaderNodeBsdfTransparent")
        mix = nt.nodes.new("ShaderNodeMixShader")
        mix.inputs["Fac"].default_value = alpha
        nt.links.new(tr.outputs["BSDF"], mix.inputs[1])
        nt.links.new(em.outputs["Emission"], mix.inputs[2])
        nt.links.new(mix.outputs["Shader"], out.inputs["Surface"])
    else:
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def add_mesh(name, verts, faces, material):
    me = bpy.data.meshes.new(name)
    me.from_pydata(verts, [], faces)
    me.update()
    ob = bpy.data.objects.new(name, me)
    bpy.context.collection.objects.link(ob)
    ob.data.materials.append(material)
    for p in me.polygons:
        p.use_smooth = True
    return ob


# --- the wall: tube below the barrier, Flamm's paraboloid above; open toward the camera (-y)
profile = [(R_H, z_of_bit(n)) for n in [FLOOR_BIT] + [FIRST_BIT + N_FILMS - 2 - j for j in range(N_FILMS - 1)] + list(range(100, -1, -10))]
profile += [(r, math.sqrt(8.0 * (r - R_H))) for r in [2.02, 2.08, 2.2, 2.4, 2.7, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]]
SEG, GAP = 96, math.radians(118)
phis = [-math.pi / 2 + GAP / 2 + (2 * math.pi - GAP) * k / SEG for k in range(SEG + 1)]
verts = [(r * math.cos(p), r * math.sin(p), z) for r, z in profile for p in phis]
faces = [(i * (SEG + 1) + k, i * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k + 1, (i + 1) * (SEG + 1) + k) for i in range(len(profile) - 1) for k in range(SEG)]
wall = add_mesh("wall", verts, faces, emission("wall", (0.05, 0.10, 0.22), 0.55, alpha=0.55))
wire = add_mesh("wall_lines", verts, faces, emission("lines", (0.20, 0.48, 0.95), 1.0))
mod = wire.modifiers.new("w", "WIREFRAME")
mod.thickness = 0.018


def disc(name, z, material, radius=R_H * 0.985, seg=128):
    v = [(0, 0, z)] + [(radius * math.cos(2 * math.pi * k / seg), radius * math.sin(2 * math.pi * k / seg), z) for k in range(seg)]
    f = [(0, 1 + k, 1 + (k + 1) % seg) for k in range(seg)]
    return add_mesh(name, v, f, material)


def ring(name, radius, z, colour, strength, minor=0.045):
    bpy.ops.mesh.primitive_torus_add(major_radius=radius, minor_radius=minor, location=(0, 0, z), major_segments=160, minor_segments=12)
    ob = bpy.context.object
    ob.name = name
    ob.data.materials.append(emission(name, colour, strength))
    return ob


# --- floor and films.  Deeper films are hotter (brighter, whiter); outer films are stronger (more opaque).
disc("floor", Z_FLOOR, emission("floor", (1.0, 0.60, 0.16), 2.0, checker=24.0))
for j in range(1, N_FILMS):                       # j = 0 is the floor's own height
    depth = j / (N_FILMS - 1)                     # 0 at the floor, 1 at the outermost film
    colour = (1.0 - 0.50 * depth, 0.86 - 0.50 * depth, 0.70 + 0.30 * depth)
    cells = max(1.5, 24.0 / 2 ** (j / 4.5))
    alpha = 0.10 + 0.42 * depth**1.6
    disc(f"film_{j:02d}", z_of_bit(FLOOR_BIT - j), emission(f"film_{j:02d}", colour, 1.5 - 0.7 * depth, alpha=alpha, checker=cells))

ring("light_ring", 3.0, math.sqrt(8.0), (1.0, 0.36, 0.06), 3.2, minor=0.07)
ring("pulse", R_H * 0.97, z_of_bit(62.0), (0.12, 0.70, 1.0), 3.6, minor=0.08)
for k, s in enumerate((2.2, 1.3, 0.8)):
    ring(f"copy_{k}", R_H * 0.97, z_of_bit(FIRST_BIT - 1.5 - 3.2 * k), (0.12, 0.70, 1.0), s, minor=0.035)

# --- labels
label_mat = emission("label", (0.92, 0.94, 1.0), 2.4)
dim_mat = emission("label_dim", (0.55, 0.62, 0.78), 1.6)


def label(text, x, z, size=0.60, mat=label_mat, align="LEFT"):
    cu = bpy.data.curves.new("t", "FONT")
    cu.body, cu.size, cu.align_x = text, size, align
    ob = bpy.data.objects.new("label", cu)
    ob.location, ob.rotation_euler = (x, -R_H - 0.4, z), (math.radians(90), 0, 0)
    bpy.context.collection.objects.link(ob)
    ob.data.materials.append(mat)


label("the barrier (light ring)", 3.6, math.sqrt(8.0) - 0.15)
label("a wave falling in", 2.6, z_of_bit(62.0) - 0.15)
label("100 bits of fall, drawn short", 2.6, z_of_bit(30.0), mat=dim_mat)
label("106 bits: the outermost film", 2.6, z_of_bit(FIRST_BIT) - 0.15)
label("29 films, one per bit,\neach half as strong as the one above,\neach twice as hot", 2.6, z_of_bit(118.0), mat=dim_mat)
label("134 bits: the floor,\none Planck length above the horizon", 2.6, Z_FLOOR + 0.1)
label("depth is counted in bits\nof blueshift; each bit doubles it", -2.6, z_of_bit(40.0), mat=dim_mat, align="RIGHT")
label("copies returned by the films", -2.6, z_of_bit(FIRST_BIT - 5.0), mat=dim_mat, align="RIGHT")

# --- camera, world, render
cam = bpy.data.objects.new("cam", bpy.data.cameras.new("cam"))
bpy.context.collection.objects.link(cam)
bpy.context.scene.camera = cam
target = bpy.data.objects.new("target", None)
target.location = (1.2, 0, -7.2)
bpy.context.collection.objects.link(target)
con = cam.constraints.new("TRACK_TO")
con.target, con.track_axis, con.up_axis = target, "TRACK_NEGATIVE_Z", "UP_Y"
cam.location = (4.0, -50.0, 20.0)
cam.data.lens = 50

world = bpy.data.worlds.new("w")
world.use_nodes = True
world.node_tree.nodes["Background"].inputs[0].default_value = (0.004, 0.006, 0.014, 1)
bpy.context.scene.world = world

sc = bpy.context.scene
prefs = bpy.context.preferences.addons["cycles"].preferences
for kind in ("OPTIX", "CUDA"):
    try:
        prefs.compute_device_type = kind
        prefs.get_devices()
        if any(d.type == kind for d in prefs.devices):
            for d in prefs.devices:
                d.use = d.type == kind
            break
    except Exception:
        pass
sc.render.engine, sc.cycles.device = "CYCLES", "GPU"
sc.cycles.samples, sc.cycles.use_denoising = 96, True
sc.cycles.transparent_max_bounces = 64
sc.render.resolution_x, sc.render.resolution_y = 1500, 2000
sc.render.resolution_percentage = int(sys.argv[sys.argv.index("--") + 2]) if "--" in sys.argv and len(sys.argv) > sys.argv.index("--") + 2 else 100
sc.view_settings.view_transform = "Standard"
sc.render.filepath = f"{OUT}/well_anatomy.png"
bpy.ops.wm.save_as_mainfile(filepath=f"{OUT}/well_anatomy.blend")
if MODE == "still":
    bpy.ops.render.render(write_still=True)
print("done", MODE)
