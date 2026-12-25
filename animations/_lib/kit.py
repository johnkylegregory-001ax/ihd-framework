"""Shared helpers for the Blender scenes of visuals/ (import inside Blender after adding this folder to sys.path)."""

import math
import os

import bpy


def reset():
    bpy.ops.object.select_all(action="SELECT")
    bpy.ops.object.delete()
    for block in (bpy.data.meshes, bpy.data.materials, bpy.data.curves, bpy.data.cameras):
        for b in list(block):
            block.remove(b)


def emission(name, colour, strength, alpha=1.0):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = (*colour, 1)
    em.inputs["Strength"].default_value = strength
    if alpha < 1.0:
        tr = nt.nodes.new("ShaderNodeBsdfTransparent")
        mix = nt.nodes.new("ShaderNodeMixShader")
        mix.inputs["Fac"].default_value = alpha
        nt.links.new(tr.outputs["BSDF"], mix.inputs[1])
        nt.links.new(em.outputs["Emission"], mix.inputs[2])
        nt.links.new(mix.outputs["Shader"], out.inputs["Surface"])
        _blend(m)
    else:
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def attr_emission(name, attr="col", strength=3.0, use_alpha=True):
    """Emission whose colour, and optionally opacity, come from a colour attribute that a script rewrites each frame."""
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputMaterial")
    at = nt.nodes.new("ShaderNodeAttribute")
    at.attribute_name = attr
    em = nt.nodes.new("ShaderNodeEmission")
    em.inputs["Strength"].default_value = strength
    nt.links.new(at.outputs["Color"], em.inputs["Color"])
    if use_alpha:
        tr = nt.nodes.new("ShaderNodeBsdfTransparent")
        mix = nt.nodes.new("ShaderNodeMixShader")
        nt.links.new(at.outputs["Alpha"], mix.inputs["Fac"])
        nt.links.new(tr.outputs["BSDF"], mix.inputs[1])
        nt.links.new(em.outputs["Emission"], mix.inputs[2])
        nt.links.new(mix.outputs["Shader"], out.inputs["Surface"])
        _blend(m)
    else:
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    return m


def _blend(m):
    for attr, val in (("surface_render_method", "BLENDED"), ("blend_method", "BLEND")):
        try:
            setattr(m, attr, val)
        except Exception:
            pass


def mesh(name, verts, faces, material, smooth=True):
    me = bpy.data.meshes.new(name)
    me.from_pydata(verts, [], faces)
    me.update()
    ob = bpy.data.objects.new(name, me)
    bpy.context.collection.objects.link(ob)
    ob.data.materials.append(material)
    if smooth:
        for p in me.polygons:
            p.use_smooth = True
    return ob


def colour_layer(ob, name="col", domain="POINT"):
    return ob.data.color_attributes.new(name, "FLOAT_COLOR", domain)


def ring(name, radius, z, colour, strength, minor=0.05):
    bpy.ops.mesh.primitive_torus_add(major_radius=radius, minor_radius=minor, location=(0, 0, z), major_segments=180, minor_segments=12)
    ob = bpy.context.object
    ob.name = name
    ob.data.materials.append(emission(name, colour, strength))
    return ob


def ball(name, radius, colour, strength):
    bpy.ops.mesh.primitive_uv_sphere_add(radius=radius, segments=24, ring_count=12)
    ob = bpy.context.object
    ob.name = name
    ob.data.materials.append(emission(name, colour, strength))
    return ob


def polyline(name, points, colour, strength, thickness=0.02, alpha=1.0):
    cu = bpy.data.curves.new(name, "CURVE")
    cu.dimensions = "3D"
    sp = cu.splines.new("POLY")
    sp.points.add(len(points) - 1)
    for p, (x, y, z) in zip(sp.points, points):
        p.co = (x, y, z, 1)
    cu.bevel_depth = thickness
    ob = bpy.data.objects.new(name, cu)
    bpy.context.collection.objects.link(ob)
    ob.data.materials.append(emission(name, colour, strength, alpha))
    return ob


def label(text, loc, size=0.5, colour=(0.92, 0.94, 1.0), strength=2.2, align="LEFT", rot=(math.radians(90), 0, 0)):
    cu = bpy.data.curves.new("t", "FONT")
    cu.body, cu.size, cu.align_x = text, size, align
    ob = bpy.data.objects.new("label", cu)
    ob.location, ob.rotation_euler = loc, rot
    bpy.context.collection.objects.link(ob)
    ob.data.materials.append(emission("label", colour, strength))
    return ob


def face_camera(ob, cam):
    con = ob.constraints.new("COPY_ROTATION")
    con.target = cam
    return ob


def camera(loc, target, lens=50):
    cam = bpy.data.objects.new("cam", bpy.data.cameras.new("cam"))
    bpy.context.collection.objects.link(cam)
    bpy.context.scene.camera = cam
    tg = bpy.data.objects.new("target", None)
    tg.location = target
    bpy.context.collection.objects.link(tg)
    con = cam.constraints.new("TRACK_TO")
    con.target, con.track_axis, con.up_axis = tg, "TRACK_NEGATIVE_Z", "UP_Y"
    cam.location = loc
    cam.data.lens = lens
    cam.data.clip_end = 2000
    return cam, tg


def setup(width, height, samples=64, background=(0.004, 0.006, 0.014), engine="CYCLES"):
    sc = bpy.context.scene
    world = bpy.data.worlds.new("w")
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (*background, 1)
    sc.world = world
    if engine == "CYCLES":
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
        sc.cycles.samples, sc.cycles.use_denoising = samples, True
        sc.cycles.transparent_max_bounces = 64
    else:
        for name in ("BLENDER_EEVEE", "BLENDER_EEVEE_NEXT"):
            try:
                sc.render.engine = name
                break
            except Exception:
                pass
        try:
            sc.eevee.taa_render_samples = samples
        except Exception:
            pass
    sc.render.resolution_x, sc.render.resolution_y = width, height
    sc.view_settings.view_transform = "Standard"
    sc.render.image_settings.file_format = "PNG"
    return sc


def render_frames(update, n_frames, out_dir, first=0, step=1):
    """Render frame by frame so that a run can be stopped and resumed: frames already on disk are skipped."""
    os.makedirs(out_dir, exist_ok=True)
    sc = bpy.context.scene
    for k, i in enumerate(range(first, n_frames, step)):
        path = os.path.join(out_dir, f"f{k:04d}.png")
        if os.path.exists(path):
            continue
        update(i)
        sc.render.filepath = path
        bpy.ops.render.render(write_still=True)
    open(os.path.join(out_dir, "DONE"), "w").write("done\n")


def checker_emission(name, colour, strength, alpha, scale):
    """Emission with a checker of cells, for films and the floor."""
    m = emission(name, colour, strength, alpha)
    nt = m.node_tree
    em = next(n for n in nt.nodes if n.type == "EMISSION")
    tc = nt.nodes.new("ShaderNodeTexCoord")
    ch = nt.nodes.new("ShaderNodeTexChecker")
    ch.inputs["Scale"].default_value = scale
    ch.inputs["Color1"].default_value = (*colour, 1)
    ch.inputs["Color2"].default_value = (0.22 * colour[0], 0.22 * colour[1], 0.22 * colour[2], 1)
    nt.links.new(tc.outputs["Object"], ch.inputs["Vector"])
    nt.links.new(ch.outputs["Color"], em.inputs["Color"])
    return m


def hud(cam, text, x, y, size=0.105, colour=(0.92, 0.94, 1.0), align="LEFT", dist=10.0):
    """A label fixed to the camera, so it stays put on screen."""
    ob = label(text, (x, y, -dist), size=size, colour=colour, align=align, rot=(0, 0, 0))
    ob.parent = cam
    return ob


def hud_panel(cam, x0, x1, y0, y1, alpha=0.78, dist=10.3):
    """A dark see-through panel fixed to the camera, to keep labels readable over a bright scene."""
    ob = mesh("panel", [(x0, y0, -dist), (x1, y0, -dist), (x1, y1, -dist), (x0, y1, -dist)], [(0, 1, 2, 3)], emission("panel", (0.004, 0.006, 0.014), 1.0, alpha), smooth=False)
    ob.parent = cam
    return ob
