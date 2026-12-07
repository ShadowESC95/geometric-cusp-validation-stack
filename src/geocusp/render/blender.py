"""Blender backend: the scene rebuilt in Blender, rendered with Cycles on the CPU, and saved as a .blend file."""
from __future__ import annotations

import json
from pathlib import Path

from . import tools
from .scene import Scene, camera, line_pieces

SCRIPT = r'''
import json, math
import bpy

JOB = json.load(open(JOB_PATH))
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene


def linear(c):
    """Blender's material colours are linear light; the palette is sRGB."""
    return tuple(x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in c[:3])


def material(name, rgb, alpha, vertex_colors=False):
    rgb = linear(rgb)
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    nodes = mat.node_tree.nodes
    bsdf = nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = (rgb[0], rgb[1], rgb[2], 1.0)
    bsdf.inputs["Roughness"].default_value = 0.42
    if vertex_colors:
        attr = nodes.new("ShaderNodeVertexColor")
        attr.layer_name = "Col"
        mat.node_tree.links.new(attr.outputs["Color"], bsdf.inputs["Base Color"])
    if alpha < 1.0:
        bsdf.inputs["Alpha"].default_value = alpha
        for attr_name, value in (("surface_render_method", "BLENDED"), ("blend_method", "BLEND")):
            if hasattr(mat, attr_name):
                try:
                    setattr(mat, attr_name, value)
                except Exception:
                    pass
    return mat


def link(obj):
    scene.collection.objects.link(obj)
    return obj


for m in JOB["meshes"]:
    me = bpy.data.meshes.new(m["name"])
    me.from_pydata([tuple(v) for v in m["vertices"]], [], [tuple(f) for f in m["faces"]])
    me.update()
    for poly in me.polygons:
        poly.use_smooth = bool(m["smooth"])
    has_colors = m.get("vertex_colors") is not None
    if has_colors:
        layer = me.color_attributes.new("Col", "FLOAT_COLOR", "POINT")
        for i, c in enumerate(m["vertex_colors"]):
            lc = linear(c)
            layer.data[i].color = (lc[0], lc[1], lc[2], 1.0)
    obj = link(bpy.data.objects.new(m["name"], me))
    obj.data.materials.append(material(m["name"], m["color"], m["opacity"], has_colors))

for k, line in enumerate(JOB["lines"]):
    cu = bpy.data.curves.new("line %d" % k, "CURVE")
    cu.dimensions = "3D"
    cu.bevel_depth = line["radius"]
    cu.bevel_resolution = 4
    cu.use_fill_caps = True
    for piece in line["pieces"]:
        sp = cu.splines.new("POLY")
        sp.points.add(len(piece) - 1)
        for i, p in enumerate(piece):
            sp.points[i].co = (p[0], p[1], p[2], 1.0)
    obj = link(bpy.data.objects.new(line["name"], cu))
    obj.data.materials.append(material(line["name"], line["color"], 1.0))

for mk in JOB["markers"]:
    bpy.ops.mesh.primitive_uv_sphere_add(radius=mk["radius"], location=mk["position"], segments=24, ring_count=12)
    obj = bpy.context.active_object
    obj.name = mk["name"]
    bpy.ops.object.shade_smooth()
    obj.data.materials.append(material(mk["name"], mk["color"], 1.0))

cam_data = bpy.data.cameras.new("camera")
cam_data.angle = math.radians(JOB["camera"]["view_angle"])
cam = link(bpy.data.objects.new("camera", cam_data))
cam.location = JOB["camera"]["position"]
target = link(bpy.data.objects.new("target", None))
target.location = JOB["camera"]["target"]
track = cam.constraints.new("TRACK_TO")
track.target = target
track.track_axis = "TRACK_NEGATIVE_Z"
track.up_axis = "UP_Y"
scene.camera = cam

for lab in JOB["labels"]:
    cu = bpy.data.curves.new(lab["text"], "FONT")
    cu.body = lab["text"]
    cu.size = lab["size"]
    cu.align_x = "CENTER"
    obj = link(bpy.data.objects.new("label " + lab["text"], cu))
    obj.location = lab["position"]
    c = obj.constraints.new("TRACK_TO")
    c.target = cam
    c.track_axis = "TRACK_Z"
    c.up_axis = "UP_Y"
    obj.data.materials.append(material("label", (0.05, 0.05, 0.05), 1.0))

sun = link(bpy.data.objects.new("sun", bpy.data.lights.new("sun", "SUN")))
sun.data.energy = 3.0
sun.rotation_euler = (math.radians(40), math.radians(10), math.radians(35))
fill = link(bpy.data.objects.new("fill", bpy.data.lights.new("fill", "SUN")))
fill.data.energy = 1.2
fill.rotation_euler = (math.radians(-50), math.radians(0), math.radians(200))

world = bpy.data.worlds.new("world")
world.use_nodes = True
bg = world.node_tree.nodes.get("Background")
bg.inputs[0].default_value = (1.0, 1.0, 1.0, 1.0)
bg.inputs[1].default_value = 0.9
scene.world = world

scene.render.engine = "CYCLES"
scene.cycles.device = "CPU"
scene.cycles.samples = JOB["samples"]
try:
    scene.cycles.use_denoising = True
except Exception:
    pass
scene.render.resolution_x, scene.render.resolution_y = JOB["size"]
scene.render.resolution_percentage = 100
scene.render.film_transparent = JOB["transparent"]
scene.render.image_settings.file_format = "PNG"
scene.render.image_settings.color_mode = "RGBA" if JOB["transparent"] else "RGB"
try:
    scene.view_settings.view_transform = "Standard"
except Exception:
    pass
for name in dir(scene.render):
    if name.startswith("use_stamp"):
        try:
            setattr(scene.render, name, False)
        except Exception:
            pass
scene.render.filepath = JOB["image"]
bpy.ops.render.render(write_still=True)
if JOB.get("blend"):
    bpy.ops.wm.save_as_mainfile(filepath=JOB["blend"])
print("GEOCUSP_BLENDER_DONE")
'''


def script_text(job_path) -> str:
    return "JOB_PATH = " + json.dumps(str(job_path)) + "\n" + SCRIPT


def render(scene: Scene, outdir, width: int = 1600, height: int = 1200, samples: int = 48, azimuth=None,
           elevation=None, zoom: float = 1.0, transparent: bool = False, labels: bool = True, timeout: float = 1800.0,
           cancel=None, tool_path: str | None = None, **_) -> dict:
    outdir = Path(outdir)
    data = outdir / f"{scene.key}-blender-data"
    data.mkdir(parents=True, exist_ok=True)
    scale = scene.size()
    image, blend = outdir / f"{scene.key}-blender.png", outdir / f"{scene.key}-blender.blend"
    job = {
        "meshes": [{"name": m.name, "vertices": m.vertices, "faces": m.faces, "color": list(m.color),
                    "opacity": m.opacity, "vertex_colors": m.vertex_colors, "smooth": m.smooth} for m in scene.meshes],
        "lines": [{"name": l.name, "pieces": line_pieces(l, scale), "color": list(l.color), "radius": l.radius}
                  for l in scene.lines],
        "markers": [{"name": mk.name, "position": list(mk.position), "radius": mk.radius, "color": list(mk.color)}
                    for mk in scene.markers],
        "labels": [{"text": mk.label, "position": [mk.position[0], mk.position[1], mk.position[2] + 0.035 * scale],
                    "size": 0.035 * scale} for mk in scene.markers if labels and mk.label],
        "camera": camera(scene, azimuth, elevation, zoom), "size": [int(width), int(height)], "samples": int(samples),
        "transparent": bool(transparent), "image": str(image), "blend": str(blend)}
    (data / "job.json").write_text(json.dumps(job))
    script = data / "render_blender.py"
    script.write_text(script_text(data / "job.json"))
    path = tool_path or tools.find("blender")
    if not path:
        return {"ok": False, "message": "Blender not found", "files": [str(script)], "image": None, "log": ""}
    outcome = tools.run(tools.command("blender", path) + ["--python", str(script)], cwd=data, timeout=timeout,
                        env=tools.headless_env(), cancel=cancel, log_path=data / "blender.log")
    ok = "GEOCUSP_BLENDER_DONE" in outcome.output and image.exists()
    files = [str(p) for p in (image, blend) if p.exists()]
    reason = "cancelled" if outcome.cancelled else "timed out" if outcome.timed_out else \
        f"failed (exit code {outcome.code}); see the log"
    return {"ok": ok, "image": str(image) if image.exists() else None, "files": files, "seconds": outcome.seconds,
            "log": outcome.output[-6000:], "message": "rendered" if ok else reason}
