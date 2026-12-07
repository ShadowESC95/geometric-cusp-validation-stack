"""ParaView backend: VTK XML files written here, a pvbatch script that renders them and saves a ParaView state."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import tools
from .scene import Scene, camera, line_pieces, uv_sphere


def write_vtp(path, points, polys=(), lines=(), rgb=None) -> Path:
    """An ASCII VTK XML PolyData file."""
    pts = np.asarray(points, float).reshape(-1, 3)

    def cells(groups):
        conn, offs, total = [], [], 0
        for g in groups:
            conn += [int(i) for i in g]
            total += len(g)
            offs.append(total)
        return conn, offs

    pconn, poffs = cells(polys)
    lconn, loffs = cells(lines)
    out = ['<?xml version="1.0"?>',
           '<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">', "<PolyData>",
           f'<Piece NumberOfPoints="{len(pts)}" NumberOfVerts="0" NumberOfLines="{len(loffs)}" '
           f'NumberOfStrips="0" NumberOfPolys="{len(poffs)}">']
    if rgb is not None:
        cols = np.clip(np.round(np.asarray(rgb, float) * 255), 0, 255).astype(int)
        out += ['<PointData Scalars="rgb">',
                '<DataArray type="UInt8" Name="rgb" NumberOfComponents="3" format="ascii">',
                " ".join(map(str, cols.ravel())), "</DataArray>", "</PointData>"]
    out += ["<Points>", '<DataArray type="Float32" NumberOfComponents="3" format="ascii">',
            " ".join(f"{x:.7g}" for x in pts.ravel()), "</DataArray>", "</Points>"]
    for tag, conn, offs in (("Lines", lconn, loffs), ("Polys", pconn, poffs)):
        if offs:
            out += [f"<{tag}>", '<DataArray type="Int32" Name="connectivity" format="ascii">', " ".join(map(str, conn)),
                    "</DataArray>", '<DataArray type="Int32" Name="offsets" format="ascii">', " ".join(map(str, offs)),
                    "</DataArray>", f"</{tag}>"]
    out += ["</Piece>", "</PolyData>", "</VTKFile>"]
    path = Path(path)
    path.write_text("\n".join(out))
    return path


def export_vtp(scene: Scene, directory) -> list:
    """Write every object of the scene as a .vtp file; return their descriptions for the render script."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    scale = scene.size()
    objects = []
    for k, m in enumerate(scene.meshes):
        f = write_vtp(directory / f"mesh{k:02d}.vtp", m.vertices, polys=m.faces, rgb=m.vertex_colors)
        objects.append({"name": m.name, "file": str(f), "kind": "mesh", "color": list(m.color), "opacity": m.opacity,
                        "rgb": m.vertex_colors is not None, "smooth": m.smooth})
    for k, l in enumerate(scene.lines):
        pieces = line_pieces(l, scale)
        pts, idx = [], []
        for piece in pieces:
            idx.append(list(range(len(pts), len(pts) + len(piece))))
            pts += piece
        f = write_vtp(directory / f"line{k:02d}.vtp", pts, lines=idx)
        objects.append({"name": l.name, "file": str(f), "kind": "line", "color": list(l.color), "opacity": 1.0,
                        "radius": l.radius, "rgb": False})
    for k, mk in enumerate(scene.markers):
        v, faces = uv_sphere(mk.position, mk.radius, 20, 12)
        f = write_vtp(directory / f"marker{k:02d}.vtp", v, polys=faces)
        objects.append({"name": mk.name, "file": str(f), "kind": "marker", "color": list(mk.color), "opacity": 1.0,
                        "rgb": False, "smooth": True})
    return objects


SCRIPT = r'''
import json, math
from paraview.simple import *

JOB = json.load(open(JOB_PATH))
view = CreateView("RenderView")
view.ViewSize = JOB["size"]
for name, value in (("OrientationAxesVisibility", 0), ("UseColorPaletteForBackground", 0),
                    ("BackgroundColorMode", "Single Color"), ("Background", JOB["background"]),
                    ("EnableRenderOnInteraction", 0), ("UseFXAA", 1), ("DepthPeeling", 1),
                    ("MaximumNumberOfPeels", 8)):
    try:
        setattr(view, name, value)
    except Exception:
        pass
for obj in JOB["objects"]:
    src = XMLPolyDataReader(registrationName=obj["name"], FileName=[obj["file"]])
    if obj["kind"] == "line":
        src = Tube(registrationName=obj["name"] + " (tube)", Input=src)
        src.Radius = obj["radius"]
        src.NumberofSides = 18
    elif obj.get("smooth"):
        try:
            src = SurfaceNormals(registrationName=obj["name"] + " (normals)", Input=src)
        except NameError:
            src = GenerateSurfaceNormals(registrationName=obj["name"] + " (normals)", Input=src)
    disp = Show(src, view)
    if obj.get("rgb"):
        ColorBy(disp, ("POINTS", "rgb"))
        disp.MapScalars = 0
    else:
        disp.AmbientColor = obj["color"]
        disp.DiffuseColor = obj["color"]
    disp.Opacity = obj["opacity"]
    for name, value in (("Specular", 0.25), ("SpecularPower", 40.0)):
        try:
            setattr(disp, name, value)
        except Exception:
            pass
for k, lab in enumerate(JOB["labels"]):
    text = a3DText(registrationName="label %d" % k, Text=lab["text"])
    moved = Transform(registrationName="label %d placed" % k, Input=text)
    moved.Transform.Translate = lab["position"]
    moved.Transform.Rotate = lab["rotate"]
    moved.Transform.Scale = [lab["size"]] * 3
    d = Show(moved, view)
    d.AmbientColor = [0.08, 0.08, 0.08]
    d.DiffuseColor = [0.08, 0.08, 0.08]
if JOB.get("title"):
    title = Text(registrationName="title", Text=JOB["title"])
    td = Show(title, view)
    for name, value in (("WindowLocation", "Upper Left Corner"), ("FontSize", 22), ("Color", [0.1, 0.1, 0.1])):
        try:
            setattr(td, name, value)
        except Exception:
            pass
cam = JOB["camera"]
view.CameraPosition = cam["position"]
view.CameraFocalPoint = cam["target"]
view.CameraViewUp = cam["up"]
view.CameraViewAngle = cam["view_angle"]
Render(view)
SaveScreenshot(JOB["image"], view, ImageResolution=JOB["size"], TransparentBackground=int(JOB["transparent"]))
if JOB.get("state"):
    SaveState(JOB["state"])
print("GEOCUSP_PARAVIEW_DONE")
'''


def script_text(job_path) -> str:
    return "JOB_PATH = " + json.dumps(str(job_path)) + "\n" + SCRIPT


def render(scene: Scene, outdir, width: int = 1600, height: int = 1200, azimuth=None, elevation=None, zoom: float = 1.0,
           transparent: bool = False, labels: bool = True, title: bool = True, timeout: float = 600.0, cancel=None,
           tool_path: str | None = None, **_) -> dict:
    outdir = Path(outdir)
    data = outdir / f"{scene.key}-paraview-data"
    objects = export_vtp(scene, data)
    cam = camera(scene, azimuth, elevation, zoom)
    scale = scene.size()
    rotate = [90.0 - cam["elevation"], 0.0, cam["azimuth"] + 90.0]
    labels_out = [{"text": mk.label, "position": (np.asarray(mk.position) + [0, 0, 0.03 * scale]).tolist(),
                   "rotate": rotate, "size": 0.028 * scale} for mk in scene.markers if labels and mk.label]
    image, state = outdir / f"{scene.key}-paraview.png", outdir / f"{scene.key}-paraview.pvsm"
    job = {"size": [int(width), int(height)], "background": [1.0, 1.0, 1.0], "objects": objects, "labels": labels_out,
           "title": scene.title if title else "", "camera": cam, "image": str(image), "state": str(state),
           "transparent": bool(transparent)}
    (data / "job.json").write_text(json.dumps(job))
    script = data / "render_paraview.py"
    script.write_text(script_text(data / "job.json"))
    path = tool_path or tools.find("pvbatch")
    if not path:
        return {"ok": False, "message": "pvbatch not found", "files": [str(script)], "image": None, "log": ""}
    outcome = tools.run(tools.command("pvbatch", path) + [str(script)], cwd=data, timeout=timeout,
                        env=tools.headless_env(), cancel=cancel, log_path=data / "paraview.log")
    ok = "GEOCUSP_PARAVIEW_DONE" in outcome.output and image.exists()
    files = [str(p) for p in (image, state) if p.exists()]
    return {"ok": ok, "image": str(image) if image.exists() else None, "files": files, "seconds": outcome.seconds,
            "log": outcome.output[-6000:], "message": "rendered" if ok else _why(outcome)}


def _why(outcome) -> str:
    if outcome.cancelled:
        return "cancelled"
    if outcome.timed_out:
        return "timed out"
    return f"failed (exit code {outcome.code}); see the log"
