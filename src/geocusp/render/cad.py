"""CAD backends: the scene's exact solids built in SALOME (GEOM) or FreeCAD (Part) and exported as STEP, BREP and STL.

Cones, cylinders, spheres and polyhedra are built exactly (not from triangles); a triangle mesh is exported only where
the object is a mesh (the capped cycle), and only by FreeCAD. Optionally Gmsh meshes the exported STEP surface.
"""
from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

from . import tools
from .scene import Scene

SALOME_SCRIPT = r'''
import json, math
import salome
salome.salome_init()
import GEOM
from salome.geom import geomBuilder

geompy = geomBuilder.New()
JOB = json.load(open(JOB_PATH))


def P(p):
    return geompy.MakeVertex(float(p[0]), float(p[1]), float(p[2]))


def V(d):
    return geompy.MakeVectorDXDYDZ(float(d[0]), float(d[1]), float(d[2]))


groups, skipped = {}, 0
for prim in JOB["primitives"]:
    k, q = prim["kind"], prim["params"]
    if k == "cone":
        shape = geompy.MakeCone(P(q["apex"]), V(q["axis"]), 0.0, q["radius"], q["height"])
        faces = geompy.ExtractShapes(shape, geompy.ShapeType["FACE"], True)
        if faces:                                       # a light cone is a surface: keep the conical face only
            shape = max(faces, key=lambda f: geompy.BasicProperties(f)[1])
    elif k == "cylinder":
        a, b = q["start"], q["end"]
        d = [b[i] - a[i] for i in range(3)]
        shape = geompy.MakeCylinder(P(a), V(d), q["radius"], math.sqrt(sum(x * x for x in d)))
    elif k == "sphere":
        shape = geompy.MakeSpherePntR(P(q["center"]), q["radius"])
    elif k in ("polyhedron", "polygon"):
        faces = [geompy.MakeFaceWires([geompy.MakePolyline([P(q["vertices"][i]) for i in f], True)], 1)
                 for f in q["faces"]]
        if k == "polyhedron":
            shell = geompy.MakeShell(faces)
            try:
                shape = geompy.MakeSolid([shell])
            except Exception:
                shape = shell
        else:
            shape = faces[0] if len(faces) == 1 else geompy.MakeCompound(faces)
    else:
        skipped += 1
        continue
    groups.setdefault(prim["group"], []).append(shape)
if not groups:
    raise SystemExit("no exact solids in this scene")
parts = []
for name, shapes in groups.items():
    compound = geompy.MakeCompound(shapes)
    geompy.addToStudy(compound, name)
    parts.append(compound)
whole = geompy.MakeCompound(parts)
geompy.addToStudy(whole, JOB["name"])
geompy.ExportSTEP(whole, JOB["step"])
geompy.ExportBREP(whole, JOB["brep"])
geompy.ExportSTL(whole, JOB["stl"], True, JOB["deflection"], True)
try:
    salome.myStudy.SaveAs(JOB["study"], False, False)
except Exception as error:
    print("study not saved:", error)
print("GEOCUSP_SALOME_DONE groups=%d skipped=%d" % (len(groups), skipped))
'''

FREECAD_SCRIPT = r'''
import json, math
import FreeCAD as App
import Part, Mesh

JOB = json.load(open(JOB_PATH))
doc = App.newDocument("geocusp")
Vec = App.Vector
groups, meshes = {}, []
for prim in JOB["primitives"]:
    k, q = prim["kind"], prim["params"]
    if k == "cone":
        shape = Part.makeCone(0.0, q["radius"], q["height"], Vec(*q["apex"]), Vec(*q["axis"]))
        shape = max(shape.Faces, key=lambda f: f.Area)  # a light cone is a surface: keep the conical face only
    elif k == "cylinder":
        a, b = Vec(*q["start"]), Vec(*q["end"])
        shape = Part.makeCylinder(q["radius"], (b - a).Length, a, b - a)
    elif k == "sphere":
        shape = Part.makeSphere(q["radius"], Vec(*q["center"]))
    elif k in ("polyhedron", "polygon"):
        vs = [Vec(*v) for v in q["vertices"]]
        faces = [Part.Face(Part.makePolygon([vs[i] for i in f] + [vs[f[0]]])) for f in q["faces"]]
        if k == "polyhedron":
            shell = Part.Shell(faces)
            try:
                shape = Part.Solid(shell)
            except Exception:
                shape = shell
        else:
            shape = faces[0] if len(faces) == 1 else Part.makeCompound(faces)
    elif k == "mesh":
        v = q["vertices"]
        m = Mesh.Mesh([[v[a], v[b], v[c]] for a, b, c in q["faces"]])
        meshes.append((prim["group"], m))
        continue
    else:
        continue
    groups.setdefault(prim["group"], []).append(shape)
shapes = []
for name, items in groups.items():
    compound = Part.makeCompound(items)
    doc.addObject("Part::Feature", name).Shape = compound
    shapes.append(compound)
for name, m in meshes:
    doc.addObject("Mesh::Feature", name).Mesh = m
total = Mesh.Mesh()
if shapes:
    whole = Part.makeCompound(shapes)
    whole.exportStep(JOB["step"])
    whole.exportBrep(JOB["brep"])
    try:
        import MeshPart
        total.addMesh(MeshPart.meshFromShape(Shape=whole, LinearDeflection=JOB["linear_deflection"],
                                             AngularDeflection=0.35, Relative=False))
    except Exception:
        pts, tris = whole.tessellate(JOB["linear_deflection"])
        total.addMesh(Mesh.Mesh([[pts[a], pts[b], pts[c]] for a, b, c in tris]))
for name, m in meshes:
    total.addMesh(m)
total.write(JOB["stl"])
doc.recompute()
doc.saveAs(JOB["fcstd"])
print("GEOCUSP_FREECAD_DONE shapes=%d meshes=%d" % (len(shapes), len(meshes)))
'''


def _job(scene: Scene, data: Path, stem: str, deflection: float, program: str) -> dict:
    return {"name": scene.key, "primitives": [asdict(p) for p in scene.primitives],
            "step": str(data.parent / f"{stem}.step"), "brep": str(data.parent / f"{stem}.brep"),
            "stl": str(data.parent / f"{stem}.stl"), "study": str(data.parent / f"{stem}.hdf"),
            "fcstd": str(data.parent / f"{stem}.FCStd"), "deflection": deflection,
            "linear_deflection": max(deflection, 1e-4) * 2.5 * scene.size(), "program": program}


def _gmsh(step: Path, data: Path, cancel=None) -> list:
    path = tools.find("gmsh")
    if not path or not step.exists():
        return []
    out = step.with_name(step.stem + "-gmsh.msh")
    outcome = tools.run([path, str(step), "-2", "-format", "msh4", "-o", str(out)], cwd=data, timeout=600,
                        env=tools.headless_env(), cancel=cancel, log_path=data / "gmsh.log")
    return [str(out)] if outcome.code == 0 and out.exists() else []


def render_salome(scene: Scene, outdir, deflection: float = 0.002, gmsh: bool = False, timeout: float = 900.0,
                  cancel=None, tool_path: str | None = None, **_) -> dict:
    outdir = Path(outdir)
    data = outdir / f"{scene.key}-salome-data"
    data.mkdir(parents=True, exist_ok=True)
    stem = f"{scene.key}-salome"
    job = _job(scene, data, stem, deflection, "salome")
    (data / "job.json").write_text(json.dumps(job))
    script = data / "build_salome.py"
    script.write_text("JOB_PATH = " + json.dumps(str(data / "job.json")) + "\n" + SALOME_SCRIPT)
    if not any(p.kind != "mesh" for p in scene.primitives):
        return {"ok": False, "message": "this scene has no exact solids for SALOME (try FreeCAD)", "files": [],
                "image": None, "log": ""}
    path = tool_path or tools.find("salome")
    if not path:
        return {"ok": False, "message": "SALOME not found", "files": [str(script)], "image": None, "log": ""}
    outcome = tools.run(tools.command("salome", path) + [str(script)], cwd=Path(path).parent, timeout=timeout,
                        env=tools.headless_env(), cancel=cancel, log_path=data / "salome.log")
    files = [p for p in (job["step"], job["brep"], job["stl"], job["study"]) if Path(p).exists()]
    if gmsh:
        files += _gmsh(Path(job["step"]), data, cancel)
    ok = "GEOCUSP_SALOME_DONE" in outcome.output and Path(job["step"]).exists()
    return {"ok": ok, "image": None, "files": files, "seconds": outcome.seconds, "log": outcome.output[-6000:],
            "message": "exported" if ok else ("cancelled" if outcome.cancelled else "failed; see the log"),
            "stl": job["stl"] if Path(job["stl"]).exists() else None}


def render_freecad(scene: Scene, outdir, deflection: float = 0.002, gmsh: bool = False, timeout: float = 900.0,
                   cancel=None, tool_path: str | None = None, **_) -> dict:
    outdir = Path(outdir)
    data = outdir / f"{scene.key}-freecad-data"
    data.mkdir(parents=True, exist_ok=True)
    stem = f"{scene.key}-freecad"
    job = _job(scene, data, stem, deflection, "freecad")
    (data / "job.json").write_text(json.dumps(job))
    script = data / "build_freecad.py"
    script.write_text("JOB_PATH = " + json.dumps(str(data / "job.json")) + "\n" + FREECAD_SCRIPT)
    path = tool_path or tools.find("freecad")
    if not path:
        return {"ok": False, "message": "FreeCAD not found", "files": [str(script)], "image": None, "log": ""}
    outcome = tools.run(tools.command("freecad", path) + [str(script)], cwd=data, timeout=timeout,
                        env=tools.headless_env(), cancel=cancel, log_path=data / "freecad.log")
    files = [p for p in (job["step"], job["brep"], job["stl"], job["fcstd"]) if Path(p).exists()]
    if gmsh:
        files += _gmsh(Path(job["step"]), data, cancel)
    ok = "GEOCUSP_FREECAD_DONE" in outcome.output and Path(job["fcstd"]).exists()
    return {"ok": ok, "image": None, "files": files, "seconds": outcome.seconds, "log": outcome.output[-6000:],
            "message": "exported" if ok else ("cancelled" if outcome.cancelled else "failed; see the log"),
            "stl": job["stl"] if Path(job["stl"]).exists() else None}
