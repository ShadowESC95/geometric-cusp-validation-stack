"""One entry point for every backend: render(scene, backend, folder, options)."""
from __future__ import annotations

import time
from dataclasses import asdict, dataclass
from pathlib import Path

from . import blender, cad, mpl, paraview, plotly_backend, tools, vtk_backend
from .scene import Scene, read_stl
from .scenes import SCENES, build, parse_param

BACKENDS = {
    "matplotlib": ("Matplotlib", "image", "always available; quick previews and the 2D figures"),
    "plotly": ("Plotly (interactive HTML)", "interactive", "rotate, zoom, hover and switch groups in a browser; "
                                                           "also the 2D figure"),
    "vtk": ("VTK, in this process", "image", "needs the vtk package and an OpenGL context"),
    "paraview": ("ParaView (pvbatch)", "image", "scientific render, and a .pvsm state to open in ParaView"),
    "blender": ("Blender (Cycles)", "image", "photorealistic render, and a .blend file"),
    "salome": ("SALOME (GEOM)", "cad", "exact solids: STEP, BREP, STL, study file"),
    "freecad": ("FreeCAD (Part)", "cad", "exact solids: STEP, BREP, STL, .FCStd document"),
}


@dataclass
class RenderOptions:
    width: int = 1600
    height: int = 1200
    samples: int = 48
    azimuth: float | None = None
    elevation: float | None = None
    zoom: float = 1.0
    transparent: bool = False
    labels: bool = True
    title: bool = True
    caption: bool = True
    dpi: int = 160
    deflection: float = 0.002
    gmsh: bool = False
    preview: bool = True
    timeout: float = 1800.0


def default_output_dir() -> Path:
    saved = tools.load_settings().get("output_dir")
    return Path(saved) if saved else Path.home() / "geocusp-renders"


def available_backends(settings: dict | None = None) -> dict:
    """For each backend: (available, reason)."""
    out = {"matplotlib": (True, "")}
    out["plotly"] = (plotly_backend.available(), "" if plotly_backend.available() else "the plotly package is not "
                                                                                        "installed")
    out["vtk"] = (vtk_backend.available(), "" if vtk_backend.available() else "the vtk package is not installed")
    for key, tool in (("paraview", "pvbatch"), ("blender", "blender"), ("salome", "salome"), ("freecad", "freecad")):
        found = tools.find(tool, settings) is not None
        out[key] = (found, "" if found else f"{tool} not found (set its path in the Backends page or GEOCUSP_"
                                            f"{tool.upper()})")
    return out


def scene_params(key: str, given: dict | None = None) -> dict:
    """The parameters of a scene, with defaults filled in and values converted to their types."""
    spec = SCENES[key]
    given = dict(given or {})
    return {p.name: parse_param(p, given.get(p.name, p.default)) for p in spec.params}


def render(target, backend: str, outdir=None, options: RenderOptions | None = None, params: dict | None = None,
           cancel=None, settings: dict | None = None) -> dict:
    """Render a scene (a Scene, or the key of one in SCENES) with one backend. Returns a dictionary with ok, image,
    files, seconds, log, message."""
    options = options or RenderOptions()
    outdir = Path(outdir) if outdir else default_output_dir()
    outdir.mkdir(parents=True, exist_ok=True)
    start = time.time()
    key = target if isinstance(target, str) else target.key
    if backend not in BACKENDS:
        raise ValueError("backend must be one of " + ", ".join(BACKENDS))
    if key == "lplane":
        if backend not in ("matplotlib", "plotly"):
            return {"ok": False, "backend": backend, "image": None, "files": [], "seconds": 0.0, "log": "",
                    "message": "the L-plane figure is two-dimensional: use matplotlib or plotly"}
        p = scene_params(key, params)
        if backend == "plotly":
            result = plotly_backend.render(None, outdir, options.width, options.height, lplane=p)
            result.update(backend=backend, scene=key, seconds=time.time() - start)
            return result
        image = mpl.render(None, outdir / "lplane-matplotlib.png", options.width, options.height, options.dpi,
                           lplane=p)
        return {"ok": True, "backend": backend, "image": str(image), "files": [str(image)],
                "seconds": time.time() - start, "log": "", "message": "rendered", "scene": key}
    scene = target if isinstance(target, Scene) else build(key, **scene_params(key, params))
    scene.save_json(outdir / f"{scene.key}-scene.json")
    common = dict(width=options.width, height=options.height, azimuth=options.azimuth, elevation=options.elevation,
                  zoom=options.zoom, transparent=options.transparent, labels=options.labels, cancel=cancel)
    if backend == "matplotlib":
        image = mpl.render(scene, outdir / f"{scene.key}-matplotlib.png", options.width, options.height, options.dpi,
                           options.labels, options.azimuth, options.elevation, options.zoom, options.transparent,
                           options.title, options.caption)
        result = {"ok": True, "image": str(image), "files": [str(image)], "log": "", "message": "rendered"}
    elif backend == "plotly":
        result = plotly_backend.render(scene, outdir, options.width, options.height, options.labels, options.azimuth,
                                       options.elevation, options.zoom, options.title, options.caption)
    elif backend == "vtk":
        if not vtk_backend.available():
            result = {"ok": False, "image": None, "files": [], "log": "", "message": "the vtk package is not installed"}
        else:
            try:
                result = vtk_backend.render(scene, outdir, **common)
            except Exception as error:                      # no OpenGL context, for example
                result = {"ok": False, "image": None, "files": [], "log": repr(error), "message": f"VTK failed: {error}"}
    elif backend == "paraview":
        result = paraview.render(scene, outdir, title=options.title, timeout=options.timeout,
                                 tool_path=tools.find("pvbatch", settings), **common)
    elif backend == "blender":
        result = blender.render(scene, outdir, samples=options.samples, timeout=options.timeout,
                                tool_path=tools.find("blender", settings), **common)
    else:
        runner = cad.render_salome if backend == "salome" else cad.render_freecad
        result = runner(scene, outdir, deflection=options.deflection, gmsh=options.gmsh, timeout=options.timeout,
                        cancel=cancel, tool_path=tools.find(backend, settings))
        if result.get("ok") and options.preview and result.get("stl"):
            preview = Scene(f"{scene.key}-{backend}-export", f"{scene.title}: exported solids ({BACKENDS[backend][0]})",
                            "The STL written by the CAD export, read back and drawn.", [read_stl(result["stl"])],
                            view=dict(scene.view))
            image = mpl.render(preview, outdir / f"{scene.key}-{backend}-preview.png", 1200, 900, 130,
                               labels=False, caption=True)
            result["image"] = str(image)
            result["files"] = list(result["files"]) + [str(image)]
    result.setdefault("seconds", time.time() - start)
    result.update(backend=backend, scene=scene.key, outdir=str(outdir))
    return result


def options_dict(options: RenderOptions) -> dict:
    return asdict(options)
