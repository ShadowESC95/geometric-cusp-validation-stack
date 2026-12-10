"""Finding the external programs and running them without a window.

Each program is looked up, in order, in: an environment variable (GEOCUSP_BLENDER, GEOCUSP_PVBATCH, GEOCUSP_SALOME,
GEOCUSP_FREECAD, GEOCUSP_GMSH, ...), the paths saved by the desktop window, the PATH, and the usual install folders
(under the home directory, /opt and /usr). Nothing here depends on a particular machine.

The rendering and CAD programs are used for figures and geometry export only. The flow, structural and fire
solvers (OpenFOAM, Elmer, Code_Saturne, FDS) are detected and listed, but nothing in this repository uses them: the
integrals here are complex contour integrals and algebraic geometry, not flow, elasticity or combustion problems.
"""
from __future__ import annotations

import glob
import importlib.metadata
import importlib.util
import json
import os
import re
import shutil
import signal
import subprocess
import threading
import time
from dataclasses import asdict, dataclass
from pathlib import Path

HOME = Path.home()


def _config_dir() -> Path:
    base = os.environ.get("XDG_CONFIG_HOME") or str(HOME / ".config")
    return Path(base) / "geocusp"


SETTINGS_FILE = _config_dir() / "studio.json"


@dataclass
class ToolInfo:
    key: str
    name: str
    category: str
    purpose: str
    path: str | None = None
    version: str | None = None
    status: str = "not found"

    @property
    def found(self) -> bool:
        return self.path is not None

    def shown_path(self) -> str:
        if not self.path:
            return ""
        home = str(HOME)
        return "~" + self.path[len(home):] if self.path.startswith(home) else self.path

    def to_dict(self) -> dict:
        out = asdict(self)
        out["found"] = self.found
        return out


TOOLS = {
    "blender": ("Blender", "render", "photorealistic renders (Cycles) and a .blend file",
                ["blender"], ["{home}/opt/blender-*/blender", "/opt/blender*/blender", "/snap/bin/blender"]),
    "pvbatch": ("ParaView (pvbatch)", "render", "scientific renders and a ParaView state (.pvsm)",
                ["pvbatch"], ["{home}/opt/ParaView-*/bin/pvbatch", "/opt/ParaView-*/bin/pvbatch",
                              "/opt/paraview*/bin/pvbatch"]),
    "paraview": ("ParaView (window)", "render", "opens the saved .pvsm state",
                 ["paraview"], ["{home}/opt/ParaView-*/bin/paraview", "/opt/ParaView-*/bin/paraview"]),
    "salome": ("SALOME", "cad", "exact solids through GEOM: STEP, BREP, STL and a study file",
               ["salome"], ["{home}/opt/SALOME-*/salome", "/opt/SALOME-*/salome", "{home}/SALOME-*/salome"]),
    "freecad": ("FreeCAD", "cad", "exact solids through Part: STEP, BREP, STL and an .FCStd document",
                ["freecadcmd", "FreeCADCmd"], ["{home}/Applications/FreeCAD*.AppImage", "{home}/opt/FreeCAD*/bin/freecadcmd",
                                               "/opt/FreeCAD*/bin/freecadcmd", "{home}/opt/FreeCAD*.AppImage"]),
    "freecad-gui": ("FreeCAD (window)", "cad", "opens the saved .FCStd document",
                    ["freecad", "FreeCAD"], ["{home}/Applications/FreeCAD*.AppImage", "/opt/FreeCAD*/bin/freecad"]),
    "gmsh": ("Gmsh", "cad", "surface mesh of an exported STEP file", ["gmsh"], ["{home}/opt/gmsh*/bin/gmsh"]),
    "singular": ("Singular", "algebra", "normal crossings of the boundary of the complement (Lemma C, external/singular)",
                 ["Singular"], ["{home}/opt/Singular*/bin/Singular", "/opt/Singular*/bin/Singular",
                                "/usr/local/bin/Singular"]),
    "openfoam": ("OpenFOAM", "not used", "detected only: computational fluid dynamics", [],
                 ["/opt/openfoam*/etc/bashrc", "{home}/OpenFOAM/OpenFOAM-*/etc/bashrc", "/usr/lib/openfoam/openfoam*/etc/bashrc"]),
    "elmer": ("Elmer FEM", "not used", "detected only: finite elements, multiphysics",
              ["ElmerSolver", "ElmerGrid"], ["{home}/opt/elmer/bin/ElmerSolver", "{home}/opt/elmer/bin/ElmerGrid",
                                             "/opt/elmer*/bin/ElmerSolver"]),
    "code_saturne": ("Code_Saturne", "not used", "detected only: computational fluid dynamics",
                     ["code_saturne"], ["{home}/opt/code_saturne/bin/code_saturne", "/opt/code_saturne*/bin/code_saturne"]),
    "fds": ("FDS", "not used", "detected only: fire dynamics", ["fds"], ["{home}/FDS/FDS*/bin/fds", "/opt/FDS/FDS*/bin/fds"]),
    "smokeview": ("Smokeview", "not used", "detected only: viewer for FDS results",
                  ["smokeview", "launch-smokeview"], ["{home}/FDS/FDS*/smvbin/smokeview"]),
}

PYTHON_PACKAGES = {
    "numpy": "arrays", "scipy": "quadrature and special functions", "sympy": "exact algebra (fans, resolutions)",
    "mpmath": "high-precision checks", "python-flint": "Arb ball arithmetic (rigorous enclosures)",
    "matplotlib": "figures and the desktop window", "vtk": "in-process VTK renders", "Pillow": "image previews",
    "plotly": "interactive HTML figures and scene pages",
    "jax": "automatic differentiation of the contour", "pySecDec": "sector decomposition (outside check)",
}


def load_settings() -> dict:
    try:
        return json.loads(SETTINGS_FILE.read_text())
    except (OSError, ValueError):
        return {}


def save_settings(settings: dict) -> None:
    SETTINGS_FILE.parent.mkdir(parents=True, exist_ok=True)
    SETTINGS_FILE.write_text(json.dumps(settings, indent=1))


def find(key: str, settings: dict | None = None) -> str | None:
    """The path of a program, or None."""
    name, _, _, names, patterns = TOOLS[key]
    env = os.environ.get("GEOCUSP_" + key.upper().replace("-", "_"))
    if env and Path(env).exists():
        return env
    saved = (settings if settings is not None else load_settings()).get("tool_paths", {}).get(key)
    if saved and Path(saved).exists():
        return saved
    for n in names:
        hit = shutil.which(n)
        if hit:
            return hit
    for pattern in patterns:
        for hit in sorted(glob.glob(pattern.format(home=HOME)), reverse=True):
            if os.access(hit, os.X_OK) or hit.endswith("bashrc"):
                return hit
    return None


def command(key: str, path: str) -> list:
    """The command prefix that runs the program's batch mode."""
    if key == "freecad" and path.endswith(".AppImage"):
        return [path, "freecadcmd"]
    if key == "pvbatch":
        return [path, "--no-mpi", "--force-offscreen-rendering"]
    if key == "salome":
        return [path, "-t"]
    if key == "blender":
        return [path, "-b", "--factory-startup"]
    return [path]


def headless_env(extra: dict | None = None) -> dict:
    env = dict(os.environ)
    for k in ("DISPLAY", "WAYLAND_DISPLAY"):
        env.pop(k, None)
    env["QT_QPA_PLATFORM"] = "offscreen"
    env["FREECAD_QT_QPA_PLATFORM"] = "offscreen"
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    env.update(extra or {})
    return env


def _probe(cmd: list, timeout: float = 25.0) -> str:
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=headless_env())
        return (out.stdout + "\n" + out.stderr).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def version(key: str, path: str) -> str | None:
    if key == "blender":
        m = re.search(r"Blender\s+([\d.]+)", _probe([path, "--version"]))
    elif key in ("pvbatch", "paraview"):
        pv = path if key == "pvbatch" else str(Path(path).with_name("pvbatch"))
        m = re.search(r"version\s+([\d.]+)", _probe([pv, "--no-mpi", "--version"])) if Path(pv).exists() else None
    elif key in ("freecad", "freecad-gui"):
        m = re.search(r"FreeCAD\s+([\d.]+)", _probe(command("freecad", path) + ["--version"], 60.0))
    elif key == "gmsh":
        m = re.search(r"([\d]+\.[\d]+\.[\d]+)", _probe([path, "--version"]))
    elif key == "singular":
        m = re.search(r"version\s+([\d.]+)", _probe([path, "--version"]))
    elif key == "code_saturne":
        m = re.search(r"([\d]+\.[\d]+(?:\.[\d]+)?)", _probe([path, "info", "--version"]))
    else:
        m = re.search(r"(?:SALOME-|openfoam|OpenFOAM-)([\d.]+)", path)   # a folder name like FDS6 is not a version
    return m.group(1) if m else None


def tool_status(probe_versions: bool = True, settings: dict | None = None) -> list:
    out = []
    for key, (name, category, purpose, _, _) in TOOLS.items():
        info = ToolInfo(key, name, category, purpose)
        info.path = find(key, settings)
        if info.path:
            info.version = version(key, info.path) if probe_versions else None
            info.status = "found" if category != "not used" else "found (not used here)"
        out.append(info)
    return out


def package_status() -> list:
    rows = []
    for dist, purpose in PYTHON_PACKAGES.items():
        module = {"python-flint": "flint", "Pillow": "PIL", "pySecDec": "pySecDec"}.get(dist, dist)
        present = importlib.util.find_spec(module) is not None
        try:
            ver = importlib.metadata.version(dist) if present else None
        except importlib.metadata.PackageNotFoundError:
            ver = None
        rows.append({"package": dist, "purpose": purpose, "installed": present, "version": ver})
    return rows


@dataclass
class RunOutcome:
    code: int | None
    seconds: float
    output: str
    cancelled: bool = False
    timed_out: bool = False


def run(cmd: list, cwd=None, timeout: float = 900.0, env: dict | None = None, cancel: threading.Event | None = None,
        log_path=None) -> RunOutcome:
    """Run a program in its own process group, collecting its output; stop it on cancel or timeout."""
    start = time.time()
    proc = subprocess.Popen([str(c) for c in cmd], cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL, text=True, errors="replace", start_new_session=True)
    lines = []
    reader = threading.Thread(target=lambda: lines.extend(proc.stdout), daemon=True)
    reader.start()
    cancelled = timed_out = False
    while proc.poll() is None:
        if cancel is not None and cancel.is_set():
            cancelled = True
        elif time.time() - start > timeout:
            timed_out = True
        if cancelled or timed_out:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(proc.pid, sig)
                except (ProcessLookupError, PermissionError):
                    pass
                try:
                    proc.wait(timeout=5)
                    break
                except subprocess.TimeoutExpired:
                    continue
            break
        time.sleep(0.1)
    reader.join(timeout=5)
    output = "".join(lines)
    if log_path:
        Path(log_path).write_text(output)
    return RunOutcome(proc.returncode, time.time() - start, output, cancelled, timed_out)
