"""Run the Singular scripts of Lemma C (GATE_6_GLOBAL section 7; external/singular).

boundary_nonsnc.sing      where the boundary of the complement fails to have normal crossings: the four edges and
                          one point at infinity (prints `RESULT square k: 5 components, 4 lines, 1 points`)
boundary_resolution.sing  the cusps and that point blown up, the edges with weights (1,1,1,2): normal crossings in
                          all 31 charts, and three controls that must fail

Singular is found in GEOCUSP_SINGULAR, then in a path saved in Cusp Studio (the same settings file as
render.tools, read here so that the core does not import the render package), then on the PATH. A Singular installed
from a Python wheel (passagemath-singular) keeps its libraries next to the binary; SINGULARPATH is set to them.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[2] / "external" / "singular"


def _saved_path() -> str | None:
    base = os.environ.get("XDG_CONFIG_HOME") or str(Path.home() / ".config")
    try:
        saved = json.loads((Path(base) / "geocusp" / "studio.json").read_text()).get("tool_paths", {}).get("singular")
    except (OSError, ValueError, AttributeError):
        return None
    return saved if saved and Path(saved).exists() else None


def find_singular() -> str | None:
    env = os.environ.get("GEOCUSP_SINGULAR")
    if env and Path(env).exists():
        return env
    return _saved_path() or shutil.which("Singular")


def _environment(exe: str) -> dict:
    env = dict(os.environ)
    lib = Path(exe).resolve().parents[1] / "share" / "singular" / "LIB"
    if lib.is_dir():
        env["SINGULARPATH"] = str(lib)
    return env


def run(script: str, exe: str | None = None, timeout: float = 900.0) -> list:
    """The RESULT lines that one script prints (without the prefix)."""
    exe = exe or find_singular()
    if not exe:
        raise FileNotFoundError("Singular not found: put it on the PATH or set GEOCUSP_SINGULAR")
    path = SCRIPTS / script
    if not path.exists():
        raise FileNotFoundError(f"{path} is not available (installed without external/)")
    out = subprocess.run([exe, "-q", str(path)], capture_output=True, text=True, timeout=timeout,
                         env=_environment(exe)).stdout
    return [line[len("RESULT "):] for line in out.splitlines() if line.startswith("RESULT ")]


def boundary_report(exe: str | None = None) -> dict:
    """Both scripts, with the pass criteria of tests/test_boundary_resolution.py."""
    nonsnc = run("boundary_nonsnc.sing", exe)
    resolution = run("boundary_resolution.sing", exe)
    controls = [line for line in resolution if line.startswith("control")]
    total = next((line for line in resolution if line.startswith("total")), "")
    return {"singular": exe or find_singular(),
            "non_normal_crossing_locus": nonsnc,
            "locus_is_edges_and_one_point": len(nonsnc) == 2 and all("5 components, 4 lines, 1 points" in line
                                                                      for line in nonsnc),
            "resolution": total,
            "resolution_has_normal_crossings": total == "total: 31 charts with normal crossings, 0 without",
            "controls": controls,
            "controls_fail_as_they_must": (len(controls) == 3 and controls[0].endswith("dim of bad locus 1")
                                           and controls[1].endswith("dim of bad locus 1")
                                           and controls[2].startswith("control ordinary edge blow-up")
                                           and controls[2].endswith("dim of bad locus 3"))}
