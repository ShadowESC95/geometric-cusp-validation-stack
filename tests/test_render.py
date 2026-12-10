"""The figures: scene geometry, file formats, generated scripts, and the programs that draw them."""
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from geocusp.render import api as A
from geocusp.render import blender as BL
from geocusp.render import cad as CAD
from geocusp.render import paraview as PV
from geocusp.render import scene as SC
from geocusp.render import scenes as S
from geocusp.render import tools as T


def test_square_scene_edges_are_null_and_the_span_metric_is_minkowski():
    """In the span coordinates (x, y, t) the restricted metric is t^2 - x^2 - y^2: it reproduces every interval
    between cusps, and each edge is null, so it is a common generator of the cones of its two endpoints."""
    X, coords = S.span_frame("--", 1.1)
    Q = [coords(P) for P in X]
    m3 = lambda v: v[2] ** 2 - v[0] ** 2 - v[1] ** 2
    eta = np.diag([1.0, -1.0, -1.0, -1.0])
    for i in range(4):
        d = Q[(i + 1) % 4] - Q[i]
        assert abs(m3(d)) < 1e-9 * float(np.dot(d, d))
        for j in range(4):
            v4 = X[i] - X[j]
            assert abs(v4 @ eta @ v4 - m3(Q[i] - Q[j])) < 1e-9 * (1 + abs(v4 @ eta @ v4))
    scene = S.light_square()
    assert len(scene.markers) == 4 and sum(1 for l in scene.lines if l.group == "edge") == 4
    assert sum(1 for p in scene.primitives if p.kind == "cone") == 8


def test_octahedron_strata_and_the_real_structure():
    """Six fixed points, twelve lines, eight planes; the reflection through the equator fixes the cusps and exchanges
    q13 with q24 and the alpha-planes with the beta-planes, as the real structure does."""
    pairs, edges, alpha, beta = S.octahedron_strata()
    assert (len(pairs), len(edges), len(alpha), len(beta)) == (6, 12, 4, 4)
    P = {p: S.octahedron_vertex(*p) for p in pairs}
    mirror = lambda v: np.array([v[0], v[1], -v[2]])
    image = {p: next(q for q in pairs if np.allclose(P[q], mirror(P[p]))) for p in pairs}
    assert image[(1, 3)] == (2, 4) and all(image[c] == c for c in [(1, 2), (2, 3), (3, 4), (1, 4)])
    beta_faces = {frozenset(f) for f in beta.values()}
    assert all(frozenset(image[p] for p in f) in beta_faces for f in alpha.values())
    scene = S.octahedron()
    assert len(scene.markers) == 6 and len(scene.lines) == 12


def test_fan_section_tiles_the_simplex():
    """The cones of the global space cut the simplex into 28 tetrahedra that fill it exactly, none crossing the tie
    hyperplane; the first attempt has 4 crossing cones. Random interior points lie in exactly one cone."""
    vol = lambda pts: abs(np.linalg.det(np.array(pts[1:]) - pts[0])) / 6
    whole = vol([S.simplex_point(tuple(e)) for e in np.eye(4, dtype=int)])
    rng = np.random.default_rng(3)
    for kind, n_cones, crossing in (("global", 28, 0), ("first-attempt", 24, 4)):
        cones = S.fan_cones(kind)
        assert len(cones) == n_cones
        assert abs(sum(vol([S.simplex_point(v) for v in c]) for c in cones) - whole) < 1e-12
        assert S.fan_section(kind).params["crossing_cones"] == crossing
        for w in rng.random((60, 4)):
            inside = sum(1 for c in cones if np.all(np.linalg.solve(np.array(c, float).T, w) > 0))
            assert inside == 1


def test_capped_cycle_closes_at_the_cap():
    """The fibre circle collapses at z = -1, and the branch of z^p jumps exactly there."""
    m = S.capped_cycle(0.3, n_phi=60, n_theta=12).meshes[0]
    V = np.array(m.vertices)
    lo, hi = len(V) - 2, len(V) - 1
    assert np.allclose(V[lo], V[hi]) and np.allclose(V[lo], [-1.0, 0.0, 0.0])
    assert np.linalg.norm(np.array(m.vertex_colors[lo]) - np.array(m.vertex_colors[hi])) > 0.3


def test_vtp_and_stl_round_trip(tmp_path):
    scene = S.octahedron()
    objs = PV.export_vtp(scene, tmp_path / "vtp")
    piece = ET.parse(objs[0]["file"]).getroot().find("PolyData/Piece")
    assert int(piece.get("NumberOfPoints")) == len(scene.meshes[0].vertices)
    assert int(piece.get("NumberOfPolys")) == len(scene.meshes[0].faces)
    for o in objs:
        ET.parse(o["file"])
    back = SC.read_stl(SC.write_stl(scene.meshes, tmp_path / "o.stl"))
    assert len(back.faces) == sum(len(m.faces) for m in scene.meshes)
    vtk = pytest.importorskip("vtk")
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(objs[0]["file"])
    reader.Update()
    assert reader.GetOutput().GetNumberOfPoints() == len(scene.meshes[0].vertices)


def test_generated_scripts_compile(tmp_path):
    from geocusp.studio import explorer

    compile(PV.script_text(tmp_path / "job.json"), "paraview", "exec")
    compile(BL.script_text(tmp_path / "job.json"), "blender", "exec")
    compile("JOB_PATH = 'job.json'\n" + CAD.SALOME_SCRIPT, "salome", "exec")
    compile("JOB_PATH = 'job.json'\n" + CAD.FREECAD_SCRIPT, "freecad", "exec")
    compile(explorer._PV_SCRIPT.format(vti="'a.vti'", arrays="['x']", image="'a.png'", state="'a.pvsm'",
                                       colours="['#000000']"), "explorer", "exec")


def test_matplotlib_draws_every_scene(tmp_path):
    for key in S.SCENES:
        r = A.render(key, "matplotlib", tmp_path, A.RenderOptions(width=400, height=300, dpi=80))
        assert r["ok"] and Path(r["image"]).stat().st_size > 1000


def test_tool_discovery(tmp_path, monkeypatch):
    """A program on the PATH is found and its version read; an environment variable overrides; a missing program
    is reported, not raised."""
    fake = tmp_path / "blender"
    fake.write_text("#!/bin/sh\necho 'Blender 9.8.7'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.setattr(T, "SETTINGS_FILE", tmp_path / "studio.json")
    assert T.find("blender", {}) == str(fake)
    assert T.version("blender", str(fake)) == "9.8.7"
    other = tmp_path / "other-blender"
    other.write_text("#!/bin/sh\necho 'Blender 1.2.3'\n")
    other.chmod(0o755)
    monkeypatch.setenv("GEOCUSP_BLENDER", str(other))
    assert T.find("blender", {}) == str(other)
    rows = T.tool_status(probe_versions=False, settings={})
    assert {t.key for t in rows} == set(T.TOOLS)


@pytest.mark.parametrize("backend", ["paraview", "blender", "salome", "freecad"])
def test_external_programs(tmp_path, backend):
    """Each installed program really draws or exports a scene (skipped where it is not installed)."""
    tool = {"paraview": "pvbatch", "blender": "blender", "salome": "salome", "freecad": "freecad"}[backend]
    if T.find(tool) is None:
        pytest.skip(f"{tool} is not installed")
    r = A.render("octahedron", backend, tmp_path, A.RenderOptions(width=320, height=240, samples=4, timeout=600))
    assert r["ok"], r["message"] + "\n" + (r.get("log") or "")[-2000:]
    if backend in ("salome", "freecad"):
        assert any(f.endswith(".step") for f in r["files"])
    else:
        assert Path(r["image"]).stat().st_size > 1000


def test_plotly_writes_interactive_figures(tmp_path):
    """The Plotly backend: every 3D scene and the 2D L-plane figure as self-contained HTML."""
    pytest.importorskip("plotly")
    from geocusp.render import api

    for key in api.SCENES:
        out = api.render(key, "plotly", tmp_path, api.RenderOptions(width=600, height=450))
        assert out["ok"], (key, out["message"])
        html = Path(out["files"][0])
        assert html.suffix == ".html" and html.stat().st_size > 10_000
        text = html.read_text()
        assert "plotly" in text.lower()
