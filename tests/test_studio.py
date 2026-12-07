"""The desktop window: the explorer's fields and solvers, the worker, and every page (when a display exists)."""
import json
import subprocess
import sys
import time

import numpy as np
import pytest

from geocusp.studio import fields as F
from geocusp.studio import jobs, worker


def test_position_field_frame_and_cones():
    """In the coordinates adapted to the square the interval is t^2 - x^2 - y^2 - u^2, so each cusp lies on its own
    cone; Newton finds a point where two cones meet."""
    X, c, Fr, n = F.square_frame("--", 1.1)
    eta = np.diag([1.0, -1.0, -1.0, -1.0])
    basis = np.vstack([Fr, n])
    assert np.allclose(basis @ eta @ basis.T, np.diag([1.0, -1.0, -1.0, -1.0]), atol=1e-10)
    f = F.position_field()
    for i, x in enumerate(X, start=1):
        coords = np.linalg.solve(basis.T, x - c)
        assert abs(float(f.zero_sets[f"cone of x{i}"](coords[None, :])[0])) < 1e-9
    out = F.newton([f.zero_sets["cone of x1"], f.zero_sets["cone of x2"]], [0.1, 0.2, 0.0, 0.0], [0, 1])
    assert out["converged"] and out["residual"] < 1e-9


def test_roots_rotation_and_vti(tmp_path):
    g = F.custom_field(1, "x1**2 - 1", "x1**2 - 1")
    t = np.linspace(-2, 2, 401)
    roots = F.roots_on_line(g.zero_sets["x1**2 - 1"], t[:, None], t)
    assert np.allclose(sorted(roots), [-1.0, 1.0], atol=1e-10)
    V = F.tesseract_object().vertices
    R = F.rotate(V, [0.3, -0.2, 0.5, 0.1, 0.7, -0.4])
    assert np.allclose(np.linalg.norm(R, axis=1), np.linalg.norm(V, axis=1))
    F.write_vti(tmp_path / "a.vti", [(0.0, 1.0), (0.0, 2.0)], [3, 4], {"v": np.arange(12.0).reshape(3, 4)})
    vtk = pytest.importorskip("vtk")
    reader = vtk.vtkXMLImageDataReader()
    reader.SetFileName(str(tmp_path / "a.vti"))
    reader.Update()
    image = reader.GetOutput()
    assert image.GetDimensions() == (3, 4, 1)
    assert image.GetPointData().GetArray("v").GetValue(1 + 3 * 2) == 6.0      # x fastest: v[1, 2]


def test_worker_runs_a_task():
    out = subprocess.run([sys.executable, "-m", "geocusp.studio.worker"],
                         input=json.dumps({"target": "geocusp.studio.tasks:ping", "kwargs": {"x": 7}}),
                         capture_output=True, text=True, env=jobs._worker_env(), timeout=120)
    line = [l for l in out.stdout.splitlines() if l.startswith(worker.MARKER)][-1]
    payload = json.loads(line[len(worker.MARKER):])
    assert payload["status"] == "ok" and payload["result"]["x"] == 7


def test_studio_builds_every_page(tmp_path, monkeypatch):
    tk = pytest.importorskip("tkinter")
    from geocusp.render import api, tools

    monkeypatch.setattr(tools, "SETTINGS_FILE", tmp_path / "studio.json")
    monkeypatch.setattr(api, "default_output_dir", lambda: tmp_path / "renders")
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    from geocusp.studio.app import LEGACY, SECTIONS, StudioApp

    app = StudioApp(root, "explorer")
    try:
        for _, items in SECTIONS:
            for key, _ in items:
                app.show_page(key)
                root.update()
                assert key in LEGACY or type(app.pages[key]).__name__ != "Frame", f"{key} failed to build"
        ex = app.pages["explorer"]
        for mode in ("1D line", "2D slice", "3D slices", "4D rotation"):
            ex.mode.set(mode)
            ex.redraw()
            root.update()
            assert ex.results["view"] == mode.split()[0]
        double, render = app.pages["double"], app.pages["render"]
        double.run()
        render.outdir.set(str(tmp_path / "r"))
        render.width.set("320")
        render.height.set("240")
        render.backend.set("matplotlib")
        render.run()
        start = time.time()
        while (not double.results or not render.results) and time.time() - start < 300:
            root.update()
            time.sleep(0.05)
        assert "three_ways" in double.results and render.results.get("ok")
    finally:
        app.runner.cancel_all()
        root.destroy()
