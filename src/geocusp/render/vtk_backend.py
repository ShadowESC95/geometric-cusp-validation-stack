"""In-process VTK backend (needs the vtk package and an OpenGL context: a display, or a VTK built for EGL/OSMesa)."""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np

from .scene import Scene, camera, line_pieces


def available() -> bool:
    import importlib.util

    return importlib.util.find_spec("vtk") is not None


def _polydata(points, polys=(), lines=(), rgb=None):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk

    pd = vtk.vtkPolyData()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.asarray(points, float).reshape(-1, 3), deep=True))
    pd.SetPoints(pts)
    for groups, setter in ((polys, pd.SetPolys), (lines, pd.SetLines)):
        if len(groups):
            cells = vtk.vtkCellArray()
            for g in groups:
                cells.InsertNextCell(len(g))
                for i in g:
                    cells.InsertCellPoint(int(i))
            setter(cells)
    if rgb is not None:
        arr = numpy_to_vtk(np.clip(np.round(np.asarray(rgb) * 255), 0, 255).astype(np.uint8), deep=True)
        arr.SetName("rgb")
        pd.GetPointData().SetScalars(arr)
    return pd


def render(scene: Scene, outdir, width: int = 1600, height: int = 1200, azimuth=None, elevation=None,
           zoom: float = 1.0, transparent: bool = False, labels: bool = True, **_) -> dict:
    import vtk

    start = time.time()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    image = outdir / f"{scene.key}-vtk.png"
    ren = vtk.vtkRenderer()
    ren.SetBackground(1, 1, 1)
    ren.SetUseDepthPeeling(1)
    ren.SetMaximumNumberOfPeels(8)
    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.SetAlphaBitPlanes(1)
    win.SetMultiSamples(0)
    win.AddRenderer(ren)
    win.SetSize(int(width), int(height))
    scale = scene.size()

    def actor(source, colour, opacity, scalars=False, tube=None, smooth=False):
        algo = source
        if tube is not None:
            t = vtk.vtkTubeFilter()
            t.SetInputData(source)
            t.SetRadius(tube)
            t.SetNumberOfSides(16)
            algo = t
        elif smooth:
            n = vtk.vtkPolyDataNormals()
            n.SetInputData(source)
            algo = n
        mapper = vtk.vtkPolyDataMapper()
        if isinstance(algo, vtk.vtkPolyData):
            mapper.SetInputData(algo)
        else:
            mapper.SetInputConnection(algo.GetOutputPort())
        mapper.SetScalarVisibility(1 if scalars else 0)
        if scalars:
            mapper.SetColorModeToDirectScalars()
        a = vtk.vtkActor()
        a.SetMapper(mapper)
        a.GetProperty().SetColor(*colour)
        a.GetProperty().SetOpacity(opacity)
        a.GetProperty().SetSpecular(0.25)
        ren.AddActor(a)
        return a

    for m in scene.meshes:
        actor(_polydata(m.vertices, polys=m.faces, rgb=m.vertex_colors), m.color, m.opacity,
              scalars=m.vertex_colors is not None, smooth=m.smooth)
    for l in scene.lines:
        pts, idx = [], []
        for piece in line_pieces(l, scale):
            idx.append(list(range(len(pts), len(pts) + len(piece))))
            pts += piece
        actor(_polydata(pts, lines=idx), l.color, 1.0, tube=l.radius)
    cam = camera(scene, azimuth, elevation, zoom)
    vcam = ren.GetActiveCamera()
    vcam.SetPosition(*cam["position"])
    vcam.SetFocalPoint(*cam["target"])
    vcam.SetViewUp(*cam["up"])
    vcam.SetViewAngle(cam["view_angle"])
    for mk in scene.markers:
        s = vtk.vtkSphereSource()
        s.SetCenter(*mk.position)
        s.SetRadius(mk.radius)
        s.SetThetaResolution(20)
        s.SetPhiResolution(12)
        s.Update()
        actor(s.GetOutput(), mk.color, 1.0, smooth=True)
        if labels and mk.label:
            text = vtk.vtkVectorText()
            text.SetText(mk.label)
            mapper = vtk.vtkPolyDataMapper()
            mapper.SetInputConnection(text.GetOutputPort())
            follower = vtk.vtkFollower()
            follower.SetMapper(mapper)
            follower.SetScale(0.045 * scale)
            follower.SetPosition(mk.position[0], mk.position[1], mk.position[2] + 0.03 * scale)
            follower.GetProperty().SetColor(0.08, 0.08, 0.08)
            follower.SetCamera(vcam)
            ren.AddActor(follower)
    ren.ResetCameraClippingRange()
    win.Render()
    grab = vtk.vtkWindowToImageFilter()
    grab.SetInput(win)
    grab.SetInputBufferTypeToRGBA() if transparent else grab.SetInputBufferTypeToRGB()
    grab.ReadFrontBufferOff()
    grab.Update()
    writer = vtk.vtkPNGWriter()
    writer.SetFileName(str(image))
    writer.SetInputConnection(grab.GetOutputPort())
    writer.Write()
    win.Finalize()
    ok = image.exists()
    return {"ok": ok, "image": str(image) if ok else None, "files": [str(image)] if ok else [],
            "seconds": time.time() - start, "log": "", "message": "rendered" if ok else "failed"}
