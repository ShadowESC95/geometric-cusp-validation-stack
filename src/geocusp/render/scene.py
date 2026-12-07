"""Plain geometry for figures, independent of the program that draws it.

A ``Scene`` holds triangle meshes, polylines and labelled points in three dimensions, with colours, opacities and a
caption saying what the picture shows. Every backend (matplotlib, VTK, ParaView, Blender) reads the same scene, so a
figure means the same thing whichever program renders it. ``Primitive`` entries describe the same objects as exact
solids (cones, cylinders, spheres, polyhedra) for the CAD backends (SALOME, FreeCAD).
"""
from __future__ import annotations

import json
import math
import struct
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

Color = tuple

# Okabe-Ito: distinguishable with every common form of colour blindness.
PALETTE = {
    "blue": (0.0, 0.447, 0.698), "orange": (0.902, 0.624, 0.0), "green": (0.0, 0.62, 0.451),
    "vermillion": (0.835, 0.369, 0.0), "purple": (0.8, 0.475, 0.655), "sky": (0.337, 0.706, 0.914),
    "yellow": (0.941, 0.894, 0.259), "black": (0.0, 0.0, 0.0), "grey": (0.6, 0.6, 0.6),
    "dark": (0.15, 0.15, 0.15), "white": (1.0, 1.0, 1.0),
}


@dataclass
class Mesh:
    name: str
    vertices: list
    faces: list
    color: Color = PALETTE["grey"]
    opacity: float = 1.0
    vertex_colors: list | None = None
    smooth: bool = True
    group: str = ""


@dataclass
class Polyline:
    name: str
    points: list
    color: Color = PALETTE["dark"]
    radius: float = 0.01
    width: float = 1.6
    dashed: bool = False
    closed: bool = False
    group: str = ""


@dataclass
class Marker:
    name: str
    position: list
    color: Color = PALETTE["black"]
    radius: float = 0.02
    label: str | None = None
    group: str = ""


@dataclass
class Primitive:
    """An exact solid for the CAD backends: kind is cone, cylinder, sphere, polyhedron, polygon or mesh."""
    kind: str
    group: str
    params: dict


@dataclass
class Scene:
    key: str
    title: str
    caption: str
    meshes: list = field(default_factory=list)
    lines: list = field(default_factory=list)
    markers: list = field(default_factory=list)
    primitives: list = field(default_factory=list)
    legend: list = field(default_factory=list)
    view: dict = field(default_factory=lambda: {"azimuth": 35.0, "elevation": 22.0})
    params: dict = field(default_factory=dict)

    def points(self) -> np.ndarray:
        chunks = [np.asarray(m.vertices, float).reshape(-1, 3) for m in self.meshes if len(m.vertices)]
        chunks += [np.asarray(l.points, float).reshape(-1, 3) for l in self.lines if len(l.points)]
        chunks += [np.asarray([m.position], float) for m in self.markers]
        return np.vstack(chunks) if chunks else np.zeros((1, 3))

    def bounds(self):
        pts = self.points()
        return pts.min(axis=0), pts.max(axis=0)

    def size(self) -> float:
        low, high = self.bounds()
        return float(np.linalg.norm(high - low)) or 1.0

    def to_dict(self) -> dict:
        return {"key": self.key, "title": self.title, "caption": self.caption,
                "meshes": [asdict(m) for m in self.meshes], "lines": [asdict(l) for l in self.lines],
                "markers": [asdict(m) for m in self.markers], "primitives": [asdict(p) for p in self.primitives],
                "legend": [[label, list(color)] for label, color in self.legend], "view": dict(self.view),
                "params": _plain(self.params)}

    @classmethod
    def from_dict(cls, data: dict) -> "Scene":
        return cls(key=data["key"], title=data["title"], caption=data["caption"],
                   meshes=[Mesh(**m) for m in data.get("meshes", [])],
                   lines=[Polyline(**l) for l in data.get("lines", [])],
                   markers=[Marker(**m) for m in data.get("markers", [])],
                   primitives=[Primitive(**p) for p in data.get("primitives", [])],
                   legend=[(label, tuple(color)) for label, color in data.get("legend", [])],
                   view=data.get("view", {}), params=data.get("params", {}))

    def save_json(self, path) -> Path:
        path = Path(path)
        path.write_text(json.dumps(self.to_dict(), indent=1))
        return path

    @classmethod
    def load_json(cls, path) -> "Scene":
        return cls.from_dict(json.loads(Path(path).read_text()))


def _plain(value):
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, complex):
        return [value.real, value.imag]
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    return value


# --------------------------------------------------------------------------- geometry helpers

def dash(points, dash_length: float, gap_length: float) -> list:
    """Split a polyline into dashes of the given length (for programs that cannot dash a tube)."""
    pts = np.asarray(points, float)
    pieces, current, remaining, drawing = [], [pts[0].tolist()], dash_length, True
    for a, b in zip(pts[:-1], pts[1:]):
        seg = b - a
        length = float(np.linalg.norm(seg))
        pos = 0.0
        while length - pos > remaining:
            pos += remaining
            point = (a + seg * (pos / length)).tolist()
            if drawing:
                current.append(point)
                pieces.append(current)
            current = [point]
            drawing = not drawing
            remaining = dash_length if drawing else gap_length
        remaining -= length - pos
        if drawing:
            current.append(b.tolist())
        else:
            current = [b.tolist()]
    if drawing and len(current) > 1:
        pieces.append(current)
    return pieces


def line_pieces(line: Polyline, scale: float) -> list:
    """The polyline as solid pieces: one piece, or its dashes; closed lines repeat their first point."""
    pts = list(line.points) + ([line.points[0]] if line.closed else [])
    if not line.dashed:
        return [pts]
    return dash(pts, 0.035 * scale, 0.025 * scale)


def uv_sphere(center, radius: float, nu: int = 16, nv: int = 10):
    """Vertices and triangles of a sphere."""
    c = np.asarray(center, float)
    verts = [c + radius * np.array([0.0, 0.0, 1.0])]
    for i in range(1, nv):
        th = math.pi * i / nv
        for j in range(nu):
            ph = 2 * math.pi * j / nu
            verts.append(c + radius * np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)]))
    verts.append(c + radius * np.array([0.0, 0.0, -1.0]))
    faces, last = [], len(verts) - 1
    ring = lambda i, j: 1 + (i - 1) * nu + (j % nu)
    for j in range(nu):
        faces.append([0, ring(1, j), ring(1, j + 1)])
        faces.append([last, ring(nv - 1, j + 1), ring(nv - 1, j)])
    for i in range(1, nv - 1):
        for j in range(nu):
            a, b, c2, d = ring(i, j), ring(i, j + 1), ring(i + 1, j), ring(i + 1, j + 1)
            faces += [[a, c2, d], [a, d, b]]
    return [v.tolist() for v in verts], faces


def grid_faces(rows: int, cols: int, wrap_cols: bool = False) -> list:
    """Triangles of a rows x cols vertex grid, optionally periodic in the column index."""
    faces = []
    last = cols if wrap_cols else cols - 1
    for i in range(rows - 1):
        for j in range(last):
            a, b = i * cols + j, i * cols + (j + 1) % cols
            c, d = (i + 1) * cols + j, (i + 1) * cols + (j + 1) % cols
            faces += [[a, c, d], [a, d, b]]
    return faces


# Moreland's diverging map, sampled; and a cyclic map for phases.
_COOLWARM = [(0.0, (0.230, 0.299, 0.754)), (0.25, (0.552, 0.690, 0.996)), (0.5, (0.865, 0.865, 0.865)),
             (0.75, (0.958, 0.604, 0.482)), (1.0, (0.706, 0.016, 0.150))]
_CYCLIC = [(0.0, (0.89, 0.85, 0.89)), (0.25, (0.36, 0.48, 0.78)), (0.5, (0.22, 0.12, 0.33)),
           (0.75, (0.72, 0.34, 0.28)), (1.0, (0.89, 0.85, 0.89))]


def colormap(values, name: str = "coolwarm", vmin: float | None = None, vmax: float | None = None) -> list:
    table = _CYCLIC if name == "cyclic" else _COOLWARM
    v = np.asarray(values, float)
    low = float(np.min(v)) if vmin is None else vmin
    high = float(np.max(v)) if vmax is None else vmax
    t = np.clip((v - low) / ((high - low) or 1.0), 0.0, 1.0)
    xs = np.array([x for x, _ in table])
    cols = np.array([c for _, c in table])
    return np.stack([np.interp(t, xs, cols[:, k]) for k in range(3)], axis=-1).tolist()


def camera(scene: Scene, azimuth: float | None = None, elevation: float | None = None, zoom: float = 1.0,
           view_angle: float = 30.0) -> dict:
    """Camera position, focal point and up vector for a view from the given azimuth and elevation (degrees)."""
    low, high = scene.bounds()
    target = (low + high) / 2
    radius = max(float(np.linalg.norm(high - low)) / 2, 1e-9)
    az = math.radians(scene.view.get("azimuth", 35.0) if azimuth is None else azimuth)
    el = math.radians(scene.view.get("elevation", 22.0) if elevation is None else elevation)
    distance = radius / math.sin(math.radians(view_angle) / 2) * 0.92 / max(zoom, 1e-3)
    direction = np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)])
    return {"position": (target + distance * direction).tolist(), "target": target.tolist(), "up": [0.0, 0.0, 1.0],
            "view_angle": view_angle, "distance": distance, "azimuth": math.degrees(az), "elevation": math.degrees(el)}


# --------------------------------------------------------------------------- STL

def write_stl(meshes, path, solid: str = "geocusp") -> Path:
    """Binary STL of the given meshes."""
    tris = []
    for m in meshes:
        v = np.asarray(m.vertices, float)
        for f in m.faces:
            tris.append(v[list(f)])
    path = Path(path)
    with open(path, "wb") as out:
        out.write(solid.encode()[:80].ljust(80, b" "))
        out.write(struct.pack("<I", len(tris)))
        for t in tris:
            n = np.cross(t[1] - t[0], t[2] - t[0])
            norm = np.linalg.norm(n)
            n = n / norm if norm > 0 else n
            out.write(struct.pack("<12fH", *n, *t[0], *t[1], *t[2], 0))
    return path


def read_stl(path) -> Mesh:
    """An STL file (binary or ASCII) as one mesh, with shared vertices merged."""
    data = Path(path).read_bytes()
    tris = []
    if data[:5].lower() == b"solid" and b"facet" in data[:400]:
        nums = [list(map(float, line.split()[1:4])) for line in data.decode(errors="ignore").splitlines()
                if line.strip().startswith("vertex")]
        tris = [nums[i:i + 3] for i in range(0, len(nums) - 2, 3)]
    else:
        count = struct.unpack("<I", data[80:84])[0]
        for k in range(count):
            vals = struct.unpack("<12fH", data[84 + 50 * k: 84 + 50 * (k + 1)])
            tris.append([vals[3:6], vals[6:9], vals[9:12]])
    index, verts, faces = {}, [], []
    for t in tris:
        face = []
        for p in t:
            key = tuple(round(x, 9) for x in p)
            if key not in index:
                index[key] = len(verts)
                verts.append(list(p))
            face.append(index[key])
        faces.append(face)
    return Mesh(name=Path(path).stem, vertices=verts, faces=faces, color=PALETTE["sky"], smooth=False)
