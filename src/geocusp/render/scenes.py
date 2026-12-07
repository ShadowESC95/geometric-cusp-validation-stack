"""The figures, as scenes built from the repository's own objects.

- ``light_square``: the light-like square in its three-dimensional span, with the light cones of the four cusps.
- ``octahedron``: the torus-invariant strata of G(2,4) behind the global resolved space (GATE_6_CLOSURE section 3).
- ``fan_section``: the fan at a cusp cut by the simplex w_a + w_b + w_c + w_d = 1.
- ``capped_cycle``: the (z, theta) part of the capped cycle, a pinched torus closed by the collapse at z = -1.
- ``lplane`` (two-dimensional, matplotlib only): the quarter-strip rule in the plane of L = log z.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .scene import PALETTE, Marker, Mesh, Polyline, Primitive, Scene, colormap, grid_faces

REGIONS = ("--", "+-", "-+")
CUSP_COLORS = {1: PALETTE["sky"], 2: PALETTE["orange"], 3: PALETTE["green"], 4: PALETTE["purple"]}


# --------------------------------------------------------------------------- the light-like square

def span_frame(region: str = "--", angle: float = 1.1):
    """The cusps x1..x4 of `real_square_twistors` and a map to coordinates (x, y, t) of their three-dimensional span,
    in which the restricted metric is t^2 - x^2 - y^2 (time drawn upwards)."""
    from .. import lorentzian_cusp as lc

    if region not in REGIONS:
        raise ValueError("region must be one of " + ", ".join(REGIONS))
    _, X = lc.real_square_twistors(region, angle)
    X = np.real(np.asarray(X, complex)).astype(float)
    eta = np.diag([1.0, -1.0, -1.0, -1.0])
    c = X.mean(axis=0)
    U = np.array([X[1] - X[0], X[2] - X[1], X[3] - X[2]])
    lam, V = np.linalg.eigh(U @ eta @ U.T)
    if np.min(np.abs(lam)) < 1e-10 * np.max(np.abs(lam)):
        raise ValueError("the span of the square is degenerate")
    F = (V.T @ U) / np.sqrt(np.abs(lam))[:, None]
    sig = np.sign(lam)
    order = np.argsort(-sig, kind="stable")
    F, sig = F[order], sig[order]
    if list(sig) != [1.0, -1.0, -1.0]:
        raise ValueError(f"unexpected signature of the span: {sig}")

    def coords(P):
        xi = np.array([sig[a] * (np.asarray(P, float) - c) @ eta @ F[a] for a in range(3)])
        return np.array([xi[1], xi[2], xi[0]])

    return X, coords


def light_square(region: str = "--", angle: float = 1.1, cone_extent: float = 0.55, nappes: str = "both",
                 diagonals: bool = True, extend_edges: bool = True, resolution: int = 48) -> Scene:
    X, coords = span_frame(region, angle)
    Q = [coords(P) for P in X]
    D = max(np.linalg.norm(a - b) for a in Q for b in Q)
    Rc = cone_extent * D
    n_phi, n_r = max(12, int(resolution)), max(3, int(resolution) // 6)
    signs = {"both": (1, -1), "future": (1,), "past": (-1,)}[nappes]
    meshes, prims = [], []
    for i, q in enumerate(Q, start=1):
        for s in signs:
            verts = [q.tolist()]
            for k in range(1, n_r + 1):
                r = Rc * k / n_r
                for j in range(n_phi):
                    ph = 2 * math.pi * j / n_phi
                    verts.append([q[0] + r * math.cos(ph), q[1] + r * math.sin(ph), q[2] + s * r])
            faces = [[0, 1 + j, 1 + (j + 1) % n_phi] for j in range(n_phi)]
            faces += [[f[0] + 1, f[1] + 1, f[2] + 1] for f in grid_faces(n_r, n_phi, wrap_cols=True)]
            meshes.append(Mesh(name=f"cone x{i} {'future' if s > 0 else 'past'}", vertices=verts, faces=faces,
                               color=CUSP_COLORS[i], opacity=0.24, group=f"cone x{i}"))
            prims.append(Primitive("cone", f"cone_x{i}", {"apex": q.tolist(), "axis": [0.0, 0.0, float(s)],
                                                           "height": Rc, "radius": Rc}))
    lines, markers = [], []
    for i in range(4):
        a, b = Q[i], Q[(i + 1) % 4]
        lines.append(Polyline(f"edge x{i + 1}-x{(i + 1) % 4 + 1}", [a.tolist(), b.tolist()], PALETTE["dark"],
                              radius=0.008 * D, width=2.6, group="edge"))
        prims.append(Primitive("cylinder", "edges", {"start": a.tolist(), "end": b.tolist(), "radius": 0.008 * D}))
        if extend_edges:
            d = b - a
            lines.append(Polyline(f"null line x{i + 1}-x{(i + 1) % 4 + 1} (before)", [(a - 0.45 * d).tolist(), a.tolist()],
                                  PALETTE["grey"], radius=0.003 * D, width=1.0, dashed=True, group="null line"))
            lines.append(Polyline(f"null line x{i + 1}-x{(i + 1) % 4 + 1} (after)", [b.tolist(), (b + 0.45 * d).tolist()],
                                  PALETTE["grey"], radius=0.003 * D, width=1.0, dashed=True, group="null line"))
    if diagonals:
        for i, j in ((0, 2), (1, 3)):
            lines.append(Polyline(f"diagonal x{i + 1}-x{j + 1}", [Q[i].tolist(), Q[j].tolist()], PALETTE["grey"],
                                  radius=0.004 * D, width=1.2, dashed=True, group="diagonal"))
    for i, q in enumerate(Q, start=1):
        markers.append(Marker(f"x{i}", q.tolist(), PALETTE["black"], radius=0.018 * D, label=f"x{i}", group="cusp"))
        prims.append(Primitive("sphere", "cusps", {"center": q.tolist(), "radius": 0.018 * D}))
    s_val = float(np.dot(X[2] - X[0], np.diag([1, -1, -1, -1]) @ (X[2] - X[0])))
    t_val = float(np.dot(X[3] - X[1], np.diag([1, -1, -1, -1]) @ (X[3] - X[1])))
    caption = ("The light-like square in its three-dimensional span, with the light cones of the four cusps "
               "(metric restricted to the span: t^2 - x^2 - y^2, time upwards). Each null edge is a common generator "
               "of the cones of its two endpoints: the two cones touch exactly along it. That tangency is why the "
               "polar divisor fails to have normal crossings along the edges.")
    legend = [(f"light cone of x{i}", CUSP_COLORS[i]) for i in range(1, 5)] + [("null edge", PALETTE["dark"])]
    return Scene("square", "The light-like square and its light cones", caption, meshes, lines, markers, prims, legend,
                 view={"azimuth": 38.0, "elevation": 16.0},
                 params={"region": region, "angle": angle, "s": s_val, "t": t_val, "cone_extent": cone_extent})


# --------------------------------------------------------------------------- the octahedron of strata

_B = np.array([[1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], float) / 2
OCTAHEDRON_LABELS = {(1, 2): "x2", (2, 3): "x3", (3, 4): "x4", (1, 4): "x1", (1, 3): "q13", (2, 4): "q24"}
SQUARE_EDGES = {((1, 2), (2, 3)), ((2, 3), (3, 4)), ((3, 4), (1, 4)), ((1, 2), (1, 4))}


def octahedron_vertex(i: int, j: int) -> np.ndarray:
    """The fixed point (ij) as a vertex of Delta(2,4) in three dimensions: q13 on top, q24 below, the cusps around."""
    e = np.zeros(4)
    e[i - 1] = e[j - 1] = 1
    u = _B @ e
    return np.array([u[0], u[2], u[1]])


def octahedron_strata():
    """The six fixed points, the twelve invariant lines and the eight invariant planes (alpha and beta)."""
    pairs = [(i, j) for i in range(1, 5) for j in range(i + 1, 5)]
    edges = [(a, b) for k, a in enumerate(pairs) for b in pairs[k + 1:] if set(a) & set(b)]
    alpha = {f"alpha({i})": [p for p in pairs if i in p] for i in range(1, 5)}
    beta = {f"beta({''.join(map(str, t))})": [p for p in pairs if set(p) <= set(t)]
            for t in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))}
    return pairs, edges, alpha, beta


def _outward(tri):
    a, b, c = (np.asarray(v, float) for v in tri)
    if np.dot(np.cross(b - a, c - a), a + b + c) < 0:
        return [tri[0], tri[2], tri[1]]
    return list(tri)


def octahedron(inner_squares: bool = False, mirror_plane: bool = True, faces: bool = True) -> Scene:
    pairs, edges, alpha, beta = octahedron_strata()
    P = {p: octahedron_vertex(*p) for p in pairs}
    meshes, lines, markers, prims = [], [], [], []
    for name, family, colour in (("alpha planes", alpha, PALETTE["green"]), ("beta planes", beta, PALETTE["purple"])):
        verts, tris = [], []
        for face in family.values():
            tri = _outward([P[p].tolist() for p in face])
            tris.append([len(verts), len(verts) + 1, len(verts) + 2])
            verts += tri
            prims.append(Primitive("polygon", name.replace(" ", "_"), {"vertices": tri, "faces": [[0, 1, 2]]}))
        if faces:
            meshes.append(Mesh(name, verts, tris, colour, opacity=0.38, smooth=False, group=name))
    solid = [_outward([P[p].tolist() for p in face]) for face in list(alpha.values()) + list(beta.values())]
    flat = [v for tri in solid for v in tri]
    prims.append(Primitive("polyhedron", "octahedron", {"vertices": flat,
                                                        "faces": [[3 * k, 3 * k + 1, 3 * k + 2] for k in range(8)]}))
    for a, b in edges:
        square = (a, b) in SQUARE_EDGES or (b, a) in SQUARE_EDGES
        lines.append(Polyline(f"line {OCTAHEDRON_LABELS[a]}-{OCTAHEDRON_LABELS[b]}", [P[a].tolist(), P[b].tolist()],
                              PALETTE["orange"] if square else PALETTE["dark"], radius=0.022 if square else 0.012,
                              width=3.2 if square else 1.6, group="square edge" if square else "cusp-q line"))
        prims.append(Primitive("cylinder", "square_edges" if square else "cusp_q_lines",
                               {"start": P[a].tolist(), "end": P[b].tolist(), "radius": 0.022 if square else 0.012}))
    if inner_squares:
        for name, cyc in (("Q(12|34)", [(1, 3), (1, 4), (2, 4), (2, 3)]), ("Q(14|23)", [(1, 2), (1, 3), (3, 4), (2, 4)])):
            lines.append(Polyline(name, [P[p].tolist() for p in cyc], PALETTE["grey"], radius=0.006, width=1.0,
                                  dashed=True, closed=True, group="inner square"))
    if mirror_plane:
        h = 1.25
        meshes.append(Mesh("equatorial plane", [[-h, -h, 0], [h, -h, 0], [h, h, 0], [-h, h, 0]], [[0, 1, 2], [0, 2, 3]],
                           PALETTE["sky"], opacity=0.10, smooth=False, group="mirror"))
    for p in pairs:
        cusp = p in ((1, 2), (2, 3), (3, 4), (1, 4))
        markers.append(Marker(OCTAHEDRON_LABELS[p], P[p].tolist(), PALETTE["blue"] if cusp else PALETTE["vermillion"],
                              radius=0.055, label=OCTAHEDRON_LABELS[p], group="cusp" if cusp else "quad-cut point"))
        prims.append(Primitive("sphere", "fixed_points", {"center": P[p].tolist(), "radius": 0.055}))
    caption = ("The torus-invariant strata of G(2,4), drawn on the octahedron Delta(2,4). Vertices: the six fixed "
               "points, the four cusps on the equator and the points q13, q24 (null-separated from all four cusps) at "
               "the poles. Edges: the twelve invariant null lines, the four edges of the square on the equator and "
               "eight lines from the cusps to the poles. Faces: the eight alpha- and beta-planes. The global resolved "
               "space blows these up in order of dimension, with the (1,1,2) step on every line. The real structure "
               "acts as the reflection through the equator: it fixes the cusps and exchanges q13 with q24 and alpha- "
               "with beta-planes.")
    legend = [("cusp", PALETTE["blue"]), ("q13, q24", PALETTE["vermillion"]), ("edge of the square", PALETTE["orange"]),
              ("cusp to q line", PALETTE["dark"]), ("alpha-plane", PALETTE["green"]), ("beta-plane", PALETTE["purple"])]
    return Scene("octahedron", "The octahedron of strata", caption, meshes, lines, markers, prims, legend,
                 view={"azimuth": 28.0, "elevation": 18.0}, params={"inner_squares": inner_squares})


# --------------------------------------------------------------------------- the fan at a cusp

FAN_KINDS = {
    "global": "the global space (octahedral construction, 28 cones)",
    "first-attempt": "first attempt, (1,1,2) step on the square edges only (failed: 4 cones cross the tie hyperplane)",
    "cusp-13": "earlier cusp fan, 13 rays, fixed rays first (chart-dependent)",
    "cusp-13-pairs-first": "earlier cusp fan, mirror pairs first (not symmetric)",
}


def fan_cones(kind: str = "global") -> list:
    from .. import pinch_regions as pr

    if kind in ("global", "first-attempt"):
        steps = pr.OCTAHEDRAL_STEPS if kind == "global" else pr.OCTAHEDRAL_STEPS_EDGES_ONLY
        fan = [((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
        for step in steps:
            for v in step:
                fan = pr._star(fan, v)
        return [tuple(tuple(int(x) for x in v) for v in c) for c in fan]
    if kind == "cusp-13":
        return [tuple(tuple(int(x) for x in v) for v in c) for c in pr.cusp_fan(pr.CUSP_RAYS_FIXED_FIRST)]
    if kind == "cusp-13-pairs-first":
        return [tuple(tuple(int(x) for x in v) for v in c) for c in pr.cusp_fan(pr.CUSP_RAYS_PAIRS_FIRST)]
    raise ValueError("kind must be one of " + ", ".join(FAN_KINDS))


def simplex_point(v) -> np.ndarray:
    v = np.asarray(v, float)
    return _B @ (v / v.sum())


def tie(v) -> int:
    return v[0] + v[3] - v[1] - v[2]


def fan_section(kind: str = "global", explode: float = 0.22, tie_plane: bool = True, label_rays: str = "corners",
                opacity: float = 0.82) -> Scene:
    fan = fan_cones(kind)
    sides = {"log pole (w_a + w_d >= w_b + w_c)": ([], [], PALETTE["blue"]),
             "no pole (w_a + w_d <= w_b + w_c)": ([], [], PALETTE["orange"]),
             "crosses the tie hyperplane": ([], [], PALETTE["vermillion"])}
    keys = list(sides)
    prims = []
    for cone in fan:
        ties = [tie(v) for v in cone]
        side = keys[0] if min(ties) >= 0 else keys[1] if max(ties) <= 0 else keys[2]
        pts = [simplex_point(v) for v in cone]
        cen = sum(pts) / 4
        pts = [cen + (1 - explode) * (p - cen) for p in pts]
        verts, tris, _ = sides[side]
        base = len(verts)
        for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            a, b, c = (pts[i] for i in f)
            other = pts[({0, 1, 2, 3} - set(f)).pop()]
            if np.dot(np.cross(b - a, c - a), other - a) > 0:
                f = (f[0], f[2], f[1])
            tris.append([base + i for i in f])
        verts += [p.tolist() for p in pts]
        prims.append(Primitive("polyhedron", side.split(" (")[0].replace(" ", "_"),
                               {"vertices": [p.tolist() for p in pts],
                                "faces": [t[:] for t in [[x - base for x in tri] for tri in tris[-4:]]]}))
    meshes = [Mesh(name, verts, tris, colour, opacity=opacity, smooth=False, group=name)
              for name, (verts, tris, colour) in sides.items() if verts]
    if tie_plane:
        square = [simplex_point(v).tolist() for v in ((1, 1, 0, 0), (1, 0, 1, 0), (0, 0, 1, 1), (0, 1, 0, 1))]
        meshes.append(Mesh("tie hyperplane", square, [[0, 1, 2], [0, 2, 3]], PALETTE["yellow"], opacity=0.35,
                           smooth=False, group="tie hyperplane"))
    corners = {"a": (1, 0, 0, 0), "b": (0, 1, 0, 0), "c": (0, 0, 1, 0), "d": (0, 0, 0, 1)}
    lines = []
    for k, (n1, c1) in enumerate(corners.items()):
        for n2, c2 in list(corners.items())[k + 1:]:
            lines.append(Polyline(f"simplex edge {n1}{n2}", [simplex_point(c1).tolist(), simplex_point(c2).tolist()],
                                  PALETTE["grey"], radius=0.004, width=0.8, group="simplex"))
    rays = sorted({v for c in fan for v in c})
    markers = []
    names = {v: k for k, v in corners.items()}
    for v in rays:
        z_ray = tie(v) == 0 and v not in corners.values()
        label = names.get(v) if label_rays != "none" else None
        if label is None and z_ray and label_rays == "corners and rays carrying z":
            label = "(" + ",".join(map(str, v)) + ")"
        markers.append(Marker(str(v), simplex_point(v).tolist(), PALETTE["vermillion"] if z_ray else PALETTE["dark"],
                              radius=0.022 if z_ray else 0.016, label=label, group="z ray" if z_ray else "ray"))
    crossing = sum(1 for c in fan if min(tie(v) for v in c) < 0 < max(tie(v) for v in c))
    caption = (f"The fan at a cusp, {FAN_KINDS[kind]}, cut by the simplex w_a + w_b + w_c + w_d = 1: {len(fan)} cones on "
               f"{len(rays)} rays, each cone a tetrahedron (shrunk to show the cells). Blue cells lie where the form has "
               "a log pole, orange where it has none, red ones cross the tie hyperplane w_a + w_d = w_b + w_c (yellow), "
               "where normal crossings fail. Red points are the rays on which z is a coordinate.")
    legend = [(name, colour) for name, (verts, _, colour) in sides.items() if verts] + \
             [("tie hyperplane", PALETTE["yellow"]), ("ray carrying z", PALETTE["vermillion"])]
    return Scene("fan", "The fan at a cusp", caption, meshes, lines, markers, prims, legend,
                 view={"azimuth": 52.0, "elevation": 24.0},
                 params={"kind": kind, "cones": len(fan), "rays": len(rays), "crossing_cones": crossing})


# --------------------------------------------------------------------------- the capped cycle

def capped_cycle(p: complex = 0.3, colour: str = "Im z^p", chart: str = "geometric", n_phi: int = 160,
                 n_theta: int = 48, R: float = 1.0, r0: float = 0.42) -> Scene:
    p = complex(p)
    phis = np.linspace(-math.pi, math.pi, n_phi + 1)[1:-1]
    thetas = 2 * math.pi * np.arange(n_theta) / n_theta

    def value(phi):
        zp = np.exp(1j * p * phi)
        return {"Im z^p": zp.imag, "Re z^p": zp.real, "branch Im L / pi": phi / math.pi}[colour]

    verts, vals = [], []
    for phi in phis:
        r = r0 * math.sqrt(abs(math.cos(phi / 2)))
        for th in thetas:
            verts.append([(R + r * math.cos(th)) * math.cos(phi), (R + r * math.cos(th)) * math.sin(phi), r * math.sin(th)])
            vals.append(value(phi))
    faces = grid_faces(len(phis), n_theta, wrap_cols=True)
    for end, phi in ((len(verts), -math.pi), (len(verts) + 1, math.pi)):
        verts.append([-R, 0.0, 0.0])
        vals.append(value(phi))
    first, last = 0, (len(phis) - 1) * n_theta
    lo, hi = len(verts) - 2, len(verts) - 1
    faces += [[lo, first + (j + 1) % n_theta, first + j] for j in range(n_theta)]
    faces += [[hi, last + j, last + (j + 1) % n_theta] for j in range(n_theta)]
    bound = max(abs(v) for v in vals) or 1.0
    cols = colormap(vals, "coolwarm", -bound, bound)
    mesh = Mesh("capped cycle", verts, faces, PALETTE["grey"], opacity=1.0, vertex_colors=cols, group="cycle")
    circle = [[R * math.cos(t), R * math.sin(t), 0.0] for t in np.linspace(-math.pi, math.pi, 181)]
    lines = [Polyline("unit circle of z", circle, PALETTE["dark"], radius=0.006, width=1.0, dashed=True, group="circle")]
    geometric = chart == "geometric"
    markers = [Marker("cap", [-R - 0.08, 0.0, 0.0], PALETTE["black"], radius=0.03,
                      label="cap: z = -1" if geometric else "cap: x = 1, rho = 0", group="cap"),
               Marker("base", [R, 0.0, 0.0], PALETTE["dark"], radius=0.02, label="z = 1" if geometric else "x = -1",
                      group="base")]
    prims = [Primitive("mesh", "capped_cycle", {"vertices": verts, "faces": faces})]
    what = ("example 36's capped cycle: z runs once around the unit circle and the fibre circle, of radius "
            "proportional to |1 + z|^(1/2), collapses at the cap z = -1" if geometric else
            "the near-end Lorentzian chain: x runs around its loop and the transverse circle, of radius "
            "proportional to |1 - x|^(1/2), collapses at the cap x = 1, where rho = 0")
    caption = (f"The (z, theta) part of {what}. Colour: {colour} on the principal branch, p = {p.real:g}"
               f"{'' if p.imag == 0 else f' + {p.imag:g}i'}. It jumps across the cap, exactly where the circle has "
               "collapsed, so the cut leaves no boundary: the cycle is closed for the local system of z^p. On the "
               "cover where log z is single-valued it is a 2-sphere, and it generates the homology there.")
    return Scene("cycle", "The capped cycle", caption, [mesh], lines, markers, prims,
                 [(f"{colour} < 0", (0.230, 0.299, 0.754)), (f"{colour} > 0", (0.706, 0.016, 0.150))],
                 view={"azimuth": -62.0, "elevation": 34.0}, params={"p": p, "colour": colour, "chart": chart})


# --------------------------------------------------------------------------- registry

@dataclass
class Param:
    name: str
    label: str
    kind: str
    default: object
    choices: tuple = ()
    low: float | None = None
    high: float | None = None


@dataclass
class SceneSpec:
    key: str
    title: str
    summary: str
    builder: object
    params: list = field(default_factory=list)
    two_d: bool = False


SCENES = {
    "square": SceneSpec("square", "Light-like square and light cones",
                        "The four cusps in their 3D span with their light cones; each null edge is where two cones touch.",
                        light_square,
                        [Param("region", "signs of the diagonals s, t", "choice", "--", REGIONS),
                         Param("angle", "shape of the square", "float", 1.1, low=0.2, high=2.9),
                         Param("cone_extent", "size of the cones", "float", 0.55, low=0.1, high=1.5),
                         Param("nappes", "nappes", "choice", "both", ("both", "future", "past")),
                         Param("diagonals", "show the diagonals", "bool", True),
                         Param("extend_edges", "extend the null lines", "bool", True),
                         Param("resolution", "cone resolution", "int", 48, low=12, high=160)]),
    "octahedron": SceneSpec("octahedron", "Octahedron of strata (global space)",
                            "Six fixed points, twelve null lines and eight planes of G(2,4): what the global space "
                            "blows up.", octahedron,
                            [Param("inner_squares", "show the two other inner squares", "bool", False),
                             Param("mirror_plane", "show the plane of the real structure", "bool", True),
                             Param("faces", "show the alpha/beta planes", "bool", True)]),
    "fan": SceneSpec("fan", "Fan at a cusp (cross-section)",
                     "The cones of the resolution at a cusp, cut by a simplex, coloured by the side of the tie "
                     "hyperplane.", fan_section,
                     [Param("kind", "which fan", "choice", "global", tuple(FAN_KINDS)),
                      Param("explode", "shrink cells", "float", 0.22, low=0.0, high=0.6),
                      Param("tie_plane", "show the tie hyperplane", "bool", True),
                      Param("label_rays", "labels", "choice", "corners", ("corners", "corners and rays carrying z", "none")),
                      Param("opacity", "cell opacity", "float", 0.82, low=0.1, high=1.0)]),
    "cycle": SceneSpec("cycle", "Capped cycle (pinched torus)",
                       "The (z, theta) part of the capped cycle; the branch of z^p jumps where the circle collapses.",
                       capped_cycle,
                       [Param("p", "exponent p", "complex", 0.3),
                        Param("colour", "colour by", "choice", "Im z^p", ("Im z^p", "Re z^p", "branch Im L / pi")),
                        Param("chart", "picture", "choice", "geometric", ("geometric", "lorentzian")),
                        Param("n_phi", "resolution around", "int", 160, low=24, high=480),
                        Param("n_theta", "resolution of the circle", "int", 48, low=8, high=160)]),
    "lplane": SceneSpec("lplane", "Quarter-strip rule (L-plane, 2D)",
                        "The strip |Im L| < pi, the two lips, the paths of the two one-sided limits and the quarter "
                        "strips whose poles change the collinear coefficient.", None,
                        [Param("beta", "position along the edge beta", "float", 0.3, low=0.005, high=0.95),
                         Param("poles", "poles L* (comma separated)", "text",
                               "1.2-1.5j, -1.5+1.5j, 1.0+1.5j, -1.0-1.5j, 0.5-4.0j, -0.5+4.5j"),
                         Param("compute", "compute the rule numerically", "bool", False),
                         Param("psi", "rotation psi (when computing)", "float", 0.05, low=0.005, high=0.9)],
                        two_d=True),
}


def build(key: str, **params) -> Scene:
    spec = SCENES[key]
    if spec.builder is None:
        raise ValueError(f"{key} is a two-dimensional figure; draw it with geocusp.render.mpl")
    return spec.builder(**params)


def parse_param(param: Param, text):
    """Turn a form value into the parameter's type."""
    if param.kind == "bool":
        return text if isinstance(text, bool) else str(text).strip().lower() in ("1", "true", "yes", "on")
    if param.kind == "int":
        return int(float(text))
    if param.kind == "float":
        return float(text)
    if param.kind == "complex":
        return complex(str(text).replace(" ", "").replace("i", "j"))
    return text
