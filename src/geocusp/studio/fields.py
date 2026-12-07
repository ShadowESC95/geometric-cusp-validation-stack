"""Functions on R^n for the n-dimensional explorer, and objects of R^4 for the rotation view.

Fields: the integrand and the cross-ratio z on position space (Minkowski coordinates, or coordinates adapted to the
square: t, x, y in its span and u along the normal), the cusp-local model in (alpha, beta, rho), the real Lorentzian
slice of the twistor chart, and any expression typed in. Each field gives its value and the functions whose zero sets
matter (the light cones of the cusps, the cap z = -1, z = 1). Nothing here imports tkinter.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from ..render.scenes import Param

ETA = np.diag([1.0, -1.0, -1.0, -1.0])


@dataclass
class Field:
    key: str
    title: str
    axes: list
    ranges: list
    point: list
    value: object
    zero_sets: dict = field(default_factory=dict)
    quantity: str = "value"
    description: str = ""


def _sq(V):
    return V[..., 0] ** 2 - V[..., 1] ** 2 - V[..., 2] ** 2 - V[..., 3] ** 2


def square_frame(region: str = "--", angle: float = 1.1):
    """The cusps X (Minkowski coordinates), their centroid c, a Lorentz-orthonormal basis (t, x, y) of their span and
    the spacelike unit normal u: x0 = c + t f_t + x f_x + y f_y + u n has squared interval t^2 - x^2 - y^2 - u^2."""
    from .. import lorentzian_cusp as lc

    _, X = lc.real_square_twistors(region, angle)
    X = np.real(np.asarray(X, complex)).astype(float)
    c = X.mean(axis=0)
    U = np.array([X[1] - X[0], X[2] - X[1], X[3] - X[2]])
    lam, V = np.linalg.eigh(U @ ETA @ U.T)
    F = (V.T @ U) / np.sqrt(np.abs(lam))[:, None]
    sig = np.sign(lam)
    F = F[np.argsort(-sig, kind="stable")]
    _, _, vt = np.linalg.svd(F @ ETA)
    n = vt[-1]
    n = n / math.sqrt(abs(n @ ETA @ n))
    return X, c, F, n


def position_field(region: str = "--", angle: float = 1.1, frame: str = "adapted to the square",
                   quantity: str = "log10 |integrand|", p: float = 0.3) -> Field:
    X, c, F, n = square_frame(region, angle)
    s, t = _sq(X[2] - X[0]), _sq(X[3] - X[1])
    adapted = frame == "adapted to the square"
    basis = np.vstack([F, n]) if adapted else np.eye(4)
    origin = c if adapted else np.zeros(4)

    def invariants(P):
        x0 = origin + np.asarray(P, float) @ basis
        return [_sq(x0 - X[i]) for i in range(4)]

    def value(P):
        I1, I2, I3, I4 = invariants(P)
        with np.errstate(all="ignore"):
            z = I2 * I4 * s / (I1 * I3 * t)
            if quantity == "log10 |integrand|":
                return np.log10(np.abs(s * t) / np.abs(I1 * I2 * I3 * I4))
            if quantity == "log10 |z|":
                return np.log10(np.abs(z))
            if quantity == "z":
                return z
            return np.log10(np.abs(s * t) * np.abs(z) ** p / np.abs(I1 * I2 * I3 * I4))

    zeros = {f"cone of x{i + 1}": (lambda P, i=i: invariants(P)[i]) for i in range(4)}
    zeros["z = -1 (the cap)"] = lambda P: (lambda I: I[1] * I[3] * s + I[0] * I[2] * t)(invariants(P))
    zeros["z = 1"] = lambda P: (lambda I: I[1] * I[3] * s - I[0] * I[2] * t)(invariants(P))
    if adapted:
        Q = np.array([(x - c) @ ETA @ f * sgn for x in X for f, sgn in zip(F, (1, -1, -1))]).reshape(4, 3)
        D = max(np.linalg.norm(a - b) for a in Q for b in Q)
        axes, ranges, point = ["t", "x", "y", "u (normal)"], [(-0.9 * D, 0.9 * D)] * 3 + [(-0.6 * D, 0.6 * D)], [0.0] * 4
    else:
        D = max(np.linalg.norm(a - b) for a in X for b in X)
        axes = ["x^0", "x^1", "x^2", "x^3"]
        ranges = [(c[k] - 0.9 * D, c[k] + 0.9 * D) for k in range(4)]
        point = c.tolist()
    return Field("position", "Position space: the integrand and z", axes, ranges, point, value, zeros, quantity,
                 f"Four-dimensional position space of the square ({region}, shape {angle:g}); "
                 f"s = {s:.4g}, t = {t:.4g}. The light cones of the cusps are where the integrand blows up.")


def cusp_field(eta: float = 0.1, quantity: str = "log10 |reduced form|") -> Field:
    """The cusp-local model (s = -1): w = x02^2 = -alpha beta - rho, u1 = x01^2 = w - beta, u3 = x03^2 = w + alpha."""
    def parts(P):
        a, b, r = P[..., 0], P[..., 1], P[..., 2]
        w = -a * b - r
        return w, w - b, w + a, r

    def value(P):
        w, u1, u3, r = parts(P)
        with np.errstate(all="ignore"):
            if quantity == "log10 |z|":
                return np.log10(np.abs(-w / (u1 * u3)))
            if quantity == "z":
                return -w / (u1 * u3)
            return np.log10(np.abs(r) ** eta / np.abs(w * u1 * u3))

    zeros = {"cone of x2 (w = 0)": lambda P: parts(P)[0], "cone of x1 (u1 = 0)": lambda P: parts(P)[1],
             "cone of x3 (u3 = 0)": lambda P: parts(P)[2],
             "z = -1 (the cap)": lambda P: (lambda q: q[0] - q[1] * q[2])(parts(P))}
    return Field("cusp", "The cusp-local model", ["alpha", "beta", "rho"], [(-1.2, 1.2), (-0.5, 1.5), (0.0, 0.8)],
                 [-0.3, 0.4, 0.05], value, zeros, quantity,
                 "x0 = x2 + alpha p1 + beta p2 + y, rho = |y|^2 (s = -1). The edge segment is 0 < beta < 1 at "
                 "alpha = rho = 0.")


def twistor_field(quantity: str = "z") -> Field:
    """The real Lorentzian slice of the chart at x2: a, d real and c = -conj(b) (unit spinors, spacelike diagonals)."""
    def parts(P):
        a, d, br, bi = (P[..., k] for k in range(4))
        b2 = br * br + bi * bi
        return a, d, b2

    def value(P):
        a, d, b2 = parts(P)
        with np.errstate(all="ignore"):
            z = -b2 / (a * d) - 1
            if quantity == "log10 |z|":
                return np.log10(np.abs(z))
            if quantity == "log10 |form|":
                return -np.log10(np.abs(a * d * (a * d + b2)))
            return z

    zeros = {"a = 0 (cone of x1)": lambda P: parts(P)[0], "d = 0 (cone of x3)": lambda P: parts(P)[1],
             "ad - bc = 0 (cone of x2)": lambda P: (lambda q: q[0] * q[1] + q[2])(parts(P)),
             "z = 1": lambda P: (lambda q: q[2] + 2 * q[0] * q[1])(parts(P))}
    return Field("twistor", "The twistor chart, real slice", ["a", "d", "Re b", "Im b"],
                 [(-2.0, 2.0), (-2.0, 2.0), (-1.5, 1.5), (-1.5, 1.5)], [0.6, 0.6, 0.3, 0.2], value, zeros, quantity,
                 "A = Z1 + a Z3 + b Z4, B = Z2 + c Z3 + d Z4 with c = -conj(b): the real points of the chart. "
                 "1 + z = bc/(ad); the cone of x4 is at infinity of this chart; z = -1 is b = 0, a set of codimension two.")


SAFE = {name: getattr(np, name) for name in ("sin", "cos", "tan", "exp", "log", "log10", "sqrt", "abs", "arctan",
                                             "arctan2", "sinh", "cosh", "tanh", "real", "imag", "where", "maximum",
                                             "minimum", "sign", "floor", "hypot", "pi", "e")}


def custom_field(n: int = 3, expression: str = "x1**2 - x2**2 - x3**2",
                 zero_sets: str = "x1**2 - x2**2 - x3**2") -> Field:
    n = int(n)
    if not 1 <= n <= 8:
        raise ValueError("n must be between 1 and 8")
    code = compile(expression, "<expression>", "eval")
    zcodes = {z.strip(): compile(z.strip(), "<zero set>", "eval") for z in zero_sets.split(";") if z.strip()}

    def env(P):
        ns = dict(SAFE)
        ns.update({f"x{k + 1}": P[..., k] for k in range(n)})
        return ns

    def value(P):
        with np.errstate(all="ignore"):
            out = eval(code, {"__builtins__": {}}, env(np.asarray(P, float)))
        return np.broadcast_to(np.real(out), np.asarray(P).shape[:-1]).astype(float)

    zeros = {z: (lambda P, c=c: np.broadcast_to(np.real(eval(c, {"__builtins__": {}}, env(np.asarray(P, float)))),
                                                np.asarray(P).shape[:-1]).astype(float)) for z, c in zcodes.items()}
    return Field("custom", "Your own function", [f"x{k + 1}" for k in range(n)], [(-2.0, 2.0)] * n, [0.0] * n,
                 value, zeros, expression, "A function of x1..xn, written with numpy functions (sin, exp, log, sqrt, "
                 "abs, where, ...). Zero sets: expressions separated by ';'.")


FIELDS = {
    "position": ("Position space (4D): integrand and z", position_field,
                 [Param("region", "signs of s, t", "choice", "--", ("--", "+-", "-+")),
                  Param("angle", "shape of the square", "float", 1.1, low=0.2, high=2.9),
                  Param("frame", "coordinates", "choice", "adapted to the square",
                        ("adapted to the square", "Minkowski")),
                  Param("quantity", "show", "choice", "log10 |integrand|",
                        ("log10 |integrand|", "log10 |z|", "z", "log10 |z^p integrand|")),
                  Param("p", "p (for z^p)", "float", 0.3, low=-0.9, high=0.9)]),
    "cusp": ("Cusp-local model (3D): alpha, beta, rho", cusp_field,
             [Param("eta", "eta", "float", 0.1, low=0.0, high=0.45),
              Param("quantity", "show", "choice", "log10 |reduced form|", ("log10 |reduced form|", "log10 |z|", "z"))]),
    "twistor": ("Twistor chart, real slice (4D)", twistor_field,
                [Param("quantity", "show", "choice", "z", ("z", "log10 |z|", "log10 |form|"))]),
    "custom": ("Your own function (1D to 8D)", custom_field,
               [Param("n", "dimension n", "int", 3, low=1, high=8),
                Param("expression", "f(x1, ..., xn)", "text", "x1**2 - x2**2 - x3**2"),
                Param("zero_sets", "zero sets (separate with ;)", "text", "x1**2 - x2**2 - x3**2")]),
}


# --------------------------------------------------------------------------- objects of R^4

@dataclass
class Object4:
    title: str
    vertices: np.ndarray
    edges: list
    labels: list
    colours: list
    note: str = ""


def fan_object(kind: str = "global") -> Object4:
    from ..render.scenes import fan_cones, tie

    cones = fan_cones(kind)
    rays = sorted({v for c in cones for v in c})
    index = {v: k for k, v in enumerate(rays)}
    edges = sorted({tuple(sorted((index[u], index[v]))) for c in cones for u in c for v in c if u != v})
    V = np.array([np.asarray(v, float) / np.linalg.norm(v) for v in rays])
    names = {(1, 0, 0, 0): "a", (0, 1, 0, 0): "b", (0, 0, 1, 0): "c", (0, 0, 0, 1): "d"}
    colours = ["#d55e00" if tie(v) == 0 and v not in names else "#222222" if v in names else "#777777" for v in rays]
    labels = [names.get(v, "(" + ",".join(map(str, v)) + ")") for v in rays]
    return Object4(f"fan at a cusp ({kind}): rays on the unit sphere of R^4, joined when they share a cone", V, edges,
                   labels, colours, "red: rays carrying z")


def octahedron_object() -> Object4:
    from ..render.scenes import OCTAHEDRON_LABELS

    pairs = [(i, j) for i in range(1, 5) for j in range(i + 1, 5)]
    V = np.array([[1.0 if k in p else 0.0 for k in range(1, 5)] for p in pairs])
    edges = [(a, b) for a in range(6) for b in range(a + 1, 6) if set(pairs[a]) & set(pairs[b])]
    colours = ["#0072b2" if OCTAHEDRON_LABELS[p].startswith("x") else "#d55e00" for p in pairs]
    return Object4("the hypersimplex Delta(2,4) in R^4 (it lies in the hyperplane w1+w2+w3+w4 = 2)", V, edges,
                   [OCTAHEDRON_LABELS[p] for p in pairs], colours)


def square_object(region: str = "--", angle: float = 1.1) -> Object4:
    X, c, _, _ = square_frame(region, angle)
    V = (X - c) / max(np.linalg.norm(X - c, axis=1))
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]
    return Object4("the light-like square in Minkowski coordinates (x^0, x^1, x^2, x^3): null edges and the diagonals",
                   V, edges, ["x1", "x2", "x3", "x4"], ["#0072b2"] * 4)


def tesseract_object() -> Object4:
    import itertools

    V = np.array(list(itertools.product((-1.0, 1.0), repeat=4))) / 2
    edges = [(a, b) for a in range(16) for b in range(a + 1, 16) if np.sum(V[a] != V[b]) == 1]
    return Object4("the tesseract, for reference", V, edges, [""] * 16, ["#555555"] * 16)


OBJECTS = {"fan at a cusp: the global space": lambda: fan_object("global"),
           "fan at a cusp: the first attempt": lambda: fan_object("first-attempt"),
           "fan at a cusp: the earlier 13-ray fan": lambda: fan_object("cusp-13"),
           "hypersimplex Delta(2,4) (the octahedron)": octahedron_object,
           "light-like square in Minkowski space": square_object,
           "tesseract": tesseract_object}

PLANES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def rotate(V: np.ndarray, angles) -> np.ndarray:
    """Rotate points of R^4 by the given angles (radians) in the planes (01, 02, 03, 12, 13, 23), in that order."""
    out = np.array(V, float)
    for (i, j), a in zip(PLANES, angles):
        if a:
            c, s = math.cos(a), math.sin(a)
            xi, xj = out[:, i].copy(), out[:, j].copy()
            out[:, i], out[:, j] = c * xi - s * xj, s * xi + c * xj
    return out


def project(V: np.ndarray, mode: str = "perspective", distance: float = 3.0) -> np.ndarray:
    """From R^4 to R^3: drop the fourth coordinate, or a perspective view from distance along it."""
    if mode == "orthographic":
        return V[:, :3]
    scale = distance / (distance - V[:, 3])
    return V[:, :3] * scale[:, None]


# --------------------------------------------------------------------------- solving

def roots_on_line(g, points: np.ndarray, t: np.ndarray) -> list:
    """Parameters t where g changes sign along the sampled line, refined by bisection."""
    vals = np.asarray(g(points), float)
    found = []
    for k in range(len(t) - 1):
        a, b = vals[k], vals[k + 1]
        if not (np.isfinite(a) and np.isfinite(b)):
            continue
        if a == 0:                                          # a sample on the root: counted once, here
            found.append(float(t[k]))
            continue
        if b == 0 or np.sign(a) == np.sign(b):
            continue
        lo, hi, glo = t[k], t[k + 1], a
        p0, dp = points[k], (points[k + 1] - points[k]) / (t[k + 1] - t[k])
        for _ in range(60):
            mid = (lo + hi) / 2
            gm = float(g((p0 + dp * (mid - t[k]))[None, :])[0])
            if np.sign(gm) == np.sign(glo):
                lo, glo = mid, gm
            else:
                hi = mid
        found.append(float((lo + hi) / 2))
    if len(vals) and vals[-1] == 0:
        found.append(float(t[-1]))
    return found


def newton(functions, point, unknowns, steps: int = 60, tol: float = 1e-12) -> dict:
    """Solve functions(point) = 0 for the coordinates `unknowns` (as many as functions), starting from point, with a
    damped Newton iteration and a finite-difference Jacobian. Returns the point, the residual and the iterations."""
    x = np.array(point, float)
    k = len(functions)
    if k != len(unknowns) or k == 0:
        raise ValueError("choose as many unknowns as equations")

    def F(y):
        return np.array([float(f(y[None, :])[0]) for f in functions])

    r = F(x)
    for it in range(1, steps + 1):
        if not np.all(np.isfinite(r)):
            return {"point": x.tolist(), "residual": float("nan"), "iterations": it, "converged": False}
        if np.linalg.norm(r) < tol:
            return {"point": x.tolist(), "residual": float(np.linalg.norm(r)), "iterations": it - 1, "converged": True}
        J = np.empty((k, k))
        for c, u in enumerate(unknowns):
            h = 1e-7 * max(1.0, abs(x[u]))
            e = np.zeros_like(x)
            e[u] = h
            J[:, c] = (F(x + e) - F(x - e)) / (2 * h)
        try:
            step = np.linalg.lstsq(J, -r, rcond=None)[0]
        except np.linalg.LinAlgError:
            break
        lam = 1.0
        while lam > 1e-6:
            y = x.copy()
            y[list(unknowns)] += lam * step
            ry = F(y)
            if np.all(np.isfinite(ry)) and np.linalg.norm(ry) < np.linalg.norm(r):
                x, r = y, ry
                break
            lam /= 2
        else:
            break
    res = float(np.linalg.norm(r))
    return {"point": x.tolist(), "residual": res, "iterations": steps, "converged": res < max(tol, 1e-9)}


def write_vti(path, axes_ranges, shape, arrays: dict) -> None:
    """An ASCII VTK XML ImageData file on a regular grid (1 to 3 axes; missing axes have one point)."""
    dims = list(shape) + [1] * (3 - len(shape))
    rng = list(axes_ranges) + [(0.0, 0.0)] * (3 - len(axes_ranges))
    spacing = [(hi - lo) / (n - 1) if n > 1 else 1.0 for (lo, hi), n in zip(rng, dims)]
    extent = " ".join(f"0 {n - 1}" for n in dims)
    out = ['<?xml version="1.0"?>', '<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">',
           f'<ImageData WholeExtent="{extent}" Origin="{rng[0][0]} {rng[1][0]} {rng[2][0]}" '
           f'Spacing="{spacing[0]} {spacing[1]} {spacing[2]}">', f'<Piece Extent="{extent}">',
           f'<PointData Scalars="{next(iter(arrays))}">']
    for name, values in arrays.items():
        v = np.asarray(values, float)
        v = np.where(np.isfinite(v), v, np.nan)
        flat = np.transpose(v.reshape(list(shape)), axes=list(range(len(shape)))[::-1]).ravel()
        out += [f'<DataArray type="Float32" Name="{name}" format="ascii">',
                " ".join("nan" if not np.isfinite(x) else f"{x:.6g}" for x in flat), "</DataArray>"]
    out += ["</PointData>", "</Piece>", "</ImageData>", "</VTKFile>"]
    with open(path, "w") as f:
        f.write("\n".join(out))
