"""The collinear pinch in the momentum-twistor chart and the weights of its blow-up (GATE_6_CLOSURE section 3).

In the chart A = Z1 + a Z3 + b Z4, B = Z2 + c Z3 + d Z4 the form is da db dc dd / (a d (ad - bc)) times F(z), with
1 + z = bc/(ad). Exact (sympy) statements:

- pinch_locus: the polar divisor {a d (ad - bc) = 0} fails to have normal crossings exactly on the two null lines
  through the cusp, b = c = d = 0 (the edge (2,3)) and a = b = c = 0 (the edge (1,2)), which meet at the cusp.
- fan_report: near a generic point of the edge (a a unit) a toric blow-up with weights w = (w_b, w_c, w_d) gives
  the form a pole of order 1 - max(0, w_b + w_c - w_d): a log pole on the half-space w_d >= w_b + w_c, and z
  (1 + z = bc/(ad), of weight w_b + w_c - w_d) is a coordinate on the divisor exactly on the tie plane
  w_d = w_b + w_c (off it z is identically infinity there, or -1 where there is no pole). The (1,1,2) blow-up
  alone leaves a Z/2 orbifold point; a smooth fan symmetric under b <-> c exists with the extra rays (1,0,1),
  (0,1,1) (log poles, swapped by the real structure) and (1,1,1) (no pole); the real structure fixes only (1,1,2)
  among the tie rays.
"""
from __future__ import annotations

import itertools

import sympy as sp

_a, _b, _c, _d = sp.symbols("a b c d")
_u = sp.symbols("u1 u2 u3")

FAN_112 = [((1, 0, 0), (0, 1, 0), (1, 1, 2)), ((1, 0, 0), (0, 0, 1), (1, 1, 2)), ((0, 1, 0), (0, 0, 1), (1, 1, 2))]
FAN_SYMMETRIC = [((0, 0, 1), (1, 0, 1), (1, 1, 2)), ((0, 0, 1), (0, 1, 1), (1, 1, 2)),
                 ((1, 0, 0), (1, 0, 1), (1, 1, 2)), ((0, 1, 0), (0, 1, 1), (1, 1, 2)),
                 ((1, 0, 0), (0, 1, 0), (1, 1, 1)), ((1, 0, 0), (1, 1, 1), (1, 1, 2)),
                 ((0, 1, 0), (1, 1, 1), (1, 1, 2))]


def pinch_locus() -> list:
    """Points where the components a = 0, d = 0, ad - bc = 0 of the polar divisor meet with dependent
    differentials: returned as the solution sets of the pairs that fail (the pair a = 0, d = 0 never fails)."""
    comps = {"a": _a, "d": _d, "ad-bc": _a * _d - _b * _c}
    out = []
    for (n1, f1), (n2, f2) in itertools.combinations(comps.items(), 2):
        g1 = [sp.diff(f1, v) for v in (_a, _b, _c, _d)]
        g2 = [sp.diff(f2, v) for v in (_a, _b, _c, _d)]
        minors = [g1[i] * g2[j] - g1[j] * g2[i] for i, j in itertools.combinations(range(4), 2)]
        sols = sp.solve([f1, f2] + minors, [_a, _b, _c, _d], dict=True)
        out.append((n1, n2, sols))
    return out


def _chart(cone):
    return [sp.Mul(*[_u[j] ** cone[j][i] for j in range(3)]) for i in range(3)]


def analyse_cone(cone) -> dict:
    """Index of the cone, pole order of the form along each chart hyperplane, the strict transform of ad - bc, and
    whether the divisor (exceptional and strict transforms of d = 0 and ad - bc = 0; not b = 0, c = 0, which are
    z = -1, where neither the form nor z^p is singular) has normal crossings in the chart."""
    a = sp.Symbol("a", nonzero=True)
    b, c, d = _chart(cone)
    index = abs(sp.Matrix(cone).T.det())
    jac = sp.Matrix([[sp.diff(x, uj) for uj in _u] for x in (b, c, d)]).det()
    form = sp.factor(sp.simplify(jac / (d * (a * d - b * c))))
    num, den = sp.fraction(sp.together(form))
    orders = []
    for uj in _u:
        kn = sp.Poly(num, uj).monoms()[-1][0] if num.has(uj) else 0
        kd = sp.Poly(den, uj).monoms()[-1][0] if den.has(uj) else 0
        orders.append(kd - kn)
    g = sp.expand(a * d - b * c)
    mon = sp.Mul(*[uj ** min(m[j] for m in sp.Poly(g, *_u).monoms()) for j, uj in enumerate(_u)])
    g = sp.expand(sp.simplify(g / mon))
    comps = [uj for j, uj in enumerate(_u) if tuple(cone[j]) not in ((1, 0, 0), (0, 1, 0))] + [g]
    nc = True
    for r in range(1, len(comps) + 1):
        for sub in itertools.combinations(range(len(comps)), r):
            eqs = [comps[i] for i in sub]
            J = sp.Matrix([[sp.diff(e, v) for v in _u] for e in eqs])
            sols = sp.solve(eqs, _u, dict=True) if g in eqs else [{e: 0 for e in eqs}]
            for sol in sols:
                Js = J.subs(sol)
                free = Js.free_symbols - {a}
                if free:
                    Js = Js.subs({s: sp.Rational(3, 7) for s in free})
                if Js.subs(a, sp.Rational(5, 3)).rank() < len(eqs):
                    nc = False
    return {"index": int(index), "orders": orders, "strict": g, "normal_crossings": nc}


def fan_report() -> dict:
    """The four statements of the module docstring, each True or False."""
    r112 = [analyse_cone(c) for c in FAN_112]
    rsym = [analyse_cone(c) for c in FAN_SYMMETRIC]
    by_ray: dict = {}
    for cone, r in zip(FAN_SYMMETRIC, rsym):
        for v, o in zip(cone, r["orders"]):
            by_ray.setdefault(v, set()).add(o)
    tie = [v for v in by_ray if v[2] == v[0] + v[1]]
    return {
        "112_alone_orbifold_index_2": sorted(r["index"] for r in r112) == [1, 1, 2]
        and all(r["normal_crossings"] for r in r112),
        "symmetric_fan_smooth_and_nc": all(r["index"] == 1 and r["normal_crossings"] for r in rsym),
        # exceptional rays: a log pole exactly on the tie plane; of the coordinate rays, e_d (the strict transform
        # of d = 0, a component of the polar divisor) has a log pole and e_b, e_c (z = -1) none
        "log_poles_on_the_half_space_rays": all(by_ray[v] == {1} for v in tie)
        and all(max(by_ray[v]) <= 0 for v in by_ray if v not in tie and v != (0, 0, 1))
        and by_ray[(0, 0, 1)] == {1} and by_ray[(1, 0, 0)] == {0} and by_ray[(0, 1, 0)] == {0},
        "real_structure_fixes_only_112": [v for v in tie if (v[1], v[0], v[2]) == v] == [(1, 1, 2)],
        "pole_orders": {v: sorted(o) for v, o in by_ray.items()},
    }


# --------------------------------------------------------------------------
# The cusp corner, a = b = c = d = 0 (four variables)
# --------------------------------------------------------------------------
CUSP_RAYS_FIXED_FIRST = [(1, 1, 1, 1), (0, 1, 1, 2), (2, 1, 1, 0), (0, 1, 1, 1), (1, 1, 1, 0),
                         (0, 1, 0, 1), (0, 0, 1, 1), (1, 1, 0, 0), (1, 0, 1, 0)]
CUSP_RAYS_PAIRS_FIRST = [(1, 1, 1, 1), (0, 1, 0, 1), (0, 0, 1, 1), (1, 1, 0, 0), (1, 0, 1, 0), (0, 1, 1, 2),
                         (2, 1, 1, 0), (0, 1, 1, 1), (1, 1, 1, 0)]


def _star(fan, v):
    out = []
    for cone in fan:
        lam = list(sp.Matrix(cone).T.LUsolve(sp.Matrix(v)))
        if all(x >= 0 for x in lam):
            out.extend(tuple(v if k == i else g for k, g in enumerate(cone)) for i, x in enumerate(lam) if x > 0)
        else:
            out.append(cone)
    return out


def cusp_fan(order=CUSP_RAYS_FIXED_FIRST, symmetric_refinement: bool = True):
    """Star subdivisions of the orthant of (w_a, w_b, w_c, w_d) at the given rays, then at the primitive sum of the
    generators of any non-smooth cone (and at its mirror under b <-> c if symmetric_refinement)."""
    from math import gcd

    swap = lambda v: (v[0], v[2], v[1], v[3])
    fan = [((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
    for v in order:
        fan = _star(fan, v)
    for _ in range(30):
        bad = [c for c in fan if abs(sp.Matrix(c).det()) != 1]
        if not bad:
            break
        s = [sum(x) for x in zip(*bad[0])]
        g = 0
        for x in s:
            g = gcd(g, int(x))
        v = tuple(int(x) // g for x in s)
        fan = _star(fan, v)
        if symmetric_refinement and swap(v) != v:
            fan = _star(fan, swap(v))
    return fan


def cusp_fan_report(order=CUSP_RAYS_FIXED_FIRST) -> dict:
    """Smoothness, refinement of the tie hyperplane w_a + w_d = w_b + w_c, resolution of the strict transform of
    ad - bc in every chart (after removing the common monomial, one of the two terms is a constant), pole order of the form
    along every ray, and symmetry under the real structure b <-> c."""
    fan = cusp_fan(order)
    u = sp.symbols("u1:5")
    tie = lambda v: v[0] + v[3] - v[1] - v[2]
    swap = lambda v: (v[0], v[2], v[1], v[3])
    resolved, orders = True, {}
    for cone in fan:
        A, B, C, D = [sp.Mul(*[u[j] ** cone[j][i] for j in range(4)]) for i in range(4)]
        f = sp.expand(A * D - B * C)
        P = sp.Poly(f, *u)
        common = sp.Mul(*[u[j] ** min(m[j] for m in P.monoms()) for j in range(4)])
        terms = sp.Add.make_args(sp.expand(sp.simplify(f / common)))
        # Normal crossings need a constant term: then the strict transform is {monomial = constant}, smooth and
        # transverse to every coordinate stratum. A strict transform u_i - u_j is NOT normal crossing with u_i = 0 and
        # u_j = 0 (an earlier version of this check accepted it; an internal review found the gap).
        if not (len(terms) == 2 and any(t.is_number for t in terms)):
            resolved = False
        jac = sp.Matrix([[sp.diff(x, uj) for uj in u] for x in (A, B, C, D)]).det()
        num, den = sp.fraction(sp.together(sp.factor(sp.simplify(jac / (A * D * f)))))
        for j, uj in enumerate(u):
            kn = sp.Poly(num, uj).monoms()[-1][0] if num.has(uj) else 0
            kd = sp.Poly(den, uj).monoms()[-1][0] if den.has(uj) else 0
            orders.setdefault(cone[j], set()).add(kd - kn)
    return {
        "cones": len(fan),
        "rays": sorted({v for c in fan for v in c}),
        "smooth": all(abs(sp.Matrix(c).det()) == 1 for c in fan),
        "refines_tie_hyperplane": all(all(tie(v) >= 0 for v in c) or all(tie(v) <= 0 for v in c) for c in fan),
        "strict_transform_resolved": resolved,
        "log_pole_exactly_on_half_space": all((orders[v] == {1}) == (tie(v) >= 0) for v in orders
                                              if v not in ((0, 1, 0, 0), (0, 0, 1, 0))),
        "z_coordinate_rays": [v for v in sorted(orders) if tie(v) == 0],
        "symmetric": {tuple(sorted(c)) for c in fan} == {tuple(sorted(swap(v) for v in c)) for c in fan},
    }


# --------------------------------------------------------------------------
# The null lines L12, L3, L4 through the cusps along p1 (position space)
# --------------------------------------------------------------------------
def null_line_blowups() -> dict:
    """The weighted blow-up along each null line L_i = x_i + R p1, weights 2 on the p2-coordinate and 1 on each
    transverse coordinate, in the cusp-local coordinates of the full square (|s| = 1, t = -T; Proposition T' of
    GATE_6_GLOBAL): x0 = x2 + alpha p1 + beta p2 + (y1, y2), with
        x02^2 = -alpha beta - rho, x01^2 = x02^2 - beta, x03^2 = x02^2 + alpha,
        x04^2 = -T(1 - beta) - alpha (T + beta) - rho + c y1,  c = 2 sqrt(T(1+T)),  rho = y1^2 + y2^2.
    The lines: L12 = (alpha, 0, 0, 0) (through x1 and x2), L3 = (alpha, 1, 0, 0), L4 = (alpha, -T, c/2, 0). In the chart
    beta - beta_i = -lambda^2 u (or + for L4, L12), y - y_i = lambda v, returns for each line: the weight in lambda of
    every invariant, the pole order of the form d^4 x0 / prod x0i^2 along lambda = 0, the zero alpha_i of the
    vanishing invariant(s) as a function on the exceptional divisor, and whether z has weight 0 there."""
    lam, u, T = sp.symbols("lambda u T", positive=True)
    al, v1, v2 = sp.symbols("alpha v1 v2", real=True)
    c = 2 * sp.sqrt(T * (1 + T))
    out = {}
    for name, (beta, y1, y2) in {
            "L12": (lam ** 2 * u, lam * v1, lam * v2),
            "L3": (1 - lam ** 2 * u, lam * v1, lam * v2),
            "L4": (-T + lam ** 2 * u, c / 2 + lam * v1, lam * v2)}.items():
        rho = y1 ** 2 + y2 ** 2
        x02 = sp.expand(-al * beta - rho)
        inv = {"x01": sp.expand(x02 - beta), "x02": x02, "x03": sp.expand(x02 + al),
               "x04": sp.expand(-T * (1 - beta) - al * (T + beta) - rho + c * y1)}
        weights = {k: min(m[0] for m in sp.Poly(sp.expand(e), lam).monoms()) for k, e in inv.items()}
        # measure: d alpha d beta dy1 dy2 in the chart (alpha, lambda, u, v1, v2) restricted to u = 1: lambda^3
        measure_weight = 3
        pole_order = sum(weights.values()) - measure_weight
        zeros = {k: [sp.simplify(r) for r in sp.solve(sp.expand(e / lam ** weights[k]).subs(lam, 0), al)]
                 for k, e in inv.items() if weights[k] > 0}
        zw = weights["x02"] + weights["x04"] - weights["x01"] - weights["x03"]
        out[name] = {"weights": weights, "pole_order": pole_order, "zeros_on_E": zeros, "z_weight": zw}
    return out


def line_junctions(lams=tuple(10.0 ** (-k) for k in range(1, 9)), region: str = "--", angle: float = 1.1) -> dict:
    """How the null lines enter the cusp resolutions (GATE_6_GLOBAL, after Lemma N). Along L3 = x3 + lam p1 (chart of
    (Z2,Z3,Z4,Z1)) and L4 = x4 + lam p1 (chart of (Z3,Z4,Z1,Z2)): ad - bc = 0 (the line lies in its own cone) and the
    chart constants are independent of lam; along L12 = x2 + lam p1 (chart of (Z1,Z2,Z3,Z4)): a = b = c = 0. Returned
    as deviations times lam/eps: the chart solve near a cusp loses precision like 1/lam, so exact identities show up as
    deviations of order eps/lam (measured: 0.36 eps/lam)."""
    import numpy as np

    from . import lorentzian_cusp as lc

    Z, X = lc.real_square_twistors(region, angle)
    p1 = X[1] - X[0]
    eps = np.finfo(float).eps
    dot = lambda u, v: u[0] * v[0] - u[1] * v[1] - u[2] * v[2] - u[3] * v[3]
    out = {}
    for name, k, order, ia, idd in [("L3", 2, [1, 2, 3, 0], (0, 1), (0, 3)), ("L4", 3, [2, 3, 0, 1], (1, 2), (1, 0))]:
        quad, const = 0.0, []
        for lam in lams:
            x0 = X[k] + lam * p1
            I = [dot(x0 - X[i], x0 - X[i]) for i in range(4)]
            a, b, c, d = lc.chart_of_real_point(x0, Z[order])
            quad = max(quad, abs(a * d - b * c) / abs(a * d) * lam / eps)
            const.append((a * I[ia[0]] / I[ia[1]], d * I[idd[0]] / I[idd[1]]))
        const = np.array(const)
        spread = max(abs(const[j, m] / const[0, m] - 1) * lams[j] / eps for j in range(len(lams)) for m in (0, 1))
        out[name] = {"quadric_deviation_over_eps_per_lam": float(quad), "constant_spread_over_eps_per_lam": float(spread),
                     "direction": [complex(v) for v in np.array(lc.chart_of_real_point(X[k] + lams[-1] * p1, Z[order])) / lams[-1]]}
    small = max(max(abs(v) for v in lc.chart_of_real_point(X[1] + lam * p1, Z)[:3]) / abs(lc.chart_of_real_point(X[1] + lam * p1, Z)[3])
                for lam in lams)
    out["L12"] = {"abc_over_d": float(small)}
    return out


# --------------------------------------------------------------------------
# One global resolved space: the octahedral construction on G(2,4)
# --------------------------------------------------------------------------
# Fixed points of the torus of twistor rescalings on G(2,4): the four cusps and the quad-cut points q13 = (13),
# q24 = (24). Invariant lines: the twelve pencils (four square edges, eight cusp-to-quad-cut lines). Invariant planes:
# the eight alpha/beta planes. Blow up in order of the steps below; in the chart at x2 (a ~ <14>, b ~ <13>, c ~ <24>,
# d = <23>, ad - bc = <12>) each step is a star subdivision at these rays.
OCTAHEDRAL_STEPS = [
    [(1, 1, 1, 1)],                                              # (1) the fixed point x2
    [(0, 1, 1, 1), (1, 1, 1, 0), (1, 1, 0, 1), (1, 0, 1, 1)],    # (2) edge (2,3), edge (1,2), x2-q13, x2-q24
    [(0, 1, 1, 2), (2, 1, 1, 0), (1, 2, 0, 1), (1, 0, 2, 1)],    # (3) E_line cap cone of the far endpoint
    [(0, 1, 0, 1), (0, 0, 1, 1), (1, 1, 0, 0), (1, 0, 1, 0)],    # (4) beta(123), alpha(2), alpha(1), beta(124)
]
# The first attempt had step (3) on the square edges only; four cones then cross the tie hyperplane (the light cones of
# q13 and q24 are tangent to that of x2 along the lines joining them), so it is not snc for b = 0, c = 0.
OCTAHEDRAL_STEPS_EDGES_ONLY = [OCTAHEDRAL_STEPS[0], OCTAHEDRAL_STEPS[1], OCTAHEDRAL_STEPS[2][:2], OCTAHEDRAL_STEPS[3]]


def octahedral_resolution(steps=OCTAHEDRAL_STEPS, random_orders: int = 30, seed: int = 11) -> dict:
    """The chart at x2 of the octahedral resolution (GATE_6_CLOSURE section 3, "One global resolved space"): an S4- and
    real-structure-invariant log resolution of (G(2,4), the six Plucker divisors), defined without chart choices once
    the order of the four steps is fixed. The six fixed-point charts cover G(2,4) and each preimage is the toric variety
    of this fan.

    Returns: whether every star is an ordinary blow-up (the sum of the generators of the minimal cone) and the fan is
    smooth after every step; whether the centres of each step are pairwise disjoint when blown up (so the order inside
    a step is irrelevant), confirmed on random orders; whether every cone lies on one side of the tie hyperplane (snc for
    a, b, c, d and ad - bc); invariance under the stabiliser of (12) in S4; whether the face w_a = 0 is the edge fan;
    the rays carrying z as a coordinate; the numbers of cones and rays."""
    import random

    def minimal(fan, v):
        for cone in fan:
            lam = list(sp.Matrix(cone).T.LUsolve(sp.Matrix(v)))
            if all(x >= 0 for x in lam):
                return cone, lam

    def build(order_steps):
        fan = [((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
        ordinary, smooth, disjoint = True, True, True
        for step in order_steps:
            mins = {}
            for v in step:
                cone, lam = minimal(fan, v)
                ordinary &= all(x in (0, 1) for x in lam)
                mins[v] = frozenset(g for g, x in zip(cone, lam) if x > 0)
            for i, v in enumerate(step):
                for w in step[i + 1:]:
                    disjoint &= not any(mins[v] | mins[w] <= set(c) for c in fan)
            for v in step:
                fan = _star(fan, v)
                smooth &= all(abs(sp.Matrix(c).det()) == 1 for c in fan)
        return fan, ordinary, smooth, disjoint

    as_set = lambda fan: {tuple(sorted(c)) for c in fan}
    fan, ordinary, smooth, disjoint = build(steps)
    ref = as_set(fan)
    rnd = random.Random(seed)
    same = all(as_set(build([rnd.sample(s, len(s)) for s in steps])[0]) == ref for _ in range(random_orders))
    tie = lambda v: v[0] + v[3] - v[1] - v[2]
    perms = {"(a,c)(b,d)": (2, 3, 0, 1), "(a,b)(c,d)": (1, 0, 3, 2), "(a,d)(b,c)": (3, 2, 1, 0), "b<->c": (0, 2, 1, 3)}
    face = set()
    for c in fan:
        rays = [v for v in c if v[0] == 0]
        if len(rays) == 3:
            face.add(tuple(sorted(v[1:] for v in rays)))
    rays = sorted({v for c in fan for v in c})
    return {
        "cones": len(fan),
        "rays": len(rays),
        "ordinary_blowups": ordinary,
        "smooth_after_every_step": smooth,
        "centres_disjoint_within_steps": disjoint,
        "random_orders_agree": same,
        "refines_tie_hyperplane": all(min(tie(v) for v in c) >= 0 or max(tie(v) for v in c) <= 0 for c in fan),
        "symmetries": {k: {tuple(sorted(tuple(v[p[i]] for i in range(4)) for v in c)) for c in fan} == ref
                       for k, p in perms.items()},
        "edge_face_is_edge_fan": face == {tuple(sorted(c)) for c in FAN_SYMMETRIC},
        "z_coordinate_rays": [v for v in rays if tie(v) == 0 and v not in ((0, 1, 0, 0), (0, 0, 1, 0))],
    }
