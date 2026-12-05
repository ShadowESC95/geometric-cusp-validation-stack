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
