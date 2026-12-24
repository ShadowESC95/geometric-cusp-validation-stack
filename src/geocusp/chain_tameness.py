"""Tameness of the keyhole chain by deforming its exponents (GATE_6_GLOBAL section 7: Lemma B, Proposition D,
Corollary D).

The compactification is Lemma C's Xbar with the strict transform of C_inf blown up, weights (2;1,1,1); its new
divisor is E_inf. Proposition D deforms the form by M_s = X1^s1 X2^s2 X3^s3 X4^s4 m^sm and continues back to s = 0.
This module holds the exact parts of the argument and their checks:

- ``ROWS_FIRST`` and ``ROWS_SECOND``: the orders of (X1, X2, X3, X4, m) along the divisors that the closure of each
  edge piece of K meets, and ``UNMET_FIRST``: those it does not meet. ``deformation_check`` verifies that s* raises
  every met exponent by at least 2 and that M_{s*} has poles only on unmet divisors (D9).
- ``lp_optimum`` and ``farkas_certificate``: the linear programme and its infeasibility certificates.
- ``lemma_b_identities``: the exact identities behind Lemma B (D11), symbolic in T.
- ``keyhole_bounds``: the lower bounds of Lemma B, item 1, sampled on the chain at high precision.
- ``zbar_charts``, ``e34_charts``, ``singular_script``, ``run_charts``, ``classify_t_free``, ``classify_e34``: the
  normal crossings of the closure of Z = {beta = 0} with the boundary, chart by chart, with Singular (D5, D10, D13).

Run ``PYTHONPATH=src python -m geocusp.chain_tameness all`` (Singular found as in ``singular_checks``).
"""
from __future__ import annotations

import itertools
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import mpmath as mp
import sympy as sp

from . import singular_checks

# ---------------------------------------------------------------------------------------------------------------
# D9: the deformation
# ---------------------------------------------------------------------------------------------------------------

#: orders of (X1, X2, X3, X4, m) along the divisors met by the closure of K's first edge piece (0 < beta < 1)
ROWS_FIRST = {"Y": (0, 0, 0, 0, 1), "E_inf": (-2, -2, -2, -2, -1), "I'": (-2, -2, -2, -2, -1),
              "T3": (0, 0, 1, 0, 0), "E12": (2, 2, 0, 0, 1), "E_x2": (1, 2, 1, 0, 1), "E_x3": (0, 1, 2, 1, 1),
              "E23": (0, 2, 2, 0, 1), "E34": (0, 0, 2, 2, 1)}
#: the same for divisors it does not meet (Lemma B)
UNMET_FIRST = {"T1'": (1, 0, 0, 0, 0), "T2'": (0, 1, 0, 0, 0), "T4'": (0, 0, 0, 1, 0),
               "T_inf'": (-1, -1, -1, -1, -1), "E_x1": (2, 1, 0, 1, 1), "E_x4": (1, 0, 1, 2, 1),
               "E14": (2, 0, 0, 2, 1)}
#: exponents lambda of the form along the met divisors (eta, p symbolic): Y, the edges and cusps 2 eta, E_inf and
#: I' 4 - 2 eta, T3 -p
LAMBDA_FIRST = {"Y": "2eta", "E_inf": "4-2eta", "I'": "4-2eta", "T3": "-p", "E12": "2eta", "E_x2": "2eta",
                "E_x3": "2eta", "E23": "2eta", "E34": "2eta"}
S_STAR_FIRST = (-3, 0, 4, -7, 8)

_RENAME = {"T3": "T4", "E_x2": "E_x1", "E_x3": "E_x4", "E23": "E14", "T4'": "T3'", "T1'": "T2'", "T2'": "T1'",
           "E_x1": "E_x2", "E_x4": "E_x3", "E14": "E23"}


def _mirror(rows: dict) -> dict:
    """Lemma O: the second edge piece is the first with 1 <-> 2 and 3 <-> 4."""
    return {_RENAME.get(k, k): (r[1], r[0], r[3], r[2], r[4]) for k, r in rows.items()}


ROWS_SECOND = _mirror(ROWS_FIRST)
UNMET_SECOND = _mirror(UNMET_FIRST)
S_STAR_SECOND = (0, -3, -7, 4, 8)


def delta_lambda(rows: dict, s) -> dict:
    """The change of each divisor's exponent under M_s (exact)."""
    return {k: sum(Fraction(a) * Fraction(b) for a, b in zip(r, s)) for k, r in rows.items()}


def deformation_check(piece: int = 1) -> dict:
    """D9 for one edge piece: the raise on every met divisor and the orders of M_{s*} on the unmet ones."""
    rows, unmet, s = ((ROWS_FIRST, UNMET_FIRST, S_STAR_FIRST) if piece == 1
                      else (ROWS_SECOND, UNMET_SECOND, S_STAR_SECOND))
    met = delta_lambda(rows, s)
    off = delta_lambda(unmet, s)
    return {"s_star": s, "met": met, "unmet": off, "min_raise": min(met.values()),
            "raises_all_by_2": min(met.values()) >= 2,
            "poles_only_on_unmet": sorted(k for k, v in off.items() if v < 0)}


def lp_optimum(rows: dict, bound: float = 10.0) -> float:
    """max t subject to delta_lambda(D) >= t for every row, |s_i| <= bound (scipy's HiGHS)."""
    import numpy as np
    from scipy.optimize import linprog
    A = np.array(list(rows.values()), float)
    n = A.shape[1]
    res = linprog([0] * n + [-1], A_ub=np.hstack([-A, np.ones((len(A), 1))]), b_ub=np.zeros(len(A)),
                  bounds=[(-bound, bound)] * n + [(None, bound)], method="highs")
    return -res.fun


def farkas_certificate(rows: dict, size: int = 4):
    """The smallest nonnegative integer combination of the rows that vanishes (an infeasibility certificate), or
    None if there is none with coefficients below ``size``."""
    names = list(rows)
    width = len(next(iter(rows.values())))
    best = None
    for y in itertools.product(range(size), repeat=len(names)):
        if any(y) and all(sum(c * rows[nm][j] for c, nm in zip(y, names)) == 0 for j in range(width)):
            if best is None or sum(y) < sum(best):
                best = y
    return {nm: c for nm, c in zip(names, best) if c} if best else None


# ---------------------------------------------------------------------------------------------------------------
# D11: the identities of Lemma B
# ---------------------------------------------------------------------------------------------------------------

def lemma_b_identities() -> dict:
    """The exact identities behind Lemma B, symbolic in T (each value is True when it holds)."""
    al, be, ka, nu, m, T, t, tau, a2, k2, n2, m2 = sp.symbols(
        "alpha beta kappa nu m T t tau alpha2 kappa2 nu2 m2")
    C = sp.sqrt(T * (T + 1))
    rho = ka ** 2 + nu ** 2 + m ** 2
    X = [-((al + 1) * be + rho), -(al * be + rho), (1 - be) * al - rho,
         -(al - T) * (be + T) - (ka - C) ** 2 - nu ** 2 - m ** 2]
    zeros = [sp.solve(sp.Eq(x, 0), al)[0] for x in X]
    slopes = [sp.diff(x, al) for x in X]
    a1, a2_, a3, a4 = zeros
    kst = C * (1 - be) / (1 + T)
    q34 = (ka - kst) ** 2 + nu ** 2 + m ** 2
    out = {
        "X_k = a_k (alpha - alpha_k), a = (-beta, -beta, 1 - beta, -(beta + T))":
            all(sp.simplify(x - s * (al - z)) == 0 for x, s, z in zip(X, slopes, zeros))
            and [sp.simplify(s) for s in slopes] == [-be, -be, 1 - be, -(be + T)],
        "alpha3 - alpha2 = rho/(beta (1 - beta))": sp.simplify(a3 - a2_ - rho / (be * (1 - be))) == 0,
        "alpha3 - alpha1 = alpha3 - alpha2 + 1": sp.simplify((a3 - a1) - (a3 - a2_ + 1)) == 0,
        "alpha3 - alpha4 = (1 + T) Q34/((1 - beta)(beta + T))":
            sp.simplify(a3 - a4 - (1 + T) * q34 / ((1 - be) * (be + T))) == 0,
        "b = X3 - X4 = (1 + T)(alpha - alpha3) + (beta + T)(alpha3 - alpha4)":
            sp.simplify(X[2] - X[3] - ((1 + T) * (al - a3) + (be + T) * (a3 - a4))) == 0,
        "X1(alpha3) = -(beta + rho/(1 - beta)), X2(alpha3) = -rho/(1 - beta)":
            sp.simplify(X[0].subs(al, a3) + be + rho / (1 - be)) == 0
            and sp.simplify(X[1].subs(al, a3) + rho / (1 - be)) == 0,
        "X4(alpha3) = -(1 + T) Q34/(1 - beta)": sp.simplify(X[3].subs(al, a3) + (1 + T) * q34 / (1 - be)) == 0,
        "X1 - X2 = -beta": sp.simplify(X[0] - X[1] + be) == 0,
    }
    sub = {al: t * tau ** 2 * a2, be: t, ka: t * tau * k2, nu: t * tau * n2, m: t * tau * m2}
    r2 = k2 ** 2 + n2 ** 2 + m2 ** 2
    Xc = [sp.expand(x.subs(sub)) for x in X]
    out["corner x2/E23: X2 = -t^2 tau^2 (alpha2 + rho2)"] = sp.simplify(Xc[1] + t ** 2 * tau ** 2 * (a2 + r2)) == 0
    out["corner x2/E23: X3 = t tau^2 ((1 - t) alpha2 - t rho2)"] = sp.simplify(
        Xc[2] - t * tau ** 2 * ((1 - t) * a2 - t * r2)) == 0
    out["corner x2/E23: X1 = -t (1 + t tau^2 (alpha2 + rho2))"] = sp.simplify(
        Xc[0] + t * (1 + t * tau ** 2 * (a2 + r2))) == 0
    out["corner x2/E23: X4 = -T at the corner (a unit)"] = sp.simplify(Xc[3].subs({t: 0}) + T) == 0
    return out


# ---------------------------------------------------------------------------------------------------------------
# Lemma B, item 1: the lower bounds on the chain, sampled
# ---------------------------------------------------------------------------------------------------------------

def _cones_num(al, be, ka, nu, m, T, C):
    rho = ka ** 2 + nu ** 2 + m ** 2
    return [-((al + 1) * be + rho), -(al * be + rho), (1 - be) * al - rho,
            -(al - T) * (be + T) - (ka - C) ** 2 - nu ** 2 - m ** 2]


def keyhole_bounds(T=Fraction(17, 10), n_base: int = 400, n_fibre: int = 24, seed: int = 1, dps: int = 40) -> dict:
    """Sample K's first edge piece (r_b = D_b/2, lips on the real ray) and return the smallest ratio of each bound
    of Lemma B, item 1, to its right-hand side (each must be at least 1):

    - ``X1``, ``X2``, ``X4``: |X_k| / (theta2 |X_k(alpha3)|);
    - ``X3``: |X3| / (theta1 (1 - beta) D_b);
    - ``X2_monomial``: |X2| / (c (beta |alpha| + rho)) with c = min(theta2/2, 1/sqrt 2).

    The base points (beta, kappa, nu, m) are drawn with beta in (0, 1) and (kappa, nu, m) spread over scales from
    1e-6 to 1e2, so that the chain comes near the edges (2,3) and (3,4), near L12 and near infinity."""
    import random
    rng = random.Random(seed)
    with mp.workdps(dps):
        T = mp.mpf(T.numerator) / T.denominator if isinstance(T, Fraction) else mp.mpf(T)
        C = mp.sqrt(T * (T + 1))
        th1 = th2 = mp.mpf(1) / 2
        c_mono = min(th2 / 2, 1 / mp.sqrt(2))
        worst = {"X1": mp.inf, "X2": mp.inf, "X4": mp.inf, "X3": mp.inf, "X2_monomial": mp.inf}
        for _ in range(n_base):
            be = mp.mpf(10) ** rng.uniform(-6, 0) if rng.random() < 0.5 else 1 - mp.mpf(10) ** rng.uniform(-6, 0)
            scale = mp.mpf(10) ** rng.uniform(-6, 2)
            kst = C * (1 - be) / (1 + T)
            centre = kst if rng.random() < 0.5 else 0          # near the edge (3,4) or near the edge (2,3)
            ka = centre + scale * mp.mpf(rng.uniform(-1, 1))
            nu = scale * mp.mpf(rng.uniform(-1, 1))
            m = scale * mp.mpf(rng.uniform(1e-3, 1))
            rho = ka ** 2 + nu ** 2 + m ** 2
            q34 = (ka - kst) ** 2 + nu ** 2 + m ** 2
            a3 = rho / (1 - be)
            a2 = -rho / be
            a4 = a3 - (1 + T) * q34 / ((1 - be) * (be + T))
            D = min(a3 - a2, a3 - a4)
            rb = D / 2
            at3 = [abs(x) for x in _cones_num(a3, be, ka, nu, m, T, C)]
            pts = [a3 + rb * mp.expjpi(2 * mp.mpf(j) / n_fibre) for j in range(n_fibre)]
            pts += [a3 + rb * (1 + mp.mpf(10) ** (mp.mpf(j) / 2 - 2)) for j in range(n_fibre)]
            for al in pts:
                X = [abs(x) for x in _cones_num(al, be, ka, nu, m, T, C)]
                for k, name in ((0, "X1"), (1, "X2"), (3, "X4")):
                    worst[name] = min(worst[name], X[k] / (th2 * at3[k]))
                worst["X3"] = min(worst["X3"], X[2] / (th1 * (1 - be) * D))
                worst["X2_monomial"] = min(worst["X2_monomial"], X[1] / (c_mono * (be * abs(al) + rho)))
        return {k: float(v) for k, v in worst.items()}


# ---------------------------------------------------------------------------------------------------------------
# D5, D10, D13: normal crossings of the closure of Z with the boundary, with Singular
# ---------------------------------------------------------------------------------------------------------------

_A = sp.Symbol("a")                        # a = C = sqrt(T(T+1)); Singular gets the minimal polynomial


def _reduce(e, T):
    e = sp.expand(e)
    return sp.expand(sp.rem(sp.Poly(e, _A), sp.Poly(_A ** 2 - T * (T + 1), _A)).as_expr()) if e.has(_A) else e


def _cones_sym(al, be, ka, nu, m, T):
    rho = ka ** 2 + nu ** 2 + m ** 2
    return [-((al + 1) * be + rho), -(al * be + rho), (1 - be) * al - rho,
            -(al - T) * (be + T) - (ka - _A) ** 2 - nu ** 2 - m ** 2]


def _factors(e, coords, T):
    num, den = sp.fraction(sp.together(sp.sympify(e)))
    out = set()
    for part in (num, den):
        _, fl = sp.factor_list(_reduce(part, T), *coords)
        out |= {sp.expand(f) for f, _ in fl if f.free_symbols & set(coords)}
    return out


def _order(e, v, T):
    num, den = sp.fraction(sp.together(sp.sympify(e)))

    def o(p):
        p = sp.Poly(_reduce(p, T), v)
        return min(mon[0] for mon in p.monoms())
    return o(num) - o(den)


def _build(charts: dict, T, with_x4: bool, jacobian: bool) -> dict:
    res = {}
    for name, (mp_, coords, exc) in charts.items():
        al_, be_, ka_, nu_, m_ = [sp.simplify(x) for x in mp_]
        X = _cones_sym(al_, be_, ka_, nu_, m_, T)
        funcs = {"X1": X[0], "X2": X[1], "X3": X[2], "X4": X[3], "m": m_, "beta": be_}
        if not with_x4:
            del funcs["X4"]
        F, src = set(), {}
        for kname, f in funcs.items():
            for g in _factors(f, coords, T):
                F.add(g)
                src.setdefault(str(g), []).append(kname)
        ords = {str(v): {kname: _order(f, v, T) for kname, f in funcs.items()} for v in exc}
        if jacobian:
            Jm = sp.Matrix([[sp.diff(x, v) for v in coords] for x in (al_, be_, ka_, nu_, m_)])
            J = sp.together(sp.simplify(Jm.det()))
            for v in exc:
                ords[str(v)]["J"] = _order(J, v, T)
        res[name] = {"coords": [str(x) for x in coords], "exc": [str(x) for x in exc],
                     "factors": sorted(str(f) for f in F), "sources": src,
                     "Z": sorted(str(f) for f in _factors(be_, coords, T)), "orders": ords}
    return res


def zbar_charts(T=Fraction(17, 10), with_x4: bool = True, names=None, jacobian: bool = True) -> dict:
    """The charts of D5: the three controls in Xbar, then Xbar^inf at E_inf (generic, at P0, at I), at E12 near P0
    and along L12. For each: the irreducible factors of X1..X4, m and beta, their sources, the factors of beta (Z),
    and the orders along the exceptional variables. ``with_x4=False`` leaves X4 out: the arrangement of D13, which
    does not involve T."""
    T = sp.Rational(T.numerator, T.denominator) if isinstance(T, Fraction) else sp.Rational(T)
    V = sp.symbols("N M L w1 w2 c1 c2 d1 d2 u1 u2 B b y2 k n m1 al w c d u")
    N, M, L, w1, w2, c1, c2, d1, d2, u1, u2, B, b, y2, k, n, m1, al, w, c, d, u = V

    def tinf(wv, Bv, cv, dv, uv):
        q = cv ** 2 + dv ** 2 + uv ** 2
        return (1 / wv, Bv - q / wv, cv / wv, dv / wv, uv / wv)

    def inv(ah, bh, kh, nh, uh):
        X2 = 1 / (-(ah * bh + kh ** 2 + nh ** 2 + uh ** 2))
        return (ah * X2, bh * X2, kh * X2, nh * X2, uh * X2)

    def fin(alv, Bv, kv, nv, mv):
        return (alv, Bv - (kv ** 2 + nv ** 2 + mv ** 2) / alv, kv, nv, mv)

    charts = {
        "ctrl_Tinf": (tinf(w, B, c, d, u), (w, B, c, d, u), []),
        "ctrl_E12B": (tinf(w, N ** 2, N * c1, N * d1, N * u1), (w, N, c1, d1, u1), [N]),
        "ctrl_Ia": (inv(L, L * y2, L * c, L * d, L * u), (L, y2, c, d, u), [L]),
        "G_w": (tinf(N ** 2, B, N * c1, N * d1, N * u1), (N, B, c1, d1, u1), [N]),
        "G_c": (tinf(N ** 2 * w1, B, N, N * d1, N * u1), (N, B, w1, d1, u1), [N]),
        "G_d": (tinf(N ** 2 * w1, B, N * c1, N, N * u1), (N, B, w1, c1, u1), [N]),
        "G_u": (tinf(N ** 2 * w1, B, N * c1, N * d1, N), (N, B, w1, c1, d1), [N]),
        "P_w": (tinf(M ** 2, N ** 2, N * M * c2, N * M * d2, N * M * u2), (N, M, c2, d2, u2), [N, M]),
        "P_c": (tinf(M ** 2 * w2, N ** 2, N * M, N * M * d2, N * M * u2), (N, M, w2, d2, u2), [N, M]),
        "P_d": (tinf(M ** 2 * w2, N ** 2, N * M * c2, N * M, N * M * u2), (N, M, w2, c2, u2), [N, M]),
        "P_u": (tinf(M ** 2 * w2, N ** 2, N * M * c2, N * M * d2, N * M), (N, M, w2, c2, d2), [N, M]),
        "E_c": (tinf(w, N ** 2 * b, N, N * d1, N * u1), (w, N, b, d1, u1), [N]),
        "E_d": (tinf(w, N ** 2 * b, N * c1, N, N * u1), (w, N, b, c1, u1), [N]),
        "E_u": (tinf(w, N ** 2 * b, N * c1, N * d1, N), (w, N, b, c1, d1), [N]),
        "J_w": (inv(L, L * M ** 2, L * M * c2, L * M * d2, L * M * u2), (L, M, c2, d2, u2), [L, M]),
        "J_c": (inv(L, L * M ** 2 * w2, L * M, L * M * d2, L * M * u2), (L, M, w2, d2, u2), [L, M]),
        "J_d": (inv(L, L * M ** 2 * w2, L * M * c2, L * M, L * M * u2), (L, M, w2, c2, u2), [L, M]),
        "J_u": (inv(L, L * M ** 2 * w2, L * M * c2, L * M * d2, L * M), (L, M, w2, c2, d2), [L, M]),
        "I_b": (inv(L * al, L, L * c, L * d, L * u), (L, al, c, d, u), [L]),
        "I_k": (inv(L * al, L * b, L, L * d, L * u), (L, al, b, d, u), [L]),
        "I_n": (inv(L * al, L * b, L * c, L, L * u), (L, al, b, c, u), [L]),
        "I_u": (inv(L * al, L * b, L * c, L * d, L), (L, al, b, c, d), [L]),
        "F_B": (fin(al, N ** 2, N * k, N * n, N * m1), (al, N, k, n, m1), [N]),
        "F_k": (fin(al, N ** 2 * b, N, N * n, N * m1), (al, N, b, n, m1), [N]),
        "F_n": (fin(al, N ** 2 * b, N * k, N, N * m1), (al, N, b, k, m1), [N]),
        "F_m": (fin(al, N ** 2 * b, N * k, N * n, N), (al, N, b, k, n), [N]),
    }
    if names is not None:
        charts = {nm: charts[nm] for nm in names}
    return _build(charts, T, with_x4, jacobian)


def e34_charts(T=Fraction(17, 10)) -> dict:
    """The charts of D10: Lemma C's weighted (2;1,1,1) blow-up of the edge (3,4) over the point where it crosses
    beta = 0, in the coordinates (beta, b = X3 - X4, kappa - C(1 - beta)/(1 + T), nu, m), and the unblown control."""
    T = sp.Rational(T.numerator, T.denominator) if isinstance(T, Fraction) else sp.Rational(T)
    be, bb, cc, nu, m, N, b1, c1, n1, m1 = sp.symbols("be bb cc nu m N b1 c1 n1 m1")

    def edge(bv, cv, nv, mv):
        ka = cv + _A * (1 - be) / (1 + T)
        return ((bv + T * be + 2 * ka * _A - T) / (1 + T), be, ka, nv, mv)

    charts = {"ctrl_34": (edge(bb, cc, nu, m), (be, bb, cc, nu, m), []),
              "E34_b": (edge(N ** 2, N * c1, N * n1, N * m1), (be, N, c1, n1, m1), [N]),
              "E34_c": (edge(N ** 2 * b1, N, N * n1, N * m1), (be, N, b1, n1, m1), [N]),
              "E34_n": (edge(N ** 2 * b1, N * c1, N, N * m1), (be, N, b1, c1, m1), [N]),
              "E34_m": (edge(N ** 2 * b1, N * c1, N * n1, N), (be, N, b1, c1, n1), [N])}
    return _build(charts, T, True, False)


def e34_closed_forms(T=Fraction(17, 10)) -> bool:
    """b = X3 - X4 and X3 = (1 - beta) b/(1 + T) - (c^2 + nu^2 + m^2) in D10's coordinates, exactly."""
    T = sp.Rational(T.numerator, T.denominator) if isinstance(T, Fraction) else sp.Rational(T)
    be, bb, cc, nu, m = sp.symbols("be bb cc nu m")
    ka = cc + _A * (1 - be) / (1 + T)
    al = (bb + T * be + 2 * ka * _A - T) / (1 + T)
    X = [_reduce(x, T) for x in _cones_sym(al, be, ka, nu, m, T)]
    return (_reduce(X[2] - X[3] - bb, T) == 0
            and _reduce(X[2] - ((1 - be) * bb / (1 + T) - (cc ** 2 + nu ** 2 + m ** 2)), T) == 0)


def singular_script(name: str, chart: dict, T=Fraction(17, 10)) -> str:
    """A Singular script for one chart: the union over subsets of the factors of the loci where they fail to cross
    normally (the subset together with its maximal Jacobian minors), its minimal associated primes, and for each
    the factors that contain it. Lines begin with RESULT, COMP, FACTORS and ZFACTORS."""
    T = Fraction(T)
    mp_ = T * (T + 1)
    vs = ",".join(chart["coords"])
    facs = ", ".join(f.replace("**", "^") for f in chart["factors"])
    zs = ", ".join(f.replace("**", "^") for f in chart["Z"])
    return f"""LIB "primdec.lib";
ring R = (0,a),({vs}),dp; minpoly = a^2-{mp_.numerator}/{mp_.denominator};
list D = {facs};
list Zl = {zs};
int n = size(D); int k, j, m; ideal G, Mn, Nn; ideal bad = 1;
for (k = 1; k < 2^n; k++) {{
  G = 0; m = 0;
  for (j = 1; j <= n; j++) {{ if ((k div 2^(j-1)) mod 2 == 1) {{ G = G + D[j]; m++; }} }}
  if (m <= nvars(R) + 1) {{
    Mn = minor(jacob(G), m); Nn = std(G + Mn);
    if (dim(Nn) >= 0) {{ bad = intersect(bad, Nn); }}
  }}
}}
bad = std(bad);
print("RESULT {name} nfactors " + string(n) + " dim(bad) " + string(dim(bad)));
if (dim(bad) >= 0) {{
  list P = minAssGTZ(bad); int i;
  ideal Si; string on;
  for (i = 1; i <= size(P); i++) {{
    Si = std(P[i]); on = "";
    for (j = 1; j <= n; j++) {{ if (reduce(D[j], Si) == 0) {{ on = on + " " + string(j); }} }}
    print("COMP {name} " + string(i) + " dim " + string(dim(Si)) + " on [" + on + " ] : " + string(P[i]));
  }}
}}
print("FACTORS {name}: " + string(D));
print("ZFACTORS {name}: " + string(Zl));
quit;
"""


def run_charts(charts: dict, T=Fraction(17, 10), exe: str | None = None, jobs: int | None = None) -> dict:
    """Run ``singular_script`` on every chart (in parallel, one process per core by default; no time limit) and
    parse the output: for each chart its factors and its bad components (index, dimension, factors containing it,
    generators)."""
    exe = exe or singular_checks.find_singular()
    if not exe:
        raise FileNotFoundError("Singular not found: put it on the PATH or set GEOCUSP_SINGULAR")
    env = singular_checks._environment(exe)
    with tempfile.TemporaryDirectory() as tmp:
        def one(name):
            path = os.path.join(tmp, name + ".sing")
            with open(path, "w") as fh:
                fh.write(singular_script(name, charts[name], T))
            return name, subprocess.run([exe, "-q", path], capture_output=True, text=True, env=env).stdout
        with ThreadPoolExecutor(max_workers=jobs or os.cpu_count() or 1) as pool:
            outs = dict(pool.map(one, list(charts)))
    res = {}
    for name, txt in outs.items():
        fac = re.search(r"^FACTORS \S+: (.*)$", txt, re.M)
        if fac is None:
            raise RuntimeError(f"Singular gave no result for chart {name}:\n{txt[-2000:]}")
        comps = [(int(i), int(dm), [int(x) for x in on.split()], gens)
                 for i, dm, on, gens in re.findall(r"^COMP \S+ (\d+) dim (\d+) on \[([^\]]*)\] : (.*)$", txt, re.M)]
        res[name] = {"factors": fac.group(1).split(","), "components": comps}
    return res


def _locals(chart):
    return {v: sp.Symbol(v) for v in chart["coords"] + ["a"]}


def classify_t_free(charts: dict, results: dict) -> dict:
    """D13's rule. A bad component is allowed if it lies on both T1' and T2' (factors whose only source is X1,
    resp. X2, and which are not exceptional), or in {alpha = 0} or {alpha = -1} of an F chart. Each control must
    have a component that is neither."""
    lines, ok, ctrl = [], True, {}
    for name, ch in charts.items():
        loc = _locals(ch)
        vs = [loc[v] for v in ch["coords"]]
        facs = [sp.expand(sp.sympify(f.replace("^", "**"), locals=loc)) for f in results[name]["factors"]]
        src = {sp.expand(sp.sympify(k, locals=loc)): v for k, v in ch["sources"].items()}

        def sources(f):
            return next((v for k, v in src.items() if sp.expand(k - f) == 0 or sp.expand(k + f) == 0), [])
        if name.startswith("ctrl"):
            ctrl[name] = False
        for idx, dim, on, gens in results[name]["components"]:
            S = [{"exc"} if str(facs[i - 1]) in ch["exc"] else set(sources(facs[i - 1])) for i in on]
            on12 = any(s == {"X1"} for s in S) and any(s == {"X2"} for s in S)
            cusp = False
            if "al" in loc:
                G = [sp.sympify(g.replace("^", "**"), locals=loc) for g in gens.split(",")]
                gb = sp.groebner(G, *vs, order="grevlex")
                cusp = gb.reduce(sp.expand(loc["al"] * (loc["al"] + 1)))[1] == 0
            good = on12 or cusp
            if name.startswith("ctrl"):
                ctrl[name] |= not good
            else:
                ok &= good
            lines.append((name, idx, dim, [sorted(s) for s in S],
                          "on T1' and T2'" if on12 else ("alpha in {0, -1}" if cusp else "neither")))
    return {"components": lines, "allowed": ok, "controls_fail": ctrl,
            "passed": ok and bool(ctrl) and all(ctrl.values())}


def classify_e34(charts: dict, results: dict, T=Fraction(17, 10)) -> dict:
    """D10's rule: no bad component of a blown-up chart contains a point of E34 (N = 0) over beta = 0; the control
    must contain the crossing point."""
    T = Fraction(T)
    mp2 = sp.Rational((T * (T + 1)).numerator, (T * (T + 1)).denominator)
    ok, hit_ctrl, lines = True, False, []
    for name, ch in charts.items():
        loc = _locals(ch)
        vs = [loc[v] for v in ch["coords"]]
        for idx, dim, on, gens in results[name]["components"]:
            G = [sp.sympify(g.replace("^", "**"), locals=loc) for g in gens.split(",")] + [loc["a"] ** 2 - mp2]
            extra = [loc["be"]] + ([loc["N"]] if "N" in loc else [loc["bb"], loc["cc"], loc["nu"], loc["m"]])
            hit = list(sp.groebner(G + extra, *vs, loc["a"], order="grevlex").exprs) != [1]
            lines.append((name, idx, dim, hit))
            if name.startswith("ctrl"):
                hit_ctrl |= hit
            else:
                ok &= not hit
    return {"components": lines, "blown_up_charts_normal": ok, "control_contains_crossing": hit_ctrl,
            "passed": ok and hit_ctrl}


# ---------------------------------------------------------------------------------------------------------------

def _main(argv):
    what = argv[1] if len(argv) > 1 else "all"
    T = Fraction(argv[2]) if len(argv) > 2 else Fraction(17, 10)
    if what in ("rows", "all"):
        for piece in (1, 2):
            r = deformation_check(piece)
            print(f"piece {piece}: s* = {r['s_star']}, raises {dict((k, str(v)) for k, v in r['met'].items())}, "
                  f"min {r['min_raise']}, poles on {r['poles_only_on_unmet']}")
        both = dict(ROWS_FIRST, **{k: UNMET_FIRST[k] for k in ("T1'", "T2'")})
        print("with T1' and T2' added: LP max t =", round(lp_optimum(both), 9), "certificate",
              farkas_certificate(both))
    if what in ("identities", "all"):
        for k, v in lemma_b_identities().items():
            print("holds" if v else "FAILS", "|", k)
    if what in ("bounds", "all"):
        print("Lemma B item 1, smallest ratios at T =", T, ":", keyhole_bounds(T))
    if what in ("t-free", "all"):
        ch = zbar_charts(T, with_x4=False, jacobian=False)
        r = classify_t_free(ch, run_charts(ch, T))
        for line in r["components"]:
            print(*line)
        print("D13:", "PASS" if r["passed"] else "FAIL", "| controls fail:", r["controls_fail"])
    if what in ("e34", "all"):
        ch = e34_charts(T)
        r = classify_e34(ch, run_charts(ch, T), T)
        print("D10 at T =", T, ":", "PASS" if r["passed"] else "FAIL", "| closed forms:", e34_closed_forms(T),
              "| control contains the crossing:", r["control_contains_crossing"])


if __name__ == "__main__":
    _main(sys.argv)
