"""The conditions (C1) to (C8) on the radii of Proposition CH (docs/GATE_6_CHAIN.md), certified in Arb.

Every condition is an inequality between explicit functions of the radii and of T = t/s. Conditions between rational
numbers are decided exactly. The others are evaluated in ball arithmetic at 128 bits, and hold when the whole ball of
the margin is positive. A maximum over an interval is enclosed on closed subintervals, so nothing is sampled. T may be
a whole interval: `cover` certifies the conditions for every T in [1/4, 4].

    PYTHONPATH=src python -m geocusp.chain_radii
"""
from __future__ import annotations

from contextlib import contextmanager
from fractions import Fraction as Fr

from flint import arb, ctx

PREC = 128
SUBINTERVALS = 4000

_BASE = dict(R="0.05", Rb="0.1", RY="0.02", Rt="0.02", c1="0.05", Ymax="0.5", A1="1.2", A3="2.2", nu1="0.5")
_06 = dict(_BASE, Rb="0.0912", RY="0.01", Rt="0.01")
_4 = dict(_BASE, A1="1.45", A3="2.45")
_025 = dict(R="0.0164", Rb="0.0615", RY="0.00437", Rt="0.00437", c1="0.0121", Ymax="0.5", A1="1.07", A3="2.06", nu1="0.0831")
#: square T -> (radii of the edge piece 0 < beta < 1, at T; radii of the other piece, at 1/T)
CERTIFIED = {Fr(17, 10): (_BASE, _06), Fr(3, 5): (_06, _06), Fr(4): (_4, _025)}


@contextmanager
def _precision():
    saved, ctx.prec = ctx.prec, PREC
    try:
        yield
    finally:
        ctx.prec = saved


def radii(**kw) -> dict:
    """Exact radii: R_x = R_b, R_y = R_b R_Y, r_max = R_Y and r_0 = R_Y/(5(1 + A_1)) unless given."""
    P = {k: Fr(v) for k, v in kw.items()}
    P.setdefault("Rx", P["Rb"])
    P.setdefault("Ry", P["Rb"] * P["RY"])
    P.setdefault("rmax", P["RY"])
    P.setdefault("r0", P["RY"] / (5 * (1 + P["A1"])))
    return P


def _ball(q) -> arb:
    q = Fr(q)
    return arb(q.numerator) / arb(q.denominator)


def _sqrt(x: arb) -> arb:
    """Square root of a ball whose true values are >= 0; the ball itself may reach below 0."""
    if x.lower() >= 0:
        return x.sqrt()
    top = x.upper()
    return arb(0).union(top.sqrt()) if top > 0 else arb(0)


def _max(x: arb, y: arb) -> arb:
    if x > y:
        return x
    if y > x:
        return y
    return arb(max(x.mid() + x.rad(), y.mid() + y.rad()))


def _sup(f, lo: arb, hi: arb, n: int = SUBINTERVALS) -> arb:
    """An upper bound of max f on [lo, hi]. A value that is not finite is an error: a NaN compares as False with
    everything and would otherwise drop out of the maximum unnoticed."""
    h, best = (hi - lo) / n, None
    for i in range(n):
        v = f(arb(lo + (i + arb("0.5")) * h, h / 2 * (1 + arb("1e-30"))))
        top = arb(v.mid() + v.rad())
        if not top.is_finite():
            raise ArithmeticError(f"no finite enclosure on subinterval {i}")
        best = top if best is None or top > best else best
    return best


# The bounds of the lemmas, as printed in GATE_6_GLOBAL section 7 -----------------------------------------------------
def _near_square(R, T):                                             # T': delta(R)
    alpha, rho = R * (1 + 2 * R), 2 * R * R * (1 + R)
    return R + alpha * (1 + R / T) + rho / T + 2 * (T * (1 + T)).sqrt() / T * rho.sqrt()


def _tube(beta, radius, T):                                         # A'': delta_beta(radius)
    alpha, rho = radius * (1 + 2 * beta), 2 * beta * (1 - beta) * radius
    return (alpha * (1 + beta / T) + rho / T + 2 * (T * (1 + T)).sqrt() / T * _sqrt(rho)) / (1 - beta)


def _tube_corner1(b, RY, T):                                        # delta_{1-b}(b R_Y), the b cancelled
    c = 2 * (T * (1 + T)).sqrt() / T
    return RY * (3 - 2 * b) * (1 + (1 - b) / T) + 2 * (1 - b) * b * RY / T + c * _sqrt(2 * (1 - b) * RY)


def _tube_34(b, radius, T):                                         # A'' part 3: delta'_b(radius)
    c, k = 2 * (T * (1 + T)).sqrt(), (T / (T + 1)).sqrt()
    step = _sqrt(2 * radius * (T + 1 - b) / (T + 1))
    d_r = 2 * k * step + step ** 2
    d_a = (b * d_r + c * step) / (T + 1 - b) + radius
    d_w = d_a * abs(1 - b) + b * d_r
    return _max(d_w * (T + 1) / T, b * d_w / (1 - b / (T + 1)))


def _t4(T, Rb, RY, Rbeta, Ry):                                      # Lemma T4: near qbar, qbar_1, vbar, qbar_2
    c, k = 2 * (T * (1 + T)).sqrt(), (T / (T + 1)).sqrt()
    rho = 2 * Rbeta * (1 + Rbeta) * Ry
    q = (Ry * (1 + 2 * Rbeta) * (1 + Rbeta / T) + rho / T + (c / T) * rho.sqrt()) / (1 - Rbeta)
    p1 = 2 * (1 + Rb) * RY
    q1 = (1 + 1 / T) * RY * (1 + 2 * Rb) + (c / T) * p1.sqrt() + (Rb / T) * (p1 + RY * (1 + 2 * Rb))
    p2 = 2 * RY * (T + 1 + Rb) / (T + 1)
    d_r = 2 * k * p2.sqrt() + p2
    d_a = (Rb * d_r + c * p2.sqrt()) / (T + 1 - Rb) + RY
    d_w = (1 + Rb) * d_a + Rb * d_r
    w, v = d_w * (T + 1) / T, Rb * d_w * (T + 1) / (T + 1 - Rb)
    return q, q1, v, (w + v) / (1 - v)


def conditions(T, P: dict, T_hi=None, n: int = SUBINTERVALS) -> dict:
    """name -> (holds, margin); margin is None for a condition decided in exact rationals.

    With T_hi, for every T in [T, T_hi] at once. Each maximum is enclosed on n subintervals.
    """
    T, P = Fr(T), radii(**P)
    T_hi = T if T_hi is None else Fr(T_hi)
    out = {}

    def sup(f, lo, hi):
        return _sup(f, lo, hi, n)

    def exact(name, holds):
        out[name] = (bool(holds), None)

    def less(name, value, bound):
        margin = bound - value
        out[name] = (bool(margin > 0), margin)

    with _precision():
        t, one = (_ball(T) if T_hi == T else _ball(T).union(_ball(T_hi))), arb(1)
        R, Rb, RY, Rt, Ry, c1, Ymax, A1, A3, Rx, nu1, rmax = (
            _ball(P[k]) for k in ("R", "Rb", "RY", "Rt", "Ry", "c1", "Ymax", "A1", "A3", "Rx", "nu1", "rmax"))
        k, rc, pi, c = (t / (t + 1)).sqrt(), c1.sqrt(), arb.pi(), 2 * (t * (t + 1)).sqrt()

        less("C1 T': delta(R) < 1", _near_square(R, t), one)
        exact("C1 Rt/(1-R) <= R", P["Rt"] / (1 - P["R"]) <= P["R"])
        less("C1 T4 near: qbar < 1", _t4(t, Rb, RY, R, Rt / (1 - R))[0], one)
        less("C1 tube, beta <= R", sup(lambda b: _tube(b, Rt / (1 - b), t), arb(0), R), one)
        _, q1, v, q2 = _t4(t, Rb, RY, R, Ry)
        less("C2 T4: qbar_1 < 1", q1, one)
        less("C2 tube, b <= R_b", sup(lambda b: _tube_corner1(b, RY, t), arb(0), Rb), one)
        less("C3 T4: vbar < 1", v, one)
        less("C3 T4: qbar_2 < 1", q2, one)
        less("C4 middle tube", sup(lambda b: _tube(b, Ry, t), R, 1 - Rb), one)
        less("C4 tube around (3,4)", sup(lambda b: _tube_34(b, RY, t), Rx, one), one)
        exact("C4 R + R_b < 1", P["R"] + P["Rb"] < 1)
        s = arb(7) / 5
        less("C4 tube zones disjoint", sup(lambda b: _sqrt(s * (t + 1) * b * Ry) + _sqrt(s * (t + b) * (1 - b) * RY)
                                            - _sqrt(t * (1 - b)), R, 1 - Rb), arb(0))

        exact("C5 A1 >= 1", P["A1"] >= 1)
        exact("C5 A3 > max(1, A1)", P["A3"] > max(1, P["A1"]))
        exact("C5 r0 (1+A1) <= R_Y/5", P["r0"] * (1 + P["A1"]) <= P["RY"] / 5)
        less("C5 M1: 2 R_Y < c1", 2 * RY, c1)
        less("C5 M2: c1 < Y_max", c1, Ymax)
        less("C5 M3: (k+sqrt c1)^2 < (1-R_x) A1", (k + rc) ** 2, (1 - Rx) * A1)
        less("C5 M4: sqrt(c1/2+R_Y) < k-sqrt c1", (c1 / 2 + RY).sqrt(), k - rc)
        exact("C5 Y_max <= A3 - A1", P["Ymax"] <= P["A3"] - P["A1"])
        exact("C5 A3 > (1+R_x) A1", P["A3"] > (1 + P["Rx"]) * P["A1"])
        exact("C5 R_y >= R_x R_Y", P["Ry"] >= P["Rx"] * P["RY"])
        exact("C5 R_x = R_b", P["Rx"] == P["Rb"])
        exact("C5 R_x^2 R_Y/5 <= nu1/4", P["Rx"] ** 2 * P["RY"] / 5 <= P["nu1"] / 4)

        exact("C6 Q: R_x <= 0.1", P["Rx"] <= Fr(1, 10))
        exact("C6 Q: R_x^2 A1 <= R_Y", P["Rx"] ** 2 * P["A1"] <= P["RY"])
        exact("C6 Q: c1 >= 2.4 R_Y", P["c1"] >= Fr(12, 5) * P["RY"])
        exact("C6 Q: A3 - 1 >= R_x/A1", P["A3"] - 1 >= P["Rx"] / P["A1"])
        eps = Rx * (_ball("1.028") * k * rc + c1) / (t + 1)
        E = (eps + Rx * (k + rc) ** 2) / (1 - Rx)
        Pbar = ((k + rc) ** 2 + eps) / (1 - Rx)
        q = Rx * (A3 + 2 * c1 + Pbar)
        less("C6 Q'1", c1 / 2 + RY, (k - rc) ** 2 - E)
        less("C6 Q'2", q, (1 - Rx ** 2 / (t + 1) ** 2).sqrt())
        less("C6 Q'3", (k + rc) ** 2 + eps + c1 / 2, A3)
        less("C6 Q' item 4 below pi", pi / 2 + q.asin() + (Rx / (t + 1)).asin(), pi)
        less("C6 R_x A1 <= 2 c1 + Pbar", Rx * A1, 2 * c1 + Pbar)
        less("C6 q < 1", q, one)
        e, g = Rx / A3, A1 / A3
        B_min = ((t + 1).sqrt() - (t * A1).sqrt() / A3) ** 2
        D_max = e * (1 + g * (1 + e)) + c * (A1.sqrt() / A3) * e / (1 + (1 - e).sqrt())
        less("C6 Q'': g(1+e) < 1", g * (1 + e), one)
        less("C6 Q'': D_max < B_min", D_max, B_min)
        less("C6 Q'': Arg_A < pi/2", (g * e).asin() + (Rx * (1 + g * e)).asin() + (D_max / B_min).asin()
             + (g * e / (1 - g)).asin(), pi / 2)
        dQ = (R * _max(one, (1 + t) / (t * (1 - R))) + R * nu1 * ((t + R) / (t * (1 - R)) + 1 / t)
              + (c / t) * (R * nu1).sqrt())
        less("C6 Q'': dQ (1+r_max) < 1-r_max", dQ * (1 + rmax), 1 - rmax)
        less("C6 Q'': R + r_max < 1", R + rmax, one)
        less("C6 Q'': r_max < nu1", rmax, nu1)
        less("C6 Q'': Arg_B < pi/2", (dQ * (1 + rmax) / (1 - rmax)).asin()
             + _max(R / (1 - rmax), R / nu1).asin(), pi / 2)
        exact("C6 Q'': r0 <= r_max", P["r0"] <= P["rmax"])
        exact("C6 Q'': r_max <= 0.02", P["rmax"] <= Fr(1, 50))

        exact("C7 nu1 >= 1.4 Rt", P["nu1"] >= Fr(7, 5) * P["Rt"])
        widest = T_hi if T_hi >= 1 else (T_hi + 1) ** 2 / 4                  # max of (T+1-b) b on [0, 1]
        less("C7 part 1 misses the tube around (3,4)", s * RY * _ball(widest), t * ((1 - rmax) - dQ * (1 + rmax)))
        exact("C8 r0 <= Rt/5", P["r0"] <= P["Rt"] / 5)
    return out


def failures(T, P: dict) -> list:
    return [name for name, (holds, _) in conditions(T, P).items() if not holds]


def certify(T) -> dict:
    """All conditions for both edge pieces of the square T, which must be a key of CERTIFIED."""
    T = Fr(T)
    first, second = CERTIFIED[T]
    return {"first": conditions(T, first), "second": conditions(1 / T, second)}


#: (from, to, radii): two sets are enough for [1/4, 4], which T -> 1/T maps to itself
RANGE = ((Fr(1, 4), Fr(1), _025), (Fr(1), Fr(4), _4))


def _bisect(lo, hi, P, depth=0) -> list:
    bad = [name for name, (holds, _) in conditions(lo, P, hi, n=400).items() if not holds]
    if not bad:
        return [(lo, hi)]
    if depth == 9:
        raise ArithmeticError(f"not certified for T in [{lo}, {hi}]: {bad}")
    mid = (lo + hi) / 2
    return _bisect(lo, mid, P, depth + 1) + _bisect(mid, hi, P, depth + 1)


def cover(ranges=RANGE, pieces: int = 24) -> list:
    """Closed intervals, matching at exact rational ends, on each of which every condition holds for every T."""
    out = []
    for lo, hi, P in ranges:
        ends = [lo + (hi - lo) * Fr(i, pieces) for i in range(pieces + 1)]
        for a, b in zip(ends, ends[1:]):
            out += _bisect(a, b, P)
    if any(x[1] != y[0] for x, y in zip(out, out[1:])):
        raise ArithmeticError("the intervals do not match")
    return out


def main() -> None:
    for T in CERTIFIED:
        for piece, result in certify(T).items():
            bad = [n for n, (ok, _) in result.items() if not ok]
            small = min((float(m.mid()), n) for n, (_, m) in result.items() if m is not None)
            print(f"square T = {T}, {piece} edge piece: {len(result)} conditions, "
                  f"{'all hold' if not bad else 'FAIL: ' + '; '.join(bad)}; smallest margin in Arb {small[0]:.4f} ({small[1]})")
    intervals = cover()
    print(f"every T in [{intervals[0][0]}, {intervals[-1][1]}]: all conditions hold, {len(intervals)} intervals")
    print("control, the radii of T = 17/10 at 10/17, fails:", failures(Fr(10, 17), _BASE))


if __name__ == "__main__":
    main()
