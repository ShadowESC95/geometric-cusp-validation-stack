"""A second interval engine, computed by Arb, for the repository's interval covers (run 42).

`certificate_iv`, `phase_bound_iv` and `scaled_limit` prove their inequalities with `mpmath.iv`. This module
supplies an engine with the same interface (the part those modules use: `mpf`, `sqrt`, `sin`, `cos`, `pi`, `dps`),
computed by Arb through python-flint, and re-runs any box of the documented covers with both engines.

An interval is a pair of exact endpoints (Arb balls of radius 0). Every endpoint of a result is the lower or upper
end of an Arb ball operation on exact endpoints at `PREC` bits. Midpoint-radius balls cannot be used directly,
because the covers need intervals such as [0, s] whose ends are exact. Division by an interval containing 0, and
the square root of an interval with a negative lower end, raise, which the covers count as a failed box. `sin` and
`cos` are exact images: the Arb values at the endpoints, widened to +-1 where an extremum may lie inside (decided
conservatively). With Arb's own `sin` of a wide ball the enclosures are valid but wider, and the reported floats
differ from mpmath's by up to 8e-7 relative (run 42, rule 2).

What was run (internal runs; GATE_6_CONTOUR section 9 and GATE_6_PHASE section 7 give the account):
- Run 42, with a prototype of this engine that used Arb's own sin and cos: on every box of the contour certificate
  (12 128 and 2 x 12 268 boxes), of the phase bound (2 x 12 268 and 2 x 80) and of the scaled covers, every
  condition holds and the documented maxima are reproduced. The registered agreement rule (floats within 1e-12)
  failed: Arb's sin and cos of a wide ball are wider, and every difference was on the safe side.
- Run 42b (post hoc), the prototype with the exact-image sin and cos of this module: every float within 1e-12.
- Run 42c, this module, on the graded covers towards the degenerate squares (13 186 boxes): every condition holds.
  The registered absolute tolerance 1e-12 failed for values above about 4 500; the differences are one unit in the
  last place of a double. They come from the conversion of endpoints to doubles: mpmath truncates towards zero,
  python-flint rounds to nearest.
- An internal review re-ran all 74 954 boxes and limits with this module: no failure in either engine, no boolean
  differs, every float within one unit in the last place, and the interval intermediates agree to 3e-27 relative
  (3.6e-17 at the degenerate ends, mpmath's precision after cancellation).

The two engines share the cover code: formulas, conditions, box edges and control flow. So this checks the interval
arithmetic, not the formulas. Near the degenerate ends the result rests on this module's sin and cos: with Arb's own
sin and cos the graded boxes fail (H1) from about 1.5e-3 from the end.
"""
from __future__ import annotations

import math
from contextlib import contextmanager
from fractions import Fraction

import numpy as np
from flint import arb, ctx

PREC = 128


# ---------------------------------------------------------------------------------------------------------------
# The engine
# ---------------------------------------------------------------------------------------------------------------
def _pt(x) -> arb:
    """An exact point, or a ball for a decimal string (callers take its lower or upper end)."""
    if isinstance(x, arb):
        return x
    if isinstance(x, bool):
        return arb(int(x))
    if isinstance(x, (int, np.integer)):
        return arb(int(x))
    if isinstance(x, (float, np.floating)):
        if not math.isfinite(float(x)) or not np.isfinite(x):
            raise ArithmeticError("non-finite endpoint")
        num, den = x.as_integer_ratio()     # exact, for doubles and for wider numpy floats
        return arb(num) / arb(den) if den != 1 else arb(num)
    if isinstance(x, Fraction):
        return arb(x.numerator) / arb(x.denominator)
    if isinstance(x, str):
        return arb(x)
    try:                                    # an mpmath mpf, exactly, through its binary representation
        sign, man, exp, _ = x._mpf_
    except AttributeError:
        raise TypeError(f"cannot convert {type(x)}") from None
    if man == 0:
        if exp != 0:                        # mpmath's encodings of inf, -inf and nan
            raise ArithmeticError("non-finite endpoint")
        return arb(0)
    m = -int(man) if sign else int(man)
    return arb(m) * arb(2) ** int(exp) if exp >= 0 else arb(m) / arb(2) ** int(-exp)


def _lo(b: arb) -> arb:
    r = b.lower()
    if not r.is_finite():
        raise ArithmeticError("unbounded endpoint")
    return r


def _hi(b: arb) -> arb:
    r = b.upper()
    if not r.is_finite():
        raise ArithmeticError("unbounded endpoint")
    return r


class _Key:
    """Total order on exact Arb points, for min and max (decided exactly)."""

    __slots__ = ("x",)

    def __init__(self, x):
        self.x = x

    def __lt__(self, o):
        return self.x < o.x

    def __gt__(self, o):
        return self.x > o.x


class ArbInterval:
    """[a, b] with exact Arb endpoints. Built from a number, a decimal string, an mpmath mpf, or [lo, hi]."""

    __slots__ = ("a", "b")

    def __init__(self, x=0, _ab=None):
        if _ab is not None:
            self.a, self.b = _ab
            return
        if isinstance(x, ArbInterval):
            self.a, self.b = x.a, x.b
            return
        if isinstance(x, (list, tuple)):
            lo, hi = x
            lo = lo.a if isinstance(lo, ArbInterval) else lo
            hi = hi.b if isinstance(hi, ArbInterval) else hi
            self.a, self.b = _lo(_pt(lo)), _hi(_pt(hi))
        else:
            p = _pt(x)
            self.a, self.b = _lo(p), _hi(p)
        if self.a > self.b:
            raise ValueError("empty interval")

    @staticmethod
    def _c(x) -> "ArbInterval":
        return x if isinstance(x, ArbInterval) else ArbInterval(x)

    def __repr__(self):
        return f"[{self.a.mid().str(25, radius=False)}, {self.b.mid().str(25, radius=False)}]"

    def __neg__(self):
        return ArbInterval(_ab=(-self.b, -self.a))

    def __pos__(self):
        return self

    def __add__(self, o):
        o = ArbInterval._c(o)
        return ArbInterval(_ab=(_lo(self.a + o.a), _hi(self.b + o.b)))

    __radd__ = __add__

    def __sub__(self, o):
        o = ArbInterval._c(o)
        return ArbInterval(_ab=(_lo(self.a - o.b), _hi(self.b - o.a)))

    def __rsub__(self, o):
        return ArbInterval._c(o) - self

    def __mul__(self, o):
        o = ArbInterval._c(o)
        ps = (self.a * o.a, self.a * o.b, self.b * o.a, self.b * o.b)
        return ArbInterval(_ab=(min((_lo(p) for p in ps), key=_Key), max((_hi(p) for p in ps), key=_Key)))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = ArbInterval._c(o)
        if not (o.a > 0 or o.b < 0):
            raise ZeroDivisionError("division by an interval containing 0")
        qs = (self.a / o.a, self.a / o.b, self.b / o.a, self.b / o.b)
        return ArbInterval(_ab=(min((_lo(q) for q in qs), key=_Key), max((_hi(q) for q in qs), key=_Key)))

    def __rtruediv__(self, o):
        return ArbInterval._c(o) / self

    def __pow__(self, n):
        if isinstance(n, Fraction) and n.denominator == 1:
            n = n.numerator
        if not isinstance(n, (int, np.integer)):
            raise TypeError("only integer powers")
        n = int(n)
        if n < 0:
            return ArbInterval(1) / (self ** (-n))
        if n == 0:
            return ArbInterval(1)
        if n % 2 == 1 or self.a >= 0:
            return ArbInterval(_ab=(_lo(self.a ** n), _hi(self.b ** n)))
        if self.b <= 0:
            return ArbInterval(_ab=(_lo(self.b ** n), _hi(self.a ** n)))
        return ArbInterval(_ab=(arb(0), max(_hi(self.a ** n), _hi(self.b ** n), key=_Key)))

    # the covers never compare intervals; fail loudly if they do
    def __lt__(self, o):
        raise TypeError("interval comparison")

    __le__ = __gt__ = __ge__ = __eq__ = __ne__ = __lt__
    __hash__ = None

    def __bool__(self):
        raise TypeError("interval truth value")


def sqrt(x) -> ArbInterval:
    x = ArbInterval._c(x)
    if not x.a >= 0:
        raise ArithmeticError("square root of a negative number")
    return ArbInterval(_ab=(_lo(x.a.sqrt()), _hi(x.b.sqrt())))


def _extremum_may_lie_in(x: ArbInterval, offset: arb, period: arb) -> bool:
    """Whether offset + n period may lie in [x.a, x.b] for an integer n (True when undecided)."""
    n0 = int(math.floor(float((x.a - offset) / period))) - 1
    for n in range(n0, n0 + 4):
        p = offset + n * period
        if not (p < x.a or p > x.b):
            return True
    return False


def _image(f, x: ArbInterval, max_at: arb, min_at: arb) -> ArbInterval:
    if x.b - x.a >= 6:                      # wider than 6 < 2 pi only if it may contain a whole period
        return ArbInterval(_ab=(arb(-1), arb(1)))
    if abs(x.a) > 1e12 or abs(x.b) > 1e12:  # the period index below goes through a double: be safe
        return ArbInterval(_ab=(arb(-1), arb(1)))
    fa, fb = f(x.a), f(x.b)
    lo = min(_lo(fa), _lo(fb), key=_Key)
    hi = max(_hi(fa), _hi(fb), key=_Key)
    two_pi = 2 * arb.pi()
    if _extremum_may_lie_in(x, max_at, two_pi):
        hi = arb(1)
    if _extremum_may_lie_in(x, min_at, two_pi):
        lo = arb(-1)
    return ArbInterval(_ab=(max(lo, arb(-1), key=_Key), min(hi, arb(1), key=_Key)))


def sin(x) -> ArbInterval:
    return _image(lambda t: t.sin(), ArbInterval._c(x), arb.pi() / 2, -arb.pi() / 2)


def cos(x) -> ArbInterval:
    return _image(lambda t: t.cos(), ArbInterval._c(x), arb(0), arb.pi())


class ArbEngine:
    """Stands in for `mpmath.iv` in `certificate_iv`, `phase_bound_iv` and `scaled_limit`."""

    mpf = ArbInterval
    sqrt = staticmethod(sqrt)
    sin = staticmethod(sin)
    cos = staticmethod(cos)

    def __init__(self):
        self.dps = 30                       # accepted and ignored: the precision is PREC bits

    @property
    def pi(self) -> ArbInterval:
        p = arb.pi()
        return ArbInterval(_ab=(_lo(p), _hi(p)))


iv = ArbEngine()


@contextmanager
def engine(name: str):
    """Within the block the three interval modules use mpmath.iv ('mp') or this engine ('arb')."""
    from mpmath import iv as mp_iv

    from . import certificate_iv as ci
    from . import phase_bound_iv as pbi
    from . import scaled_limit as sl

    chosen = {"mp": mp_iv, "arb": iv}[name]
    saved = (ci.iv, pbi.iv, sl.iv, ctx.prec)
    ci.iv = pbi.iv = sl.iv = chosen
    ctx.prec = PREC
    try:
        yield chosen
    finally:
        ci.iv, pbi.iv, sl.iv, ctx.prec = saved


# ---------------------------------------------------------------------------------------------------------------
# Box-by-box comparison of the two engines
# ---------------------------------------------------------------------------------------------------------------
def _plain(v):
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer, float, np.floating)):
        return float(v)
    if isinstance(v, dict):
        return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    return v


def differences(a, b, tol: float = 1e-12, path: str = "") -> list:
    """Where two result structures differ: booleans that differ, floats further apart than `tol`."""
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k == "sigma":                # each engine's own enclosure of the box edges
                continue
            if k not in a or k not in b:
                out.append((f"{path}/{k}", "missing"))
            else:
                out += differences(a[k], b[k], tol, f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [(path, "length")]
        for i, (x, y) in enumerate(zip(a, b)):
            out += differences(x, y, tol, f"{path}[{i}]")
    elif isinstance(a, bool) or isinstance(b, bool):
        if not (isinstance(a, bool) and isinstance(b, bool)) or a != b:
            out.append((path, a, b))
    elif isinstance(a, float) and isinstance(b, float):
        if math.isfinite(a) and math.isfinite(b):
            if abs(a - b) > tol:
                out.append((path, a, b))
        elif not (a == b or (math.isnan(a) and math.isnan(b))):
            out.append((path, a, b))
    elif a != b:
        out.append((path, a, b))
    return out


def _run(name, f, *args):
    with engine(name):
        try:
            return _plain(f(*args))
        except (ArithmeticError, ZeroDivisionError) as error:
            return {"error": f"{type(error).__name__}: {error}"}


def uniform_box(kind: str, region: str, lo: float, hi: float) -> dict:
    """One box of `certificate_iv.cover` (kind 'certificate') or `phase_bound_iv.cover` (kind 'phase')."""
    from . import certificate_iv as ci
    from . import phase_bound_iv as pbi

    if kind == "certificate":
        f, args = ci.interval_certificate, (region, lo, hi)
    elif kind == "phase":
        f, args = pbi.interval_phase_bound, (region, lo, hi, True)
    else:
        raise ValueError("kind is 'certificate' or 'phase'")
    mp_r, arb_r = _run("mp", f, *args), _run("arb", f, *args)
    if kind == "certificate":
        passes = arb_r.get("all") is True
    else:                                   # the documented phase covers claim (R7) on every box as well
        passes = arb_r.get("all_conditions") is True and arb_r.get("R7_outer_exact") is True
    return {"lo": lo, "hi": hi, "mp": mp_r, "arb": arb_r, "arb_passes": passes,
            "differences": differences(mp_r, arb_r)}


def uniform_recheck(kind: str, region: str, a: float, b: float, n: int, indices) -> dict:
    """The boxes `indices` of the cover of [a, b] by n boxes, with the edges `cover()` uses (np.linspace)."""
    edges = np.linspace(a, b, n + 1)
    boxes = [uniform_box(kind, region, float(edges[i]), float(edges[i + 1])) for i in indices]
    return {"boxes": len(boxes), "arb_failures": sum(not x["arb_passes"] for x in boxes),
            "boxes_with_differences": sum(bool(x["differences"]) for x in boxes), "results": boxes}


def scaled_box(region: str, end: str, d_hi: float, boxes: int, index: int) -> dict:
    """One box of `scaled_limit.scaled_cover`, each engine with its own enclosures of the edges."""
    from . import scaled_limit as sl

    def one():
        full = sl.box_from_d(0.0, d_hi)
        lo, hi = full.lo, full.hi
        flo, fhi = float(lo), float(hi)
        inner = [flo + (fhi - flo) * i / boxes for i in range(1, boxes)]
        edges = [lo] + [x for x in inner if flo < x < fhi] + [hi]
        r = sl.check_box(region, end, sl.Box(edges[index], edges[index + 1]))
        return {"ok": r["ok"], "cert": r["cert"], "phase": r.get("phase"), "error": r.get("error")}

    mp_r, arb_r = _run("mp", one), _run("arb", one)
    return {"case": (region, end), "index": index, "mp": mp_r, "arb": arb_r, "arb_passes": arb_r.get("ok") is True,
            "differences": differences(mp_r, arb_r)}


def scaled_limit_point(region: str, end: str) -> dict:
    """The limit sigma = [0, 0]: the scaled certificate and, off the region '--', the scaled phase bound."""
    from . import scaled_limit as sl

    def one():
        box = sl.Box(0, 0)
        out = {"cert": sl.scaled_certificate(region, end, box)}
        if region != "--":
            out["phase"] = sl.scaled_phase_bound(region, end, box)
        return out

    mp_r, arb_r = _run("mp", one), _run("arb", one)
    return {"case": (region, end), "mp": mp_r, "arb": arb_r, "differences": differences(mp_r, arb_r)}
