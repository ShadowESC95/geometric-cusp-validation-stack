"""Good reduction at eta in Z (GATE_6_PROOF, "The Baikov frame", part 17).

At eta in Z the cohomology of U_B is that of the double cover X = {w^2 = 16 G} with the z-twist (part 15), and
X is the complement of E_0, ..., E_4 = {Z_i = 0} in the smooth quadric Xbar = {w^2 = Gbar} of P^5. Part 17 blows
up the vertex P~ and then one plane of each edge, Pi_(i,i+1) = {Z_i = Z_(i+1) = 0, st w = lam.Z}, and proves that
the result has normal crossings relative to Z_(l) for every odd prime l not dividing st(s+t); the finite-field
sums of parts 14 and 15 then compute the complex dimensions. The functions here are its checks.

unit_conditions(): every condition the local models use, for symbolic s, t, with its factorisation; each must be
  +-2^a s^b t^c (s+t)^d (so that it is a unit modulo every such l).
model_resolutions(): the local models (edge, edge at h~, corner, vertex, strata) and their blow-ups, with normal
  crossings checked over the integers in every chart by Singular's standard bases over Z.
nc_locus_mod_l(s, t, l): over F_l, the locus where Xbar is singular or the E_i fail to meet transversally,
  computed from Jacobians (Singular in characteristic l), compared with the predicted points and lines.
weight_six_test(hist, M, q, h4, h3): whether |S| > h4 q^2 + h3 q^(5/2) in every complex embedding, rigorously
  (Arb); by part 17's Lemma E this excludes h2 = 0.
"""
from __future__ import annotations

import itertools
import math
import subprocess

import sympy as sp

from .singular_checks import _environment, find_singular
from .twisted_basis import baikov_gram

S_, T_ = sp.symbols("s t")


def clean2(expr) -> tuple:
    """(ok, factored form): ok if expr is +-2^a s^b t^c (s+t)^d with a in Z (s, t the symbols named s, t)."""
    f = sp.factor(sp.together(expr))
    if f == 0:
        return False, f
    ok = True
    for part in sp.fraction(f):
        c, facs = sp.factor_list(sp.expand(part), S_, T_)
        cr = sp.Rational(c)
        if any(pr != 2 for pr in list(sp.factorint(abs(cr.p))) + list(sp.factorint(cr.q))):
            ok = False
        if not all(any(sp.expand(b - a) == 0 or sp.expand(b + a) == 0 for a in (S_, T_, S_ + T_)) for b, _ in facs):
            ok = False
    return ok, f


def _quadric():
    G, z = baikov_gram(S_, T_)
    G16 = sp.expand(16 * G)
    Z = sp.symbols("Z0:5")
    Gbar = sp.expand(Z[0] ** 2 * G16.subs({z[i]: Z[i + 1] / Z[0] for i in range(4)}))
    M = sp.Matrix(5, 5, lambda i, j: sp.Rational(1, 2) * sp.diff(Gbar, Z[i], Z[j]))
    return G16, z, Gbar, Z, M


def _expected_kernel(I) -> int:
    """Part 15, E7: dimension of the kernel of Gbar restricted to {Z_I = 0}."""
    nz = sorted(i for i in I if i)
    adj = len(nz) == 2 and (nz[1] - nz[0]) % 4 in (1, 3)
    if I == (0,) or (0 not in I and len(I) in (1, 3)) or (0 in I and len(I) == 3 and adj):
        return 1
    return 2 if (0 not in I and len(I) == 2 and adj) else 0


def _clean_minor(A, r):
    n, m = A.shape
    larger = r >= min(n, m) or all(sp.expand(A.extract(list(R), list(C)).det()) == 0
                                   for R in itertools.combinations(range(n), r + 1)
                                   for C in itertools.combinations(range(m), r + 1))
    for R in itertools.combinations(range(n), r):
        for C in itertools.combinations(range(m), r):
            d = sp.factor(A.extract(list(R), list(C)).det())
            if d != 0 and clean2(d)[0]:
                return d, larger
    return None, larger


def unit_conditions() -> dict:
    """Run 33, GR-E. Returns {"ok", "items": [(name, factored value, clean)], "kernels": {I: [vectors]}}.

    Items: E1 (the determinant of Gbar); for all 31 sets I, the rank of Gbar on {Z_I = 0} with a clean maximal minor,
    vanishing larger minors, the expected kernel dimension and a clean maximal minor of the kernel basis; the vertex
    P and the corners as kernels; for each edge, the rank-one coefficient m and the coefficients of lam
    (Gbar = (lam.Z)^2/m on {Z_i = Z_(i+1) = 0}), the two corners on it, dGbar/dZ_i and dGbar/dZ_(i+1) vanishing at one
    corner each and clean at the other, h~ on the edge line; for each corner (affine, G16), the leading coefficient
    A2 and the coordinate r0 of the corner, dG16/dz_b, the vanishing of the other partials, Q_c = A Y^2 + k z_a z_c with
    A, k clean and the coefficients of Y l-integral; at the vertex, the critical point, the Hessian and dGbar/dZ0."""
    G16, z, Gbar, Z, M = _quadric()
    items = []

    def rec(name, expr):
        ok, f = clean2(expr)
        items.append((name, f, ok))
        return ok

    ok = rec("E1 det of Gbar", M.det())
    kernels = {}
    for k in range(1, 6):
        for I in itertools.combinations(range(5), k):
            J = [j for j in range(5) if j not in I]
            if not J:
                continue
            MJ = M.extract(J, J)
            r = MJ.rank()
            d, larger = _clean_minor(MJ, r) if r > 0 else (sp.Integer(1), True)
            good = d is not None and larger and len(J) - r == _expected_kernel(I)
            vecs = []
            for v in MJ.nullspace():
                den = sp.lcm([sp.fraction(sp.together(x))[1] for x in v])
                full = [sp.Integer(0)] * 5
                for jj, x in zip(J, v):
                    full[jj] = sp.factor(sp.expand(sp.together(x * den)))
                vecs.append(full)
            if vecs:
                good &= _clean_minor(sp.Matrix(vecs), len(vecs))[0] is not None
            kernels[I] = vecs
            items.append((f"K {I}: rank {r}, kernel {len(J) - r}", d, bool(good)))
            ok &= bool(good)

    def proj_eq(u, v):
        return all(sp.expand(u[i] * v[j] - u[j] * v[i]) == 0 for i in range(5) for j in range(5))

    def in_span(v, basis):
        return sp.Matrix(basis + [v]).rank() == len(basis)

    ok &= rec("vertex: kernel of I=(0,) is P", 1 if proj_eq(kernels[(0,)][0], [0, 1, 1, 1, 1]) else 0)
    corner = {}
    for b in range(1, 5):
        a_, c_, d_ = (b - 2) % 4 + 1, b % 4 + 1, (b + 1) % 4 + 1
        v = kernels[(b,)][0]
        corner[b] = v
        ok &= rec(f"corner c_{b}: kernels of I=({b},) and of the triple agree",
                  1 if proj_eq(v, kernels[tuple(sorted((a_, b, c_)))][0]) else 0)
        ok &= rec(f"corner c_{b}: Z0", v[0])
        ok &= rec(f"corner c_{b}: Z{d_} (not on E_{d_})", v[d_])
        ok &= rec(f"corner c_{b}: on Z{a_} = Z{b} = Z{c_} = 0", 1 if all(v[i] == 0 for i in (a_, b, c_)) else 0)
    for i in range(1, 5):
        j = i % 4 + 1
        rest = [k for k in range(1, 5) if k not in (i, j)]
        Jn = [0] + rest
        MJ = M.extract(Jn, Jn)
        found = None
        for pos in range(3):
            m = sp.factor(MJ[pos, pos])
            if m != 0 and clean2(m)[0]:
                lam = [MJ[pos, q] for q in range(3)]
                if all(sp.expand(MJ[x, y] * m - lam[x] * lam[y]) == 0 for x in range(3) for y in range(3)):
                    found = (m, lam)
                    break
        ok &= rec(f"edge ({i},{j}): rank-one coefficient m", found[0] if found else 0)
        if not found:
            continue
        for nm, val in zip(["Z0"] + [f"Z{k}" for k in rest], found[1]):
            ok &= rec(f"edge ({i},{j}): lam coefficient of {nm}", val)
        cs = [b for b in range(1, 5) if corner[b][i] == 0 and corner[b][j] == 0]
        span = kernels[tuple(sorted((i, j)))]
        ok &= rec(f"edge ({i},{j}): two corners, on the edge line",
                  1 if len(cs) == 2 and all(in_span(corner[b], span) for b in cs) else 0)
        for var in (i, j):
            vals = {b: sp.factor(sp.diff(Gbar, Z[var]).subs({Z[k]: corner[b][k] for k in range(5)})) for b in cs}
            zeros = [b for b in cs if vals[b] == 0]
            nonz = [b for b in cs if vals[b] != 0]
            ok &= rec(f"edge ({i},{j}): dGbar/dZ{var} vanishes at exactly one corner",
                      1 if len(zeros) == 1 and len(nonz) == 1 else 0)
            if nonz:
                ok &= rec(f"edge ({i},{j}): dGbar/dZ{var} at c_{nonz[0]}", vals[nonz[0]])
        ok &= rec(f"edge ({i},{j}): h~ on the edge line", 1 if in_span(kernels[tuple(sorted((0, i, j)))][0], span) else 0)
        # the etale coordinates (u, a, b, mu) along the open edge line and at h~ (added after review 25):
        # phi = lam.Z / sqrt(m), a, b = w -+ phi, u = Z_i A with Gbar - phi^2 = Z_i A + Z_j B; F = w^2 - Gbar
        sm = S_ * T_ if sp.expand(found[0] - S_ ** 2 * T_ ** 2) == 0 else None
        ok &= rec(f"edge ({i},{j}): m = (st)^2", 0 if sm is None else 1)
        if sm is None:
            continue
        wv, tau = sp.symbols("w tau")
        Zs = [Z[0]] + [Z[q] for q in rest]
        phi = sum(found[1][q] * Zs[q] for q in range(3)) / sm
        g = sp.Poly(sp.expand(Gbar - phi ** 2), *Z)
        Aform = sp.expand(sp.cancel(sum(c * sp.prod([Z[q] ** e for q, e in enumerate(mon)])
                                        for mon, c in g.terms() if mon[i]) / Z[i]))
        Bform, rem = sp.div(sp.expand(Gbar - phi ** 2 - Z[i] * Aform), Z[j], *Z)
        ok &= rec(f"edge ({i},{j}): Gbar - phi^2 = Z_i A + Z_j B, A and B linear",
                  1 if rem == 0 and sp.Poly(Aform, *Z).total_degree() == 1 and sp.Poly(Bform, *Z).total_degree() == 1
                  else 0)
        F = wv ** 2 - Gbar
        fa, fb = wv - phi, wv + phi
        c1, c2 = (corner[b] for b in cs)
        for chart, mu, pt in ((0, rest[0], [c1[q] + tau * c2[q] for q in range(5)]),
                              (rest[0], 0, kernels[tuple(sorted((0, i, j)))][0])):
            pt = [sp.cancel(x / pt[chart]) for x in pt]
            vars_ = [wv] + [Z[q] for q in range(5) if q != chart]
            fs = [f.subs(Z[chart], 1) for f in (F, Z[i] * Aform, fa, fb, Z[mu])]
            J = sp.Matrix([[sp.diff(f, x) for x in vars_] for f in fs]).subs({Z[q]: pt[q] for q in range(5)}).subs(wv, 0)
            det = sp.factor(J.det())
            if chart == 0:
                # dF is proportional to du where B = 0 and du = 0 where A = 0; each vanishes at one corner only
                AB = sp.factor((Aform * Bform).subs(Z[chart], 1).subs({Z[q]: pt[q] for q in range(5)}))
                ok &= rec(f"edge ({i},{j}): Jacobian of (F, u, a, b, Z{mu}) on the open line, divided by A B",
                          sp.cancel(det / AB) if AB != 0 else 0)
            else:
                ok &= rec(f"edge ({i},{j}): Jacobian of (F, u, a, b, Z0) at h~ (chart Z{chart} = 1)", det)
    v_, za, zc = sp.symbols("v za zc")
    for b in range(1, 5):
        bi = b - 1
        a_, c_, d_ = (bi - 1) % 4, (bi + 1) % 4, (bi + 2) % 4
        A2, A1, A0 = sp.Poly(sp.expand(G16.subs({z[a_]: 0, z[bi]: 0, z[c_]: 0})), z[d_]).all_coeffs()
        ok &= rec(f"corner c_{b}: A2", A2)
        ok &= rec(f"corner c_{b}: double root", 1 if sp.expand(A1 ** 2 - 4 * A2 * A0) == 0 else 0)
        r0 = sp.factor(-A1 / (2 * A2))
        ok &= rec(f"corner c_{b}: r0", r0)
        cen = {z[a_]: 0, z[bi]: 0, z[c_]: 0, z[d_]: r0}
        ok &= rec(f"corner c_{b}: dG16/dz{b}", sp.diff(G16, z[bi]).subs(cen))
        ok &= rec(f"corner c_{b}: other partials vanish",
                  1 if all(sp.expand(sp.diff(G16, z[k]).subs(cen)) == 0 for k in range(4) if k != bi) else 0)
        Qc = sp.expand(G16.subs(z[bi], 0).subs({z[d_]: r0 + v_, z[a_]: za, z[c_]: zc}))
        P = sp.Poly(Qc, za, zc, v_)
        ok &= rec(f"corner c_{b}: Q_c homogeneous quadratic", 1 if all(sum(mm) == 2 for mm in P.monoms()) else 0)
        A = sp.factor(P.coeff_monomial(v_ ** 2))
        ok &= rec(f"corner c_{b}: A", A)
        al, ga = (sp.factor(P.coeff_monomial(x * v_) / (2 * A)) for x in (zc, za))
        kk = sp.factor(sp.cancel(sp.expand(Qc - A * (v_ + al * zc + ga * za) ** 2) / (za * zc)))
        ok &= rec(f"corner c_{b}: Q_c - A Y^2 is a multiple of za zc", 0 if kk.has(za, zc, v_) else 1)
        ok &= rec(f"corner c_{b}: k", kk)
        for nm, val in (("alpha", al), ("gamma", ga)):
            ok &= rec(f"corner c_{b}: denominator of {nm}", sp.fraction(sp.factor(val))[1])
        # the etale coordinates (z_a, z_c, a, b), a, b = sqrt(A) Y -+ w, and E_b = {k z_a z_c = -a b} (added after
        # review 25: registered in run 33 but not computed there)
        sq = S_ if sp.expand(A - S_ ** 2) == 0 else (T_ if sp.expand(A - T_ ** 2) == 0 else None)
        ok &= rec(f"corner c_{b}: A is s^2 or t^2", 0 if sq is None else 1)
        if sq is None:
            continue
        wv = sp.Symbol("w")
        Y = (z[d_] - r0) + al * z[c_] + ga * z[a_]
        fa, fb = sq * Y - wv, sq * Y + wv
        ok &= rec(f"corner c_{b}: w^2 - Q_c = -(a b + k z_a z_c)",
                  1 if sp.expand((wv ** 2 - Qc + fa * fb + kk * za * zc).subs({za: z[a_], zc: z[c_], v_: z[d_] - r0})) == 0
                  else 0)
        F = wv ** 2 - G16
        J = sp.Matrix([[sp.diff(f, x) for x in (wv,) + tuple(z)] for f in (F, z[a_], z[c_], fa, fb)])
        ok &= rec(f"corner c_{b}: Jacobian of (F, z_a, z_c, a, b)", J.subs(cen).subs(wv, 0).det())
    w, y2, y3, y4 = sp.symbols("w y2 y3 y4")
    loc = sp.expand(w ** 2 - Gbar.subs(Z[0], 0).subs({Z[1]: 1, Z[2]: 1 + y2, Z[3]: 1 + y3, Z[4]: 1 + y4}))
    at0 = {w: 0, y2: 0, y3: 0, y4: 0}
    ok &= rec("vertex: critical point", 1 if all(sp.diff(loc, x).subs(at0) == 0 for x in (w, y2, y3, y4)) else 0)
    ok &= rec("vertex: Hessian", sp.hessian(loc, (w, y2, y3, y4)).subs(at0).det())
    ok &= rec("vertex: dGbar/dZ0 at P", sp.diff(Gbar, Z[0]).subs({Z[0]: 0, Z[1]: 1, Z[2]: 1, Z[3]: 1, Z[4]: 1}))
    return {"ok": bool(ok), "items": items, "kernels": kernels}


# ---- the models (GR-M) -------------------------------------------------------------------------------------------

def _singular_integer(vars_, polys, exe) -> int:
    """|c| for the integer c in Singular's standard basis over Z of (polys) (1: unit ideal), or 0 if none."""
    ring = ",".join(str(v) for v in vars_)
    ideal = ",".join(sp.sstr(sp.expand(p)).replace("**", "^") for p in polys)
    scr = (f"ring r = integer, ({ring}), dp; option(redSB); ideal I = {ideal}; ideal J = std(I);"
           " int c = 0; int k; for (k = 1; k <= size(J); k++) { if (deg(J[k]) == 0) { c = int(leadcoef(J[k])); } }"
           " print(\"RESULT \" + string(c)); quit;")
    out = subprocess.run([exe, "-q"], input=scr, capture_output=True, text=True, env=_environment(exe))
    lines = [ln for ln in out.stdout.splitlines() if ln.startswith("RESULT ")]
    if not lines:
        raise RuntimeError(out.stdout + out.stderr)
    return abs(int(lines[0].split()[1]))


def _saturate(gens, e, vars_):
    """(gens) : e^infinity in Q[vars_]; every symbol in gens and e must be one of vars_."""
    extra = set().union(*(sp.sympify(g).free_symbols for g in list(gens) + [e])) - set(vars_)
    if extra:
        raise ValueError(f"saturation in the wrong ring: {sorted(map(str, extra))} not among the variables")
    T = sp.Symbol("T_aux")
    gb = sp.groebner(list(gens) + [1 - T * e], T, *vars_, order="lex")
    return [g for g in gb.exprs if not g.has(T)]


def _charts(vars_, comps, centres):
    """Blow up, in order, the strict transforms of the centres (pairs of polynomials in the original coordinates).
    Returns the final charts as (variables, [(name, component)]). Each strict transform must be two chart variables.
    The strict transform of a later centre is taken stage by stage: substitute, then saturate by the exceptional
    divisor in the ring of that stage's chart (review 25 found that saturating in the final chart's ring treated the
    variables of earlier stages as constants, which dropped centres)."""
    charts = [(list(vars_), list(comps), [])]
    for cname, cen in centres:
        new = []
        for vs, cs, hist in charts:
            gens = [sp.expand(g) for g in cen]
            empty = False
            for sub, big, svs in hist:
                gens = [sp.expand(g) for g in _saturate([sp.expand(g.subs(sub)) for g in gens], big, svs)]
                if any(g.is_number and g != 0 for g in gens):
                    empty = True
                    break
            if not empty:
                gens = list(sp.groebner(gens, *vs, order="grevlex").exprs)
                empty = any(g.is_number and g != 0 for g in gens)
            if empty:
                new.append((vs, cs, hist))
                continue
            if len(gens) != 2 or not all(g in vs for g in gens):
                raise ValueError(f"strict transform of {cname} is {gens}, not two chart variables")
            x, y = gens
            for big, small in ((x, y), (y, x)):
                nv = sp.Symbol(f"{small}_{len(hist)}{'a' if big == x else 'b'}")
                sub = {small: big * nv}
                ncs = []
                for nm, f in cs:
                    g = sp.expand(f.subs(sub))
                    while g != 0 and sp.expand(g.subs(big, 0)) == 0:
                        g = sp.expand(sp.cancel(g / big))
                    if not (g.is_number and g != 0):
                        ncs.append((nm, g))
                ncs.append((f"F[{cname}]", big))
                nvs = [nv if v == small else v for v in vs]
                new.append((nvs, ncs, hist + [(sub, big, nvs)]))
        charts = new
    return [(vs, cs) for vs, cs, _ in charts]


def _snc_primes(vs, cs, exe):
    """The primes to invert for normal crossings in this chart (None: not normal crossings over Q), and failures."""
    primes, failures = set(), []
    n = len(vs)
    for k in range(1, len(cs) + 1):
        for Sset in itertools.combinations(range(len(cs)), k):
            sub = [cs[i][1] for i in Sset]
            J = sp.Matrix([[sp.diff(f, v) for v in vs] for f in sub])
            minors = [d for cols in itertools.combinations(range(n), k)
                      if (d := sp.expand(J.extract(list(range(k)), list(cols)).det())) != 0] if k <= n else []
            c = _singular_integer(vs, sub + minors, exe)
            if c == 0:
                failures.append(tuple(cs[i][0] for i in Sset))
            else:
                primes |= set(sp.factorint(c))
    return (None if failures else sorted(primes)), failures


def _models():
    u, a, b, y = sp.symbols("u a b y")
    za, zc = sp.symbols("za zc")
    z = sp.symbols("z1:5")
    edge = [("Ei", u), ("Ei1", u - a * b)]
    corner = [("Ea", za), ("Ec", zc), ("Eb", za * zc - a * b)]
    strata = [(f"E{i + 1}", z[i]) for i in range(4)]
    out = [("control: edge", (u, a, b, y), edge, [], False),
           ("control: corner", (za, zc, a, b), corner, [], False),
           ("edge", (u, a, b, y), edge, [("Pi", (u, a))], True),
           ("edge at h~", (u, a, b, y), edge + [("E0", y)], [("Pi", (u, a))], True)]
    for f1, f2 in itertools.product((a, b), (a, b)):
        for first in ("ab", "bc"):
            cen = [("Pab", (za, f1)), ("Pbc", (zc, f2))]
            out.append((f"corner: za={f1}=0, zc={f2}=0, P{first} first", (za, zc, a, b), corner,
                        cen if first == "ab" else cen[::-1], True))
    out += [("strata 12, 34", z, strata, [("P12", (z[0], z[1])), ("P34", (z[2], z[3]))], True),
            ("strata 12, 23", z, strata, [("P12", (z[0], z[1])), ("P23", (z[1], z[2]))], True),
            ("strata 12, 23, 34, 41", z, strata, [("P12", (z[0], z[1])), ("P23", (z[1], z[2])),
                                                  ("P34", (z[2], z[3])), ("P41", (z[3], z[0]))], True)]
    return out


def model_resolutions(exe: str | None = None) -> list:
    """Run 33, GR-M: [(model, expected normal crossings, primes to invert or None, failures)] for every model.

    The vertex (E_0 = {x1^2 + ... + x4^2 = 0}, blown up at the origin) is included; there the prime 2 appears."""
    exe = exe or find_singular()
    if not exe:
        raise FileNotFoundError("Singular not found")
    res = []
    for name, vs, cs, centres, expect in _models():
        primes, fails = set(), []
        good = True
        for cvs, ccs in _charts(vs, cs, centres):
            p, f = _snc_primes(cvs, ccs, exe)
            if p is None:
                good = False
                fails += f
            else:
                primes |= set(p)
        res.append((name, expect, sorted(primes) if good else None, fails))
    x = sp.symbols("x1:5")
    for name, q, centred in (("control: vertex", sum(v ** 2 for v in x), False), ("vertex", sum(v ** 2 for v in x), True)):
        primes, fails, good = set(), [], True
        charts = [(list(x), [("E0", q)])] if not centred else []
        if centred:
            for jx in range(4):
                nv = [sp.Symbol(f"y{i + 1}") if i != jx else x[jx] for i in range(4)]
                g = sp.expand(sp.cancel(sp.expand(q.subs({x[i]: x[jx] * nv[i] for i in range(4) if i != jx})) / x[jx] ** 2))
                charts.append((nv, [("E0~", g), ("F", x[jx])]))
        for cvs, ccs in charts:
            p, f = _snc_primes(cvs, ccs, exe)
            if p is None:
                good = False
                fails += f
            else:
                primes |= set(p)
        res.append((name, centred, sorted(primes) if good else None, fails))
    return res


# ---- over F_l (GR-F) ---------------------------------------------------------------------------------------------

def _predicted(I, kernels):
    nz = sorted(i for i in I if i)
    adj = len(nz) == 2 and (nz[1] - nz[0]) % 4 in (1, 3)
    if not I:
        return []
    if I == (0,):
        return [[0, 1, 1, 1, 1]]
    if 0 not in I and len(I) == 1:
        return kernels[I]
    if 0 not in I and len(I) == 3 and I in ((1, 2, 3), (2, 3, 4), (1, 2, 4), (1, 3, 4)):
        return kernels[I]
    if 0 not in I and len(I) == 2 and adj:
        return kernels[I]
    if 0 in I and len(I) == 3 and adj:
        return kernels[I]
    return []


def nc_locus_mod_l(s, t, ell: int, kernels: dict | None = None, exe: str | None = None) -> list:
    """Run 33, GR-F at integers (s, t) and a prime ell: [(I, agrees)] for I = () (the singular locus of Xbar) and the
    31 sets I. The locus is the radical of (F, Z_I, dF/dw, dF/dZ_j for j not in I), saturated by the irrelevant
    ideal, over F_ell; it must equal the ideal of the span of the predicted points (w = 0), or be empty."""
    from sympy import GF
    from sympy.polys.matrices import DomainMatrix

    exe = exe or find_singular()
    if not exe:
        raise FileNotFoundError("Singular not found")
    kernels = kernels or unit_conditions()["kernels"]
    _, _, Gbar, Z, _ = _quadric()
    w = sp.Symbol("w")
    F = sp.expand(w ** 2 - Gbar.subs({S_: s, T_: t}))
    script = [f"LIB \"primdec.lib\"; ring r = {ell}, (w,Z0,Z1,Z2,Z3,Z4), dp; option(redSB);",
              f"poly F = {sp.sstr(F).replace('**', '^')};", "ideal irr = w,Z0,Z1,Z2,Z3,Z4;"]
    subsets = [()] + [I for k in range(1, 6) for I in itertools.combinations(range(5), k)]
    for n, I in enumerate(subsets):
        gens = ["F"] + [f"Z{i}" for i in I] + ["diff(F,w)"] + [f"diff(F,Z{j})" for j in range(5) if j not in I]
        script.append(f"ideal I{n} = {', '.join(gens)}; I{n} = std(radical(sat(I{n}, irr)));")
        vecs = [[sp.Rational(sp.sympify(x).subs({S_: s, T_: t})) for x in v] for v in _predicted(I, kernels)]
        if vecs:
            A = sp.Matrix([[0] + [int(x.p * pow(x.q, -1, ell)) % ell for x in v] for v in vecs])
            ns = DomainMatrix.from_Matrix(A).convert_to(GF(ell)).nullspace().to_Matrix().tolist()
            eqs = [" + ".join(f"({int(c) % ell})*{v}" for c, v in zip(row, ["w"] + [f"Z{i}" for i in range(5)]))
                   for row in ns]
            script.append(f"ideal P{n} = {', '.join(eqs)}; P{n} = std(P{n});")
        else:
            script.append(f"ideal P{n} = 1;")
        script.append(f"print(\"RESULT {n} \" + string((size(reduce(I{n}, P{n})) == 0) && "
                      f"(size(reduce(P{n}, I{n})) == 0)));")
    script.append("quit;")
    out = subprocess.run([exe, "-q"], input="\n".join(script), capture_output=True, text=True, env=_environment(exe))
    got = {int(ln.split()[1]): ln.split()[2] == "1" for ln in out.stdout.splitlines() if ln.startswith("RESULT ")}
    if len(got) != len(subsets):
        raise RuntimeError(out.stdout[-2000:] + out.stderr[-2000:])
    return [(I, got[n]) for n, I in enumerate(subsets)]


# ---- the inequality of Lemma E -----------------------------------------------------------------------------------

def weight_six_test(hist, M: int, q: int, h4: int, h3: int, prec: int = 256) -> list:
    """For each embedding zeta_M -> exp(2 pi i j/M), j prime to M: (j, |S| > h4 q^2 + h3 q^(5/2) certainly,
    |S| <= that certainly), with S = sum_e hist[e] zeta_M^e, in Arb ball arithmetic."""
    import flint

    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        qa = flint.arb(q)
        bound = h4 * qa ** 2 + h3 * qa * qa * qa.sqrt()
        out = []
        for j in range(1, M + 1):
            if math.gcd(j, M) != 1:
                continue
            acc = flint.acb(0)
            for e, c in enumerate(hist):
                if c:
                    acc += int(c) * flint.acb(flint.arb(2 * e * j) / M).exp_pi_i()
            a = abs(acc)
            out.append((j % M, bool(a > bound), bool(a <= bound)))
        return out
    finally:
        flint.ctx.prec = old
