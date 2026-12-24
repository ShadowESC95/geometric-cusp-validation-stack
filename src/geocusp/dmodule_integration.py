"""Twisted de Rham cohomology of the Baikov complement by D-module integration (GATE_6_PROOF, part 16).

U_B = {G * z1 z2 z3 z4 != 0} in C^4, u = G^(eta-1/2) prod z_i^b_i, b = -(1+p, 1-p, 1+p, 1-p), nabla = d + dlog u.
dim H^4(U_B, nabla) is computed by Oaku-Takayama integration, in four steps:

1. ``annihilator``: ten first-order operators annihilating u (holonomic off G = 0).
2. Singular, ``localise_script``: ``Dlocalization`` at G, then at z1 z2 z3 z4 (dmodloc.lib); the result is an
   ideal J with D/J isomorphic to the module O_U u (the localisation of D/(ops) at G z1 z2 z3 z4).
3. Singular, ``gb_script``: the calls of ``integralModule``'s default path (dmodapp.lib): the Fourier transform,
   a Groebner basis G of it for the weight (-w, w), w = (1, ..., 1), the weighted degrees m_i and the largest
   integer root l0 of the b-function.
4. Here, the final step of ``integralModule`` as linear algebra. After the Fourier transform the D_i play the
   role of the variables and the x_i of the derivations, so the module is restricted to x = 0, and its
   elements are polynomials in the D_i. For every G_i and every monomial D^a with
   |a| <= l0 - m_i, the relation (D^a G_i)|_{x=0}; since D^a x^b D^c at x = 0 is [a >= b] prod a_k!/(a_k-b_k)!
   D^(a-b+c), it is built directly from the terms of G_i. dim = C(l0+n, n) - rank over Q.
   - ``rank_mod_p``: the rank modulo a prime prime to every denominator is at most the rank over Q, so
     dim_p >= dim (an upper bound on dim, for every good prime).
   - ``lift_kernel`` and ``verify_kernel``: the kernel modulo three primes, lifted to Q by the Chinese remainder
     theorem and rational reconstruction, and checked exactly against every relation. If every product is 0,
     dim >= the number of vectors (a lower bound from the computation itself).

Singular's own final step (products in the Weyl algebra, then a module Groebner basis over Q) builds the same
vectors; at eta = 0 there are 421 353 of them in 2 380 coordinates, and it did not finish in days. Steps 1 to 3
need Singular (``singular_checks.find_singular``); step 4 needs python-flint.
"""
from __future__ import annotations

import hashlib
import itertools
import math
import re
import subprocess
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

PRIMES = (2**61 - 1, 4611686018427387847, 4611686018427387817)  # 2^61 - 1 and the two largest primes below 2^62
VARS4 = ("x1", "x2", "x3", "x4"), ("D1", "D2", "D3", "D4")


# ---------------------------------------------------------------- step 1: the operators

def annihilator(s, t, p, eta):
    """(g, ops): g = 16 G(z; s, t) and ten operators annihilating u, as Singular strings in x1..x4, D1..D4.

    A_i = z_i G D_i - (a z_i G_i + b_i G),  P_ij = z_i z_j (G_j D_i - G_i D_j) - (b_i z_j G_j - b_j z_i G_i),
    with a = eta - 1/2, G_i = dG/dz_i; each is scaled to integer coefficients."""
    import sympy as sp
    from .twisted_basis import baikov_gram

    S, T = sp.symbols("s t")
    G0, z = baikov_gram(S, T)
    x = sp.symbols("x1:5")
    G = sp.expand(16 * G0.subs({S: sp.nsimplify(s), T: sp.nsimplify(t)}).subs({z[i]: x[i] for i in range(4)}))
    a = sp.nsimplify(eta) - sp.Rational(1, 2)
    P = sp.nsimplify(p)
    b = [-(1 + P), -(1 - P), -(1 + P), -(1 - P)]
    D = sp.symbols("D1:5")
    Gd = [sp.diff(G, xi) for xi in x]

    def clear(pairs, const):
        polys = [c for c, _ in pairs] + [const]
        den = sp.ilcm(*([sp.fraction(co)[1] for q in polys for co in sp.Poly(q, *x).coeffs()] or [1]))
        terms = [f"({sp.sstr(sp.expand(den * c))})*{d}" for c, d in pairs if sp.expand(c) != 0]
        return (" + ".join(terms) + f" - ({sp.sstr(sp.expand(den * const))})").replace("**", "^")

    ops = [clear([(x[i] * G, D[i])], a * x[i] * Gd[i] + b[i] * G) for i in range(4)]
    for i in range(4):
        for j in range(i + 1, 4):
            ops.append(clear([(x[i] * x[j] * Gd[j], D[i]), (-x[i] * x[j] * Gd[i], D[j])],
                             b[i] * x[j] * Gd[j] - b[j] * x[i] * Gd[i]))
    return sp.sstr(G).replace("**", "^"), ops


# ---------------------------------------------------------------- steps 2 and 3: Singular scripts

def localise_script(g: str, ops: list, out_ideal: str, log: str) -> str:
    """Singular script: Dlocalization of <ops> at g, then at x1x2x3x4; writes the ideal to out_ideal."""
    return f"""LIB "dmodapp.lib"; LIB "dmodloc.lib";
ring r = 0,(x1,x2,x3,x4,D1,D2,D3,D4),dp; def W = Weyl(); setring W;
poly g = {g};
poly m = x1*x2*x3*x4;
ideal J1 = {", ".join(ops)};
int t0 = timer;
write(":a {log}", "start");
ideal Jg = Dlocalization(J1, g);
write(":a {log}", "localised at G, seconds " + string(timer - t0) + ", generators " + string(size(Jg)));
ideal Jl = Dlocalization(Jg, m);
write(":a {log}", "localised at z1z2z3z4, seconds " + string(timer - t0) + ", generators " + string(size(Jl)));
write(":w {out_ideal}", Jl);
write(":a {log}", "saved localised ideal, seconds " + string(timer - t0));
quit;
"""


def gb_script(ideal_file: str, ring_vars: str, out: str) -> str:
    """Singular script: integralModule's default path up to its final step; writes out.G, out.m, out.l0, out.log."""
    return f"""LIB "dmodapp.lib";
ring r = 0,({ring_vars}),dp; def W = Weyl(); setring W;
string s = read("{ideal_file}");
execute("ideal I = " + s + ";");
int n = nvars(basering) div 2;
int i;
intvec w = 1:n;
intvec v = 1..n;
intvec ww = -w,w;
int t0 = rtimer;
write(":a {out}.log", "start, generators " + string(size(I)));
ideal FI = fourier(I, v);
ideal G = GBWeight(FI, -w, w, 0);
write(":a {out}.log", "GB done, elements " + string(size(G)) + " ncols " + string(ncols(G)) + ", seconds " + string(rtimer - t0));
for (i=1; i<=ncols(G); i++) {{ write(":a {out}.G", string(G[i])); }}
intvec m;
for (i=ncols(G); i>0; i--) {{ m[i] = deg(G[i], ww); }}
write(":w {out}.m", string(m));
ideal inG = inForm(G, ww);
inG = slimgb(inG);
poly sp = 0;
for (i=1; i<=n; i++) {{ sp = sp + w[i]*var(i)*var(i+n); }}
vector vv = pIntersect(sp, inG);
list L = bFactor(vec2poly(vv));
write(":a {out}.log", "b-function roots " + string(L[1]) + " multiplicities " + string(L[2]));
L = intRoots(L);
int l0 = -1;
if (L[2] <> 0:size(L[2])) {{ for (i=1; i<=ncols(L[1]); i++) {{ if (int(L[1][i]) > l0) {{ l0 = int(L[1][i]); }} }} }}
write(":w {out}.l0", string(l0));
write(":a {out}.log", "l0 " + string(l0) + ", seconds " + string(rtimer - t0));
quit;
"""


def run_singular(script: str, path: Path, exe: str | None = None) -> None:
    """Write script to path and run it with Singular (no time limit: these runs take hours)."""
    from .singular_checks import _environment, find_singular

    exe = exe or find_singular()
    if not exe:
        raise FileNotFoundError("Singular not found: put it on the PATH or set GEOCUSP_SINGULAR")
    path = Path(path)
    path.write_text(script)
    subprocess.run([exe, "-q", str(path)], check=True, env=_environment(exe))


# ---------------------------------------------------------------- step 4: the final step as linear algebra

def parse_poly(text: str, xs, ds) -> list:
    """Terms (c, b, g) of a Singular polynomial string c * x^b * D^g, with c a Fraction."""
    n = len(xs)
    pos = {v: i for i, v in enumerate(list(xs) + list(ds))}
    s = text.strip().replace(" ", "")
    if s == "0":
        return []
    if s[0] not in "+-":
        s = "+" + s
    terms = []
    for sign, body in re.findall(r"([+-])([^+-]+)", s):
        coef, e = Fraction(1), [0] * (2 * n)
        for f in body.split("*"):
            if re.fullmatch(r"\d+(/\d+)?", f):
                coef *= Fraction(f)
            else:
                name, _, ex = f.partition("^")
                if name not in pos:
                    raise ValueError(f"unknown factor {f!r}")
                e[pos[name]] += int(ex) if ex else 1
        terms.append((-coef if sign == "-" else coef, tuple(e[:n]), tuple(e[n:])))
    return terms


@dataclass
class GB:
    """A Groebner basis of the Fourier-transformed ideal for the weight (-w, w), with Singular's m_i and l0."""
    terms: list   # per element: list of (Fraction c, x-exponent b, D-exponent g)
    m: list       # weighted degrees, as Singular printed them
    l0: int
    n: int

    @classmethod
    def from_strings(cls, polys, m, l0, xs, ds):
        terms = [parse_poly(q, xs, ds) for q in polys]
        if any(not t for t in terms):
            raise ValueError("a Groebner basis element is 0 (Singular's size(G) and ncols(G) would differ)")
        gb = cls(terms, list(m), int(l0), len(xs))
        own = [max(-sum(b) + sum(g) for _, b, g in t) for t in terms]
        if own != gb.m:
            raise ValueError(f"weighted degrees differ from Singular's: {own} vs {gb.m}")
        return gb

    @classmethod
    def load(cls, prefix, xs=VARS4[0], ds=VARS4[1]):
        prefix = str(prefix)
        polys = [line for line in Path(prefix + ".G").read_text().splitlines() if line.strip()]
        m = [int(v) for v in Path(prefix + ".m").read_text().split(",")]
        return cls.from_strings(polys, m, int(Path(prefix + ".l0").read_text()), xs, ds)

    def fingerprint(self) -> str:
        """A hash of the basis, its weighted degrees and l0, saved with every rank so a later lift can check it."""
        return hashlib.sha256(repr((self.terms, self.m, self.l0, self.n)).encode()).hexdigest()

    def columns(self):
        """The monomials D^c, |c| <= l0, in the order of the matrix columns."""
        n, l0 = self.n, self.l0
        return [c for d in range(l0 + 1) for c in itertools.product(range(d + 1), repeat=n) if sum(c) == d]

    def relation_count(self):
        return sum(math.comb(self.l0 - mi + self.n, self.n) for mi in self.m if self.l0 - mi >= 0)

    def relations(self, reduce):
        """Yield every relation (D^a G_i)|_{x=0} as {column index: value}; reduce maps a coefficient into the field."""
        n, l0 = self.n, self.l0
        cidx = {c: j for j, c in enumerate(self.columns())}
        amax = max(l0 - mi for mi in self.m)
        ff = [[1] * (amax + 1) for _ in range(amax + 1)]          # ff[a][b] = a!/(a-b)!
        for a in range(amax + 1):
            for b in range(1, a + 1):
                ff[a][b] = ff[a][b - 1] * (a - b + 1)
        for gi, mi in zip(self.terms, self.m):
            if l0 - mi < 0:
                continue
            groups = {}
            for c, b, g in gi:
                groups.setdefault(b, []).append((reduce(c), g))
            for a in (a for a in itertools.product(range(l0 - mi + 1), repeat=n) if sum(a) <= l0 - mi):
                row = {}
                for b, lst in groups.items():
                    if all(ak >= bk for ak, bk in zip(a, b)):
                        k = 1
                        for ak, bk in zip(a, b):
                            k *= ff[ak][bk]
                        sh = tuple(ak - bk for ak, bk in zip(a, b))
                        for c, g in lst:
                            j = cidx.get(tuple(s + gk for s, gk in zip(sh, g)))
                            if j is None:
                                raise ValueError("a relation has a monomial of degree > l0")
                            row[j] = row.get(j, 0) + c * k
                yield row


@dataclass
class ModP:
    p: int
    rank: int
    pivots: list
    free: list
    rfree: list   # rref entries in the free columns, one row per pivot
    N: int = 0              # number of columns
    fingerprint: str = ""   # GB.fingerprint() of the basis the rank belongs to

    @property
    def dim(self):
        return len(self.free)


def rank_mod_p(gb: GB, p: int, batch: int = 1500, lower: int | None = None, progress=None) -> ModP | None:
    """Rank of the relation matrix modulo p (None if p divides a denominator); rref carried in batches."""
    import flint

    if any(c.denominator % p == 0 for gi in gb.terms for c, _, _ in gi):
        return None
    N = len(gb.columns())
    red = lambda c: (c.numerator % p) * pow(c.denominator, -1, p) % p
    basis, pend, done = [], [], 0

    def flush():
        nonlocal basis, pend
        rows = basis + [[r.get(j, 0) % p for j in range(N)] for r in pend]
        R, rk = flint.nmod_mat(rows, p).rref()
        basis = [[int(R[i, j]) for j in range(N)] for i in range(rk)]
        pend = []
        if lower is not None and len(basis) > N - lower:      # checked after every flush, the last one included
            raise ArithmeticError(f"rank {len(basis)} exceeds {N - lower}: contradicts the lower bound {lower}")

    for row in gb.relations(red):
        done += 1
        if any(v % p for v in row.values()):
            pend.append(row)
        if len(pend) >= batch:
            flush()
            if progress:
                progress(done, len(basis))
    if pend:
        flush()
    piv = [next(j for j in range(N) if r[j]) for r in basis]
    pset = set(piv)
    free = [j for j in range(N) if j not in pset]
    return ModP(p, len(basis), piv, free, [[r[j] for j in free] for r in basis], N, gb.fingerprint())


def _ratrecon(a: int, P: int):
    bound = math.isqrt(P // 2)
    r0, r1, s0, s1 = P, a, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound or math.gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1)


def lift_kernel(results: list):
    """Kernel vectors over Q {column: Fraction} from rank_mod_p results at several primes, or None.

    v_f[f] = 1 and v_f[pivot_i] = -R[i][f], for each free column f; the pivots must agree across the primes."""
    if not results:
        return None
    piv, free = results[0].pivots, results[0].free
    if any(r.pivots != piv or r.free != free or (r.N, r.fingerprint) != (results[0].N, results[0].fingerprint)
           for r in results):
        return None
    P = math.prod(r.p for r in results)
    vecs = []
    for t, f in enumerate(free):
        v = {f: Fraction(1)}
        for i, j in enumerate(piv):
            res = [r.rfree[i][t] for r in results]
            a = sum(x * (P // r.p) * pow(P // r.p, -1, r.p) for x, r in zip(res, results)) % P
            if a:
                q = _ratrecon(a, P)
                if q is None:
                    return None
                v[j] = -q
        vecs.append(v)
    return vecs


def verify_kernel(gb: GB, vecs: list, block: int = 1000) -> int:
    """Exact check over Z: the number of nonzero products (relation row) x (kernel vector); 0 means all vanish."""
    import flint

    N = len(gb.columns())
    if any(not 0 <= j < N for v in vecs for j in v):
        raise ValueError("a kernel vector has an index outside the columns of this basis")
    cols = []
    for v in vecs:
        L = math.lcm(*[q.denominator for q in v.values()])
        cols.append({j: int(q * L) for j, q in v.items()})
    V = flint.fmpz_mat(N, len(vecs), [c.get(j, 0) for j in range(N) for c in cols])
    lcms = [math.lcm(*[c.denominator for c, _, _ in gi]) for gi in gb.terms]
    scaled = GB([[(c * L, b, g) for c, b, g in gi] for gi, L in zip(gb.terms, lcms)],
                gb.m, gb.l0, gb.n)       # each row rescaled by a nonzero integer: the zero test is unchanged
    bad, rows = 0, []

    def check(rows):
        M = flint.fmpz_mat(len(rows), N, [r.get(j, 0) for r in rows for j in range(N)])
        Pm = M * V
        return sum(1 for i in range(Pm.nrows()) for k in range(Pm.ncols()) if Pm[i, k] != 0)

    for row in scaled.relations(int):
        rows.append(row)
        if len(rows) >= block:
            bad += check(rows)
            rows = []
    if rows:
        bad += check(rows)
    return bad


def dimension(gb: GB, primes=PRIMES, lower: int | None = None) -> dict:
    """dim_p at each prime, and the exact verification of the lifted kernel."""
    res = [r for r in (rank_mod_p(gb, p, lower=lower) for p in primes) if r is not None]
    dims = [r.dim for r in res]
    out = {"columns": len(gb.columns()), "relations": gb.relation_count(), "dim_p": dims}
    vecs = lift_kernel(res) if len(set(dims)) == 1 else None
    out["kernel_lifted"] = vecs is not None
    if vecs is not None:
        out["nonzero_products"] = verify_kernel(gb, vecs)
        out["dim"] = dims[0] if out["nonzero_products"] == 0 else None
    else:
        out["dim"] = None
    return out


def _save(prefix, r: ModP):
    import json
    Path(f"{prefix}.modp.{r.p}.json").write_text(json.dumps(
        {"p": r.p, "rank": r.rank, "pivots": r.pivots, "free": r.free, "rfree": r.rfree, "N": r.N,
         "fingerprint": r.fingerprint}))


def _load(prefix, p, gb: GB) -> ModP:
    """A saved rank, refused unless it belongs to this basis (same columns and fingerprint)."""
    import json
    d = json.loads(Path(f"{prefix}.modp.{p}.json").read_text())
    if d.get("N") != len(gb.columns()) or d.get("fingerprint") != gb.fingerprint():
        raise ValueError(f"{prefix}.modp.{p}.json belongs to another basis: rerun 'dim' for this prime")
    return ModP(d["p"], d["rank"], d["pivots"], d["free"], d["rfree"], d["N"], d["fingerprint"])


def run_gb(ideal: str, out: str, ring_vars: str = ",".join(VARS4[0] + VARS4[1]), exe: str | None = None) -> None:
    """gb_script on a localised ideal, after removing the outputs of an earlier run (the script appends)."""
    out = str(Path(out).resolve())
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    for ext in (".G", ".m", ".l0", ".log"):
        Path(out + ext).unlink(missing_ok=True)
    run_singular(gb_script(str(Path(ideal).resolve()), ring_vars, out), Path(out + ".gb.sing"), exe)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("operators", help="write the localisation script for (s, t, p, eta)")
    a.add_argument("s"); a.add_argument("t"); a.add_argument("p"); a.add_argument("eta")
    a.add_argument("out", help="prefix: writes <out>.loc.sing; running it writes <out>.Jl.txt and <out>.loc.log")
    b = sub.add_parser("gb", help="write and run the Groebner basis script on a localised ideal")
    b.add_argument("ideal"); b.add_argument("out", help="prefix for <out>.G, .m, .l0, .log")
    c = sub.add_parser("dim", help="the final step: dim_p at the primes (each saved), then the exact kernel check")
    c.add_argument("prefix"); c.add_argument("--lower", type=int)
    c.add_argument("--prime", type=int, action="append",
                   help="only these primes (saved to <prefix>.modp.<p>.json; then run 'lift')")
    d = sub.add_parser("lift", help="the exact kernel check from the three saved results")
    d.add_argument("prefix")
    args = ap.parse_args(argv)
    if args.cmd == "operators":
        g, ops = annihilator(args.s, args.t, args.p, args.eta)
        out = Path(args.out).resolve()
        out.parent.mkdir(parents=True, exist_ok=True)
        Path(f"{out}.loc.sing").write_text(localise_script(g, ops, f"{out}.Jl.txt", f"{out}.loc.log"))
        print(f"wrote {out}.loc.sing; run it with Singular -q (hours)")
        return
    if args.cmd == "gb":
        run_gb(args.ideal, args.out)
        print(Path(f"{Path(args.out).resolve()}.log").read_text())
        return
    gb = GB.load(args.prefix)
    print(f"{len(gb.terms)} GB elements, l0 = {gb.l0}, columns {len(gb.columns())}, "
          f"relations {gb.relation_count()}", flush=True)
    if args.cmd == "dim":
        res = []
        for p in args.prime or PRIMES:
            r = rank_mod_p(gb, p, lower=args.lower,
                           progress=lambda done, rk: print(f"  p={p}: {done} relations, rank {rk}", flush=True))
            if r is None:
                print(f"p = {p} divides a denominator: skipped")
                continue
            _save(args.prefix, r)
            print(f"p = {p}: rank {r.rank}, dim_p {r.dim}", flush=True)
            res.append(r)
        if args.prime:
            return
    else:
        res = [_load(args.prefix, p, gb) for p in PRIMES]
    if not res:
        print("every prime divides a denominator: no result")
        return
    vecs = lift_kernel(res)
    if vecs is None:
        print(f"dim_p {[r.dim for r in res]}; the kernel did not lift (pivots differ or heights too large)")
        return
    bad = verify_kernel(gb, vecs)
    print(f"dim_p {[r.dim for r in res]}, nonzero_products {bad}, dim {res[0].dim if bad == 0 else None}")


if __name__ == "__main__":
    main()
