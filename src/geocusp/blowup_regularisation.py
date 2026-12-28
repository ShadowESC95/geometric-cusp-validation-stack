"""The regularising cycle through the real oriented blow-up, in two examples (GATE_6_GLOBAL section 7,
Proposition RB; run 38).

Proposition RB builds reg C from the closure of C in the real oriented blow-up: its end b on the boundary is
d(beta) + zeta with zeta in the relative part A (non-resonance makes the relative twisted homology of the boundary
vanish), and C~ - beta is pushed into X along an inward field tangent to the closure of Z. These checks run that
recipe literally, with beta found from the cellular boundary with transport factors:

- ``rb1``: X = C minus {0, 1}, Omega = x^(a-1) (1-x)^(b-1) dx, C = (0, 1). The period of the pushed chain against
  Gamma(a)Gamma(b)/Gamma(a+b); at a = 1 the equation d(beta) = b has no solution (negative control).
- ``rb2a``: C = {x, y > 0, x + y < 1/2}, Zhat = {x + y = 1/2}. The relative twisted homology of the boundary skeleton
  (two cylinders and the corner torus, relative to the circles over the points of Zhat) vanishes; at a = 1 it does
  not (negative control).
- ``rb2b``: the relative period of the pushed chain against B(a,b) B_{1/2}(a+b,c), the analytic continuation.

Criteria (fixed before the runs): rb1 relative error < 1e-9; rb2a all dimensions 0 and the control detected; rb2b
relative error < 1e-7. Run 38 gave 6/6, 3/3 with the control detected, and 6/6 (errors 2e-10 to 8e-9).

Run ``PYTHONPATH=src python -m geocusp.blowup_regularisation [rb1|rb2a|rb2b|all]`` (rb2b takes about 40 minutes).
"""

import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 20
QUAD = dict(method='gauss-legendre')
TWO_PI = 2 * mp.pi


def lstsq(Amat, rhs):
    sol, *_ = np.linalg.lstsq(Amat, rhs, rcond=None)
    res = np.linalg.norm(Amat @ sol - rhs)
    return sol, res


# ---------------------------------------------------------------- RB-1
def rb1(a, b, eps, k=6, solve_only=False):
    ma, mb = complex(mp.exp(2j * mp.pi * a)), complex(mp.exp(2j * mp.pi * b))
    # cells: circle S0 (around x=0, angle th of x), circle S1 (around x=1, angle ph of x-1)
    # vertices: S0 v_i (i<k), S1 w_i (i<k); edges: S0 e_i, S1 f_i (from angle i to i+1)
    nV, nE = 2 * k, 2 * k
    D = np.zeros((nV, nE), complex)
    for circ, m in ((0, ma), (1, mb)):
        for i in range(k):
            col = circ * k + i
            D[circ * k + i, col] -= 1.0
            if i < k - 1:
                D[circ * k + i + 1, col] += 1.0
            else:  # end at angle 2pi = start vertex, coefficient multiplied by the monodromy
                D[circ * k + 0, col] += m
    # b = dCbar: Cbar runs from p0 = (S0, th=0) to p1 = (S1, ph=pi); coefficients 1 in the trivialisations
    bvec = np.zeros(nV, complex)
    bvec[0] -= 1.0
    bvec[k + k // 2] += 1.0
    beta, res = lstsq(D, bvec)
    if solve_only:
        return res / np.linalg.norm(bvec)
    # period of phi_eps(Cbar - beta)
    u = lambda x: x ** (a - 1) * (1 - x) ** (b - 1)
    per = mp.quad(u, [eps, mp.mpf(1) / 2, 1 - eps])
    for i in range(k):
        t0, t1 = TWO_PI * i / k, TWO_PI * (i + 1) / k
        # S0 arc pushed: x = eps e^{i t}, branch eps^(a-1) e^{i(a-1)t}, (1-x) principal
        f0 = lambda t: (eps ** (a - 1) * mp.exp(1j * (a - 1) * t)) * (1 - eps * mp.exp(1j * t)) ** (b - 1) \
            * 1j * eps * mp.exp(1j * t)
        # S1 arc pushed: x = 1 + eps e^{i t}; 1-x = eps e^{i(t-pi)}, branch eps^(b-1) e^{i(b-1)(t-pi)}
        f1 = lambda t: (1 + eps * mp.exp(1j * t)) ** (a - 1) * (eps ** (b - 1) * mp.exp(1j * (b - 1) * (t - mp.pi))) \
            * 1j * eps * mp.exp(1j * t)
        per -= complex(beta[i]) * mp.quad(f0, [t0, t1])
        per -= complex(beta[k + i]) * mp.quad(f1, [t0, t1])
    exact = mp.gamma(a) * mp.gamma(b) / mp.gamma(a + b)
    return per, exact, res


# ---------------------------------------------------------------- RB-2
def smoothstep(t):
    t = min(max(t, 0), 1)
    return 6 * t ** 5 - 15 * t ** 4 + 10 * t ** 3


def psi(r):  # 1 near 0, 0 for r >= 0.2
    return 1 - smoothstep((r - mp.mpf('0.1')) / mp.mpf('0.1'))


def chi(r):  # 0 for r <= 0.2, 1 for r >= 0.3
    return smoothstep((r - mp.mpf('0.2')) / mp.mpf('0.1'))


BREAKS = [mp.mpf('0.1'), mp.mpf('0.2'), mp.mpf('0.3')]


def push(rx, tx, ry, ty, eps):
    """The push-in map in blown-up coordinates; tangent to x+y = const where psi(rx)=0, chi(rx)=1 (and mirror)."""
    dx = eps * psi(rx) * mp.exp(1j * tx)
    dy = eps * psi(ry) * mp.exp(1j * ty)
    x = rx * mp.exp(1j * tx) + dx - chi(rx) * dy
    y = ry * mp.exp(1j * ty) + dy - chi(ry) * dx
    return x, y


class Complex2D:
    """Cellular complex Sigma = Cx u T u Cy with relative part A, local coefficients (monodromies ma, mb)."""

    def __init__(self, ma, mb, k=4, nseg=3):
        self.k, self.nseg, self.ma, self.mb = k, nseg, ma, mb
        self.cells = {0: [], 1: [], 2: []}
        self.index = {}
        K, S = k, nseg
        # vertices
        for i in range(K):
            for j in range(K):
                self.add(0, ('T', i, j))
        for s in range(1, S + 1):
            for j in range(K):
                self.add(0, ('Cx', s, j))   # (r_x = seg s, th_y = j); s = 0 is the torus vertex (0, j)
            for i in range(K):
                self.add(0, ('Cy', s, i))   # (r_y = seg s, th_x = i); s = 0 is the torus vertex (i, 0)
        # edges
        for i in range(K):
            for j in range(K):
                self.add(1, ('Th', i, j))   # th_x from i to i+1 at th_y = j
                self.add(1, ('Tv', i, j))   # th_y from j to j+1 at th_x = i
        for s in range(S):
            for j in range(K):
                self.add(1, ('Cxs', s, j))  # r_x from s to s+1 at th_y = j
            for i in range(K):
                self.add(1, ('Cys', s, i))  # r_y from s to s+1 at th_x = i
        for s in range(1, S + 1):
            for j in range(K):
                self.add(1, ('Cxc', s, j))  # th_y from j to j+1 at r_x = s
            for i in range(K):
                self.add(1, ('Cyc', s, i))  # th_x from i to i+1 at r_y = s
        # squares
        for i in range(K):
            for j in range(K):
                self.add(2, ('TQ', i, j))   # (th_x, th_y) in [i,i+1] x [j,j+1]
        for s in range(S):
            for j in range(K):
                self.add(2, ('CxQ', s, j))  # (r_x, th_y) in [s,s+1] x [j,j+1]
            for i in range(K):
                self.add(2, ('CyQ', s, i))  # (r_y, th_x) in [s,s+1] x [i,i+1]

    def add(self, d, c):
        self.index[c] = len(self.cells[d])
        self.cells[d].append(c)

    # canonical names with the wrap factor
    def vert(self, kind, a, b):
        K, S = self.k, self.nseg
        f = 1.0
        if kind == 'T':
            i, j = a, b
            if i == K:
                i, f = 0, f * self.ma
            if j == K:
                j, f = 0, f * self.mb
            return ('T', i, j), f
        if kind == 'Cx':
            s, j = a, b
            if j == K:
                j, f = 0, f * self.mb
            return (('T', 0, j) if s == 0 else ('Cx', s, j)), f
        if kind == 'Cy':
            s, i = a, b
            if i == K:
                i, f = 0, f * self.ma
            return (('T', i, 0) if s == 0 else ('Cy', s, i)), f

    def edge(self, kind, a, b):
        K = self.k
        f = 1.0
        if kind in ('Th', 'Tv'):
            i, j = a, b
            if i == K:
                i, f = 0, f * self.ma
            if j == K:
                j, f = 0, f * self.mb
            return (kind, i, j), f
        if kind == 'Cxs':
            s, j = a, b
            if j == K:
                j, f = 0, f * self.mb
            return ('Cxs', s, j), f
        if kind == 'Cys':
            s, i = a, b
            if i == K:
                i, f = 0, f * self.ma
            return ('Cys', s, i), f
        if kind == 'Cxc':
            s, j = a, b
            return (('Tv', 0, j) if s == 0 else ('Cxc', s, j)), f
        if kind == 'Cyc':
            s, i = a, b
            return (('Th', i, 0) if s == 0 else ('Cyc', s, i)), f

    def boundary(self, d):
        M = np.zeros((len(self.cells[d - 1]), len(self.cells[d])), complex)
        for col, c in enumerate(self.cells[d]):
            terms = []
            kind = c[0]
            if d == 1:
                if kind == 'Th':
                    _, i, j = c
                    terms = [(self.vert('T', i + 1, j), 1), (self.vert('T', i, j), -1)]
                elif kind == 'Tv':
                    _, i, j = c
                    terms = [(self.vert('T', i, j + 1), 1), (self.vert('T', i, j), -1)]
                elif kind == 'Cxs':
                    _, s, j = c
                    terms = [(self.vert('Cx', s + 1, j), 1), (self.vert('Cx', s, j), -1)]
                elif kind == 'Cys':
                    _, s, i = c
                    terms = [(self.vert('Cy', s + 1, i), 1), (self.vert('Cy', s, i), -1)]
                elif kind == 'Cxc':
                    _, s, j = c
                    terms = [(self.vert('Cx', s, j + 1), 1), (self.vert('Cx', s, j), -1)]
                elif kind == 'Cyc':
                    _, s, i = c
                    terms = [(self.vert('Cy', s, i + 1), 1), (self.vert('Cy', s, i), -1)]
            else:  # square (u,v): bottom + right - top - left
                if kind == 'TQ':
                    _, i, j = c
                    terms = [(self.edge('Th', i, j), 1), (self.edge('Tv', i + 1, j), 1),
                             (self.edge('Th', i, j + 1), -1), (self.edge('Tv', i, j), -1)]
                elif kind == 'CxQ':  # (r_x, th_y)
                    _, s, j = c
                    terms = [(self.edge('Cxs', s, j), 1), (self.edge('Cxc', s + 1, j), 1),
                             (self.edge('Cxs', s, j + 1), -1), (self.edge('Cxc', s, j), -1)]
                elif kind == 'CyQ':  # (r_y, th_x)
                    _, s, i = c
                    terms = [(self.edge('Cys', s, i), 1), (self.edge('Cyc', s + 1, i), 1),
                             (self.edge('Cys', s, i + 1), -1), (self.edge('Cyc', s, i), -1)]
            for (name, f), sgn in terms:
                M[self.index[name], col] += sgn * f
        return M

    def in_A(self, c):
        S = self.nseg
        if c[0] in ('Cx', 'Cxc') and c[1] == S:
            return True
        if c[0] in ('Cy', 'Cyc') and c[1] == S:
            return True
        return False

    def relative(self):
        keep = {d: [n for n, c in enumerate(self.cells[d]) if not self.in_A(c)] for d in (0, 1, 2)}
        B1 = self.boundary(1)[np.ix_(keep[0], keep[1])]
        B2 = self.boundary(2)[np.ix_(keep[1], keep[2])]
        return keep, B1, B2


def rank(M, tol=1e-9):
    if M.size == 0:
        return 0, None
    s = np.linalg.svd(M, compute_uv=False)
    r = int((s > tol * max(1.0, s[0])).sum())
    gap = s[r - 1] if r > 0 else None
    return r, (gap, s[r] if r < len(s) else 0.0)


def rb2a(a, b):
    cx = Complex2D(complex(mp.exp(2j * mp.pi * a)), complex(mp.exp(2j * mp.pi * b)))
    keep, B1, B2 = cx.relative()
    n0, n1, n2 = len(keep[0]), len(keep[1]), len(keep[2])
    r1, g1 = rank(B1)
    r2, g2 = rank(B2)
    h0, h1, h2 = n0 - r1, n1 - r1 - r2, n2 - r2
    return (h0, h1, h2), (g1, g2), (n0, n1, n2)


def rb2b(a, b, c, eps):
    ma, mb = complex(mp.exp(2j * mp.pi * a)), complex(mp.exp(2j * mp.pi * b))
    cx = Complex2D(ma, mb)
    keep, B1, B2 = cx.relative()
    K, S = cx.k, cx.nseg
    # b = x-axis segment (Cxs at th_y = 0) minus y-axis segment (Cys at th_x = 0), coefficients 1
    bfull = np.zeros(len(cx.cells[1]), complex)
    for s in range(S):
        bfull[cx.index[('Cxs', s, 0)]] += 1.0
        bfull[cx.index[('Cys', s, 0)]] -= 1.0
    brel = bfull[keep[1]]
    beta, res = lstsq(B2, brel)
    seg = [mp.mpf(s) / (2 * S) for s in range(S + 1)]
    ang = [TWO_PI * j / K for j in range(K + 1)]

    def g(x, y, bx, by):  # integrand with given branches of x^(a-1) and y^(b-1)
        return bx * by * (1 - x - y) ** (c - 1)

    def pts(lo, hi):
        return [lo] + [t for t in BREAKS if lo < t < hi] + [hi]

    def cell_integral(cell):
        kind = cell[0]
        h = mp.mpf('1e-7')

        def jac_and_val(u, v, fmap, branches):
            x, y = fmap(u, v)
            xu, yu = [(p - q) / (2 * h) for p, q in zip(fmap(u + h, v), fmap(u - h, v))]
            xv, yv = [(p - q) / (2 * h) for p, q in zip(fmap(u, v + h), fmap(u, v - h))]
            bx, by = branches(u, v, x, y)
            return g(x, y, bx, by) * (xu * yv - xv * yu)

        if kind == 'TQ':
            _, i, j = cell
            fmap = lambda u, v: push(0, u, 0, v, eps)
            br = lambda u, v, x, y: (eps ** (a - 1) * mp.exp(1j * (a - 1) * u), eps ** (b - 1) * mp.exp(1j * (b - 1) * v))
            return mp.quad(lambda u, v: jac_and_val(u, v, fmap, br), [ang[i], ang[i + 1]], [ang[j], ang[j + 1]], **QUAD)
        if kind == 'CxQ':  # (r_x, th_y), th_x = 0, r_y = 0
            _, s, j = cell
            fmap = lambda u, v: push(u, 0, 0, v, eps)
            br = lambda u, v, x, y: (x ** (a - 1), eps ** (b - 1) * mp.exp(1j * (b - 1) * v))
            return mp.quad(lambda u, v: jac_and_val(u, v, fmap, br), pts(seg[s], seg[s + 1]), [ang[j], ang[j + 1]], **QUAD)
        if kind == 'CyQ':  # (r_y, th_x), r_x = 0, th_y = 0
            _, s, i = cell
            fmap = lambda u, v: push(0, v, u, 0, eps)
            br = lambda u, v, x, y: (eps ** (a - 1) * mp.exp(1j * (a - 1) * v), y ** (b - 1))
            return mp.quad(lambda u, v: jac_and_val(u, v, fmap, br), pts(seg[s], seg[s + 1]), [ang[i], ang[i + 1]], **QUAD)
        raise ValueError(cell)

    # pushed triangle: parameters (x0, y0) real, x0 + y0 <= 1/2, orientation dx0 dy0
    def tri_integrand(x0, y0):
        h = mp.mpf('1e-7')
        f = lambda u, v: push(u, 0, v, 0, eps)
        x, y = f(x0, y0)
        xu, yu = [(p - q) / (2 * h) for p, q in zip(f(x0 + h, y0), f(x0 - h, y0))]
        xv, yv = [(p - q) / (2 * h) for p, q in zip(f(x0, y0 + h), f(x0, y0 - h))]
        return g(x, y, x ** (a - 1), y ** (b - 1)) * (xu * yv - xv * yu)

    half = mp.mpf(1) / 2
    per = mp.quad(lambda x0: mp.quad(lambda y0: tri_integrand(x0, y0), pts(0, half - x0), **QUAD), pts(0, half), **QUAD)
    cells2 = [cx.cells[2][n] for n in keep[2]]
    for coef, cell in zip(beta, cells2):
        if abs(coef) > 1e-14:
            per -= complex(coef) * cell_integral(cell)
    exact = mp.beta(a, b) * (half ** (a + b) / (a + b)) * mp.hyp2f1(a + b, 1 - c, a + b + 1, half)
    return per, exact, res


def _main(argv):
    which = argv[1] if len(argv) > 1 else 'all'
    ok_all = True
    if which in ('all', 'rb1'):
        print('== RB-1 (1D Beta, recipe from the cellular solve)')
        for (a, b) in [(-0.3, -0.6), (-1.7, 0.4), (0.25, -2.35)]:
            for eps in (0.1, 0.05):
                per, ex, res = rb1(mp.mpf(a), mp.mpf(b), mp.mpf(eps))
                rel = abs(per - ex) / abs(ex)
                ok = rel < 1e-9
                ok_all &= ok
                print(f'  a={a:6} b={b:6} eps={eps:5}: period {mp.nstr(per, 15)}  exact {mp.nstr(ex, 15)}  '
                      f'rel {mp.nstr(rel, 3)}  residual {res:.1e}  {"PASS" if ok else "FAIL"}')
        r = rb1(mp.mpf(1), mp.mpf(-0.6), mp.mpf(0.1), solve_only=True)
        ok = r > 1e-3
        ok_all &= ok
        print(f'  negative control a=1: relative residual {r:.3e} (must exceed 1e-3)  {"PASS" if ok else "FAIL"}')
    if which in ('all', 'rb2a'):
        print('== RB-2a (relative homology ranks)')
        for (a, b) in [(-0.3, -0.6), (-1.4, 0.35), (0.4, -1.65)]:
            h, gaps, n = rb2a(mp.mpf(a), mp.mpf(b))
            ok = h == (0, 0, 0)
            ok_all &= ok
            print(f'  a={a} b={b}: cells {n}, H = {h}, (smallest kept sv, next sv) {gaps}  {"PASS" if ok else "FAIL"}')
        h, gaps, n = rb2a(mp.mpf(1), mp.mpf(-0.6))
        ok = sum(h) > 0
        ok_all &= ok
        print(f'  negative control a=1: H = {h}  {"PASS (detected)" if ok else "FAIL (not detected)"}')
    if which in ('all', 'rb2b'):
        print('== RB-2b (relative period)')
        for (a, b, c) in [(-0.3, -0.6, 0.7), (-1.4, 0.35, -0.2), (0.4, -1.65, 1.3)]:
            for eps in (0.08, 0.04):
                per, ex, res = rb2b(mp.mpf(a), mp.mpf(b), mp.mpf(c), mp.mpf(eps))
                rel = abs(per - ex) / abs(ex)
                ok = rel < 1e-7
                ok_all &= ok
                print(f'  (a,b,c)=({a},{b},{c}) eps={eps}: period {mp.nstr(per, 12)}  exact {mp.nstr(ex, 12)}  '
                      f'rel {mp.nstr(rel, 3)}  residual {res:.1e}  {"PASS" if ok else "FAIL"}', flush=True)
    print('ALL PASS' if ok_all else 'SOME FAILED')
    return 0 if ok_all else 1


if __name__ == '__main__':
    sys.exit(_main(sys.argv))
