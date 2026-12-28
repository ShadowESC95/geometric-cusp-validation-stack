"""A continuous end field for a timelike diagonal (GATE_6_GLOBAL section 7, Lemmas H6′ and C′; run 39).

Region '+-' of `feynman_contour.Contour`, the frame of x_2, lines along p_1. The end field of Lemma H6 is
W = nu(b) y + h p_1, with the rotation nu(b) = nu0 min(1, (d_c/delta_c)^2) switched off at the chords of the closing
edges (3,4) and (4,1), and h = c(x) h_env(0), c the cusp cutoff. On the p_1-line through x the zeros of the end
invariants are at the offsets s_i = -(X_i + nu^2 rho)/a_i, with the sign sigma_i = -sign a_i that h must have there
and the rotation's margin m_i = -2 nu y.(x - x_i)/|a_i|.

* `continuous_envelope` is Lemma H6′'s field: the slope L0 from the opposite pairs, the strictness
  tau_i = min(h0, min_p S_p / 2) from the pair slacks S_p = m_z + m_u + L0 |s_z - s_u|, and
  h_env = max(Env_low, min(0, Env_up)), the clamp of 0 between the two McShane envelopes. It is continuous across
  the hyperplanes a_i = 0 and has no cap.
* `present_envelope` is the envelope of `contour_homology.timelike_margin_survey` (clipped at h0 + max|m|), kept as
  the negative control: it jumps at a_3 = 0, and its (M_T) fails next to all three hyperplanes.
* `TimelikeSquare.separation` gives the exact identities of Lemma C′,
  D (beta - beta4)(1 - beta)(s4 - s3) = (1 - beta4)(|y - yc|^2 - nu^2 |y|^2), and the two at the chord (4,1).

Run 39 (criteria fixed before it; scratch records): P1, Lemma H6's hypotheses at 51 745 points of nine families,
largest (M_T) ratio 1.1e-8; P1b (post hoc), 11 896 generic points next to the three hyperplanes, largest ratio
4.9e-10, where the present envelope fails at 2 150 points (ratios up to 2 255); P2, no jump at the hyperplanes,
while the present envelope jumps at a_3 = 0 on 300 of 300 points; P3, no wrong sign along the homotopy at 5 886
converged points (its convergence rule failed next to the hyperplanes and far out, for both envelopes).

Usage: PYTHONPATH=src python -m geocusp.timelike_end_field
"""
import sys

import numpy as np

from . import feynman_contour as fc
from .contour_homology import DELTA1
from .lorentzian_edges import _transverse_basis


def continuous_envelope(zs, h0: float = 1e-6, width: float = 0.05):
    """Lemma H6′. zs: dicts with s (offset of the zero along p1), sigma (+1 where h must be positive), m (the
    rotation's margin). Sets z['tau'] and returns (L0, h_env), h_env a function of the offset s."""
    pairs = [(z, u) for z in zs for u in zs if z["sigma"] > 0 > u["sigma"]]
    L0 = 2 * h0 / width
    for z, u in pairs:
        need = -(z["m"] + u["m"])
        if need > 0:
            L0 = max(L0, 2 * need / max(abs(z["s"] - u["s"]), 1e-300))
    for z in zs:
        S = [(p[0]["m"] + p[1]["m"]) + L0 * abs(p[0]["s"] - p[1]["s"]) for p in pairs if z is p[0] or z is p[1]]
        z["tau"] = min(h0, 0.5 * min(S)) if S else h0
    lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
    ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]

    def h_env(s):
        lo = max((l - L0 * abs(s - sv) for l, sv in lows), default=-np.inf)
        up = min((u + L0 * abs(s - sv) for u, sv in ups), default=np.inf)
        return float(max(lo, min(0.0, up)))
    return L0, h_env


def present_envelope(zs, h0: float = 1e-6, width: float = 0.05):
    """The envelope of `contour_homology.timelike_margin_survey` (negative control). Returns (L, h, cap)."""
    for z in zs:
        opp = [abs(z["s"] - u["s"]) for u in zs if u["sigma"] != z["sigma"]]
        z["tau"] = h0 * np.tanh((min(opp) if opp else np.inf) / width) + max(z["m"], 0.0) / 2
    L = 2 * h0 / width
    for z in zs:
        for u in zs:
            if z["sigma"] > 0 > u["sigma"]:
                L = max(L, 2 * ((-z["m"] + z["tau"]) - (u["m"] - u["tau"])) / max(abs(z["s"] - u["s"]), 1e-300))
    lows = [(-z["m"] + z["tau"], z["s"]) for z in zs if z["sigma"] > 0]
    ups = [(z["m"] - z["tau"], z["s"]) for z in zs if z["sigma"] < 0]
    cap = h0 + max([abs(z["m"]) for z in zs] + [0.0])

    def h(s):
        if lows:
            v = max(l - L * abs(s - sv) for l, sv in lows)
        else:
            v = min(u + L * abs(s - sv) for u, sv in ups) if ups else 0.0
        return float(np.clip(v, -cap, cap))
    return L, h, cap


class TimelikeSquare:
    """The '+-' square of `feynman_contour.Contour` with the data of Lemma H6 in the frame of x_2."""

    def __init__(self, nu0=1e-6, h0=1e-6, width=0.05, delta_c=0.2, v_max=1e-6, delta1=DELTA1):
        self.nu0, self.h0, self.width, self.delta_c, self.v_max, self.delta1 = nu0, h0, width, delta_c, v_max, delta1
        self.C = C = fc.Contour(region="+-")
        self.P1, self.P2, self.X2 = C.p[0], C.p[1], C.x[1]
        self.D = 2 * fc.mdot(self.P1, self.P2)
        self.E1, self.E2 = _transverse_basis(self.P1, self.P2)
        self._basis = np.vstack([self.E1, self.E2]).T
        self.np1 = np.linalg.norm(self.P1)
        self.B3, self.B4, self.B1 = (self.frame2(C.x[k])[2] for k in (2, 3, 0))
        self.beta_i = [self.frame2(xi)[2][0] if k != 1 else 0.0 for k, xi in enumerate(C.x)]

    def frame2(self, x):
        """(y, rho, b): the transverse part, rho = |y|^2, and the base point b = (beta, y1, y2)."""
        y = x - self.X2
        be = 2 * fc.mdot(y, self.P1) / self.D
        al = 2 * fc.mdot(y, self.P2) / self.D
        yp = y - al * self.P1 - be * self.P2
        return yp, -fc.mdot(yp, yp), np.array([be, *np.linalg.lstsq(self._basis, yp, rcond=None)[0]])

    @staticmethod
    def _seg(pt, a, b):
        t = np.clip(np.dot(pt - a, b - a) / np.dot(b - a, b - a), 0, 1)
        return np.linalg.norm(pt - (a + t * (b - a)))

    def chord_distance(self, b):
        return min(self._seg(b, self.B3, self.B4), self._seg(b, self.B4, self.B1))

    def nu(self, b):
        return self.nu0 * min(1.0, (self.chord_distance(b) / self.delta_c) ** 2)

    def cutoff(self, x):
        return min(1.0, min(np.linalg.norm(x - xi) for xi in self.C.x) / self.delta1)

    def zeros(self, x, nu=None):
        yp, rho, b = self.frame2(x)
        nu = self.nu(b) if nu is None else nu
        zs = []
        for i in range(4):
            nn = x - self.C.x[i]
            a = 2 * fc.mdot(self.P1, nn)
            if a != 0:
                zs.append(dict(i=i, a=a, s=-(fc.mdot(nn, nn) + nu * nu * rho) / a, sigma=-np.sign(a),
                               m=-2 * nu * fc.mdot(yp, nn) / abs(a)))
        return nu, yp, rho, zs

    def envelope(self, zs, variant="continuous"):
        if variant == "continuous":
            L0, hf = continuous_envelope(zs, self.h0, self.width)
            return L0, hf, None
        return present_envelope(zs, self.h0, self.width)

    def h(self, x, variant="continuous"):
        """The end field's amplitude h(x) = c(x) h_env(0)."""
        zs = self.zeros(x)[3]
        return self.cutoff(x) * self.envelope(zs, variant)[1](0.0)

    def separation(self, x, nu=None):
        """Lemma C′: (lhs, rhs) of the three identities at x, for (3,4), (4,1), (4,2), with beta4, y4 of the square."""
        yp, rho, b = self.frame2(x)
        nu = self.nu(b) if nu is None else nu
        s = {z["i"]: z["s"] for z in self.zeros(x, nu)[3]}
        beta, y = b[0], b[1:]
        b4, y4 = self.B4[0], self.B4[1:]
        yc, ycp = (1 - beta) * y4 / (1 - b4), beta * y4 / b4
        X24 = fc.mdot(self.C.x[3] - self.X2, self.C.x[3] - self.X2)
        D = self.D
        return {
            (3, 4): (D * (beta - b4) * (1 - beta) * (s[3] - s[2]), (1 - b4) * (np.sum((y - yc) ** 2) - nu ** 2 * rho)),
            (4, 1): (D * beta * (beta - b4) * (s[3] - s[0]), b4 * (np.sum((y - ycp) ** 2) - nu ** 2 * rho)),
            (4, 2): (D * beta * (beta - b4) * (s[3] - s[1]),
                     b4 * (np.sum((y - ycp) ** 2) - nu ** 2 * rho) + beta * (beta - b4) * X24 / b4),
        }

    def h6_conditions(self, x, i, variant="continuous"):
        """Lemma H6's hypotheses at x on cone i: ('b', off_edges, None, b_i) where b_i <= 0, else
        ('ok', (M_T) ratio, tau_eff, b_i); None if the cone has no zero on the line."""
        C = self.C
        nu, yp, rho, zs = self.zeros(x)
        z = [u for u in zs if u["i"] == i]
        if not z:
            return None
        z = z[0]
        L0, hf, cap = self.envelope(zs, variant)
        c = self.cutoff(x)
        V = C.field(x)
        nv = np.linalg.norm(V)
        sig = 1.0 if nv <= self.v_max else self.v_max / nv
        bi = -sig * fc.mdot(V, x - C.x[i])
        if bi <= 0:
            return ("b", C.distance_to_edges(x) > 1e-9, None, bi)
        h = c * hf(0.0)
        Wv = nu * yp + h * self.P1
        Kbar = sig ** 2 * abs(fc.mdot(V, V)) + 2 * sig * abs(fc.mdot(V, Wv)) + 2 * nu * nu * rho
        tau_eff = z["m"] + z["sigma"] * self.cutoff(x + z["s"] * self.P1) * hf(z["s"])
        ln = abs(z["s"]) + Kbar / abs(z["a"])
        if variant == "continuous":
            cmax = min(1.0, c + self.np1 * ln / self.delta1)
            Lh = L0 * cmax + (abs(hf(0.0)) + L0 * ln) * self.np1 / self.delta1
        else:
            Lh = L0 * c + cap * self.np1 / self.delta1
        return ("ok", Lh * Kbar / (2 * bi + abs(z["a"]) * max(tau_eff, 0.0)), tau_eff, bi)

    # ---- samplers ---------------------------------------------------------
    def near_hyperplane(self, rng, beta_hat):
        """A generic base point next to the hyperplane beta = beta_hat (run 39's P1b sampler), and its side."""
        eps = rng.choice([-1, 1]) * 10 ** rng.uniform(-13, -3)
        th = rng.uniform(0, 2 * np.pi)
        x0 = (self.X2 + rng.normal() * self.P1 + (beta_hat + eps) * self.P2
              + rng.uniform(0.05, 2.0) * (np.cos(th) * self.E1 + np.sin(th) * self.E2))
        return x0, eps

    def on_cones(self, x0, radius=7.5):
        """The points of the four cones on the p1-line through x0 (within `radius` of the centre)."""
        out = []
        for i in range(4):
            a = 2 * fc.mdot(self.P1, x0 - self.C.x[i])
            if a == 0:
                continue
            x = x0 - self.C.invariants(x0)[i] / a * self.P1
            if np.linalg.norm(x - self.C.centre) <= radius:
                out.append((x, i))
        return out

    def near_chord(self, rng, lo=-5, hi=-1):
        """A point whose base is at offset 10^U(lo, hi) from a random point of one of the two chords."""
        a, bb = (self.B3, self.B4) if rng.random() < 0.5 else (self.B4, self.B1)
        pt = a + rng.uniform(0.02, 0.98) * (bb - a) + 10 ** rng.uniform(lo, hi) * rng.normal(size=3)
        return self.X2 + rng.normal() * self.P1 + pt[0] * self.P2 + pt[1] * self.E1 + pt[2] * self.E2


def hyperplane_survey(sq: TimelikeSquare, variant="continuous", n=1500, seed=39) -> dict:
    """Run 39's P1b: Lemma H6's hypotheses at generic points next to a_1 = a_2 = 0, a_3 = 0 and a_4 = 0."""
    rng = np.random.default_rng(seed)
    out = {}
    for name, bk in (("a12", 0.0), ("a3", sq.beta_i[2]), ("a4", sq.beta_i[3])):
        st = dict(points=0, b_off_edges=0, tau_bad=0, ratio_bad=0, max_ratio=0.0, min_tau=np.inf)
        for _ in range(n):
            x0, _ = sq.near_hyperplane(rng, bk)
            for x, i in sq.on_cones(x0):
                r = sq.h6_conditions(x, i, variant)
                if r is None:
                    continue
                if r[0] == "b":
                    st["b_off_edges"] += bool(r[1])
                    continue
                st["points"] += 1
                st["tau_bad"] += r[2] <= 0
                st["ratio_bad"] += not (r[1] < 1)
                st["max_ratio"] = max(st["max_ratio"], float(r[1]))
                st["min_tau"] = min(st["min_tau"], float(r[2]))
        out[name] = st
    return out


def jump_survey(sq: TimelikeSquare, beta_hat, variant="continuous", n=300, seed=7) -> dict:
    """Run 39's P2 at one hyperplane: |h(x + e d) - h(x - e d)| for e = 1e-7, 1e-10, d a change of beta by e."""
    rng = np.random.default_rng(seed)
    fails, worst = 0, 0.0
    d = sq.P2
    for _ in range(n):
        th = rng.uniform(0, 2 * np.pi)
        x = sq.X2 + rng.normal() * sq.P1 + beta_hat * sq.P2 + rng.uniform(0.02, 2.0) * (np.cos(th) * sq.E1 + np.sin(th) * sq.E2)
        dl = {e: abs(sq.h(x + e * d, variant) - sq.h(x - e * d, variant)) for e in (1e-7, 1e-10)}
        fails += not (dl[1e-10] <= 1e-2 * dl[1e-7] + 1e-9 * sq.h0)
        worst = max(worst, dl[1e-10] / sq.h0)
    return dict(points=n, fails=fails, worst_jump_over_h0=worst)


def separation_survey(sq: TimelikeSquare, n=20000, seed=5, lo=-5, hi=-1) -> dict:
    """Lemma C′ at bases next to the chords: the identities' residuals (relative to the size of the terms, since
    s_k - s_j cancels next to a chord), and the smallest relative separation 1 - nu^2 |y|^2 / |y - yc|^2 where the
    pair is opposite (it must be positive off the chords)."""
    rng = np.random.default_rng(seed)
    resid = 0.0
    smin = {(3, 4): np.inf, (4, 1): np.inf, (4, 2): np.inf}
    for _ in range(n):
        x = sq.near_chord(rng, lo, hi)
        yp, rho, b = sq.frame2(x)
        beta, b4 = b[0], sq.B4[0]
        sep = sq.separation(x)
        s = {z["i"]: z["s"] for z in sq.zeros(x)[3]}
        for (k, j), (lhs, rhs) in sep.items():
            fac = sq.D * abs(beta - b4) * (abs(1 - beta) if k == 3 else abs(beta))
            scale = fac * (abs(s[k - 1]) + abs(s[j - 1])) + abs(rhs) + 1e-300   # roundoff of s_k - s_j
            resid = max(resid, abs(lhs - rhs) / scale)
        if b4 < beta < 1:
            yc = (1 - beta) * sq.B4[1:] / (1 - b4)
            smin[(3, 4)] = min(smin[(3, 4)], sep[(3, 4)][1] / np.sum((b[1:] - yc) ** 2) / (1 - b4))
        if 0 < beta < b4:
            ycp = beta * sq.B4[1:] / b4
            q = np.sum((b[1:] - ycp) ** 2)
            smin[(4, 1)] = min(smin[(4, 1)], sep[(4, 1)][1] / q / b4)
            smin[(4, 2)] = min(smin[(4, 2)], sep[(4, 2)][1] / (q + 1e-300) / b4)
    return dict(points=n, max_relative_residual=resid, min_relative_separation=smin)


def _main(argv) -> int:
    sq = TimelikeSquare()
    ok = True
    sep = separation_survey(sq, n=4000)
    print("Lemma C′:", sep)
    ok &= sep["max_relative_residual"] < 1e-8 and all(v > 0 for v in sep["min_relative_separation"].values())
    for name, bk in (("a12", 0.0), ("a3", sq.beta_i[2]), ("a4", sq.beta_i[3])):
        j = jump_survey(sq, bk, n=100)
        print(f"jumps at {name}:", j)
        ok &= j["fails"] == 0
    j = jump_survey(sq, sq.beta_i[2], "present", n=100)
    print("control, present envelope at a3:", j)
    ok &= j["fails"] >= 50
    new, old = hyperplane_survey(sq, n=300), hyperplane_survey(sq, "present", n=300)
    for k in new:
        print(f"(M_T) next to {k}: continuous {new[k]}  present {old[k]}")
    ok &= all(v["tau_bad"] == 0 and v["ratio_bad"] == 0 for v in new.values())
    ok &= sum(v["ratio_bad"] for v in old.values()) > 0
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(_main(sys.argv))
