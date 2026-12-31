"""Proposition CH (docs/GATE_6_CHAIN.md): the identities behind the signs of Lemma K3, and Lemma K5's bound."""
import numpy as np
import pytest

# A chain is {product of factors: integer}. Factors: intervals with their ends, a fibre 2-chain Z with boundary F - G,
# and the slit disc D with boundary S - e L, where L is (0, R] and e stands for exp(2 pi i lambda) - 1.
DIM = {"I1": 1, "I2": 1, "I3": 1, "Z": 2, "D": 2, "F": 1, "G": 1, "S": 1, "L": 1}


def _add(*chains):
    out = {}
    for chain in chains:
        for key, value in chain.items():
            out[key] = out.get(key, 0) + value
    return {k: v for k, v in out.items() if v}


def _boundary(chain, e=1):
    parts = {"Z": {"F": 1, "G": -1}, "D": {"S": 1, "L": -e}}
    out = {}
    for key, value in chain.items():
        sign = 1
        for i, f in enumerate(key):
            faces = {(f, 1): 1, (f, 0): -1} if f in ("I1", "I2", "I3") else parts.get(f, {})
            out = _add(out, {key[:i] + (g,) + key[i + 1:]: value * w * sign for g, w in faces.items()})
            sign *= (-1) ** (DIM[f] if isinstance(f, str) else 0)
    return out


def _neg(chain):
    return {k: -v for k, v in chain.items()}


@pytest.mark.parametrize("base", [("I1", "I2"), ("I1", "I2", "I3")])
def test_fibrewise_change_over_a_real_base(base):
    """F x B = G x B + d(Z x B) - Z x dB (identity 5 of Lemma K3), and every sign in dB is needed."""
    db = _boundary({base: 1})

    def rest(d):
        return _add({("F",) + base: 1}, {("G",) + base: -1}, _neg(_boundary({("Z",) + base: 1})),
                    {("Z",) + k: v for k, v in d.items()})

    assert rest(db) == {}
    assert all(rest({**db, k: -db[k]}) for k in db)
    # over beta = 0, a lower end of the second coordinate, dB contains +[rho-range] x [beta = 0]
    assert _boundary({("I1", "I2"): 1})[("I1", ("I2", 0))] == 1


def test_fibrewise_change_with_the_base_coordinate_first():
    """I x F = I x G - d(I x Z) + [1] x Z - [0] x Z."""
    assert _add({("I1", "F"): 1}, {("I1", "G"): -1}, _boundary({("I1", "Z"): 1}),
                {(("I1", 1), "Z"): -1, (("I1", 0), "Z"): 1}) == {}


@pytest.mark.parametrize("e", [3, 7])
def test_outer_stage_with_the_faces_of_a_fibre_box(e):
    """(0,R] x C = c S x C + c D x dC - d(c D x C) with c = 1/e (identity 2), and every sign in dC is needed."""
    box = ("I1", "I2")
    faces = {(("I1", 1), "I2"): 1, (("I1", 0), "I2"): -1, ("I1", ("I2", 1)): -1, ("I1", ("I2", 0)): 1}
    assert _boundary({box: 1}) == faces

    def rest(d):
        return _add({("L",) + box: e}, {("S",) + box: -1}, _boundary({("D",) + box: 1}, e),
                    {("D",) + k: -v for k, v in d.items()})

    assert rest(faces) == {}
    assert all(rest({**faces, k: -faces[k]}) for k in faces)


def _chord_density(kind, T, a, d, t, th, p, eta):
    """|z^p Omega| in the coordinates (a, d, x, angle) on the chord of a tube, x on the circle through 1 about 0.3."""
    c, k = 2 * np.sqrt(T * (1 + T)), np.sqrt(T / (T + 1))
    x = 0.3 + 0.7 * np.exp(-1j * t)
    y, sn = d / (1 - x), abs(np.sin(th))
    if kind in ("near", "middle", "far"):                            # around (2,3)
        scale = a if kind == "far" else 1.0
        be = 1 - a if kind == "far" else a
        b, da = 1 - be, scale * y
        rho = be * b * scale * d
        m = np.sqrt(rho) * sn
        x2, x3 = -be * da, b * x * da
        x1 = x2 - be
        al = -rho / be + da
        x4 = -T * (1 - be) - al * (T + be) - rho + c * np.sqrt(rho) * np.cos(th)
        jac = scale * d * 0.7 / abs(1 - x) ** 2 * be * b * scale
    else:                                                            # around (3,4), centre b k
        b, be = a, 1 - a
        vr = b * b * d * (T + 1 - b) / (T + 1)
        kap = b * k + np.sqrt(vr) * np.cos(th)
        rho, m = kap**2 + vr * np.sin(th) ** 2, np.sqrt(vr) * sn
        x4, x3 = -(T + 1 - b) * b * y, b * b * x * y
        x2 = x3 - ((-T * b - rho + c * kap) / (T + 1 - b) + b * y)
        x1 = x2 - be
        jac = b * d * 0.7 / abs(1 - x) ** 2 * b * b * (T + 1 - b) / (T + 1)
    return jac * m ** (2 * eta) * abs(x2 * x4 / (x1 * x3)) ** p / abs(x1 * x2 * x3 * x4)


@pytest.mark.parametrize("T,near,far,R,Rb", [(1.7, 0.02, 0.02, 0.05, 0.1), (10 / 17, 0.01, 0.01, 0.05, 0.0912)])
@pytest.mark.parametrize("kind", ["near", "middle", "far", "corner", "edge"])
def test_density_on_the_chords_is_dominated(T, near, far, R, Rb, kind):
    """Lemma K5: at most C a^(lambda-1) d^(eta-1) |sin|^(2 eta), over 12 decades of d; with d^(eta-1/2) it is not."""
    rng = np.random.default_rng(55)
    n = 4000
    t, th = rng.uniform(1e-3, 2 * np.pi - 1e-3, n), rng.uniform(0.02, np.pi - 0.02, n)
    u = rng.uniform(0, 1, n)
    a = {"near": R * 10 ** (-6 * u), "far": Rb * 10 ** (-6 * u), "corner": Rb * 10 ** (-6 * u),
         "middle": R + (1 - Rb - R) * u, "edge": Rb + (1 - 1e-9 - Rb) * u}[kind]
    radius = {"near": near / (1 - a), "middle": Rb * far}.get(kind, far)
    top = radius * abs(0.7 * (1 - np.exp(-1j * t))) * 10 ** (-rng.uniform(0, 1, n))
    for eta in (0.3, 0.05):
        lam = {"near": eta, "far": 2 * eta, "corner": 2 * eta}.get(kind, 1.0)
        for p in (0.15, -0.15):
            sups, control = [], []
            for k in range(12):                                      # the same points in every decade
                d = top * 10.0 ** (-k)
                ratio = _chord_density(kind, T, a, d, t, th, p, eta) / (
                    a ** (lam - 1) * d ** (eta - 1) * abs(np.sin(th)) ** (2 * eta))
                sups.append(ratio.max())
                control.append((ratio * d**-0.5).max())
            assert max(sups) <= 1.5 * max(sups[:3])
            assert control[-1] > 100 * max(control[:3])
