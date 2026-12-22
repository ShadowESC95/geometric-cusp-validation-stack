"""The physical scale of the repository's dimensionless results (docs/PHYSICAL_SCALE.md).

The cusp coefficients and the double pole 4M[F] are pure numbers. They become physical through a coupling and an
energy scale. This module gives the QCD cusp anomalous dimension through three loops with its colour factors, its
relation to the known N=4 coefficients held in `benchmark.weak_coefficients` (which the repository reproduces as
circle means of the published functions), the leading soft-collinear (Sudakov) factor with a massive gauge boson,
with one electroweak example, and the scalar triangle with a massive exchange. Known results; nothing here is new.

Normalisation: Gamma_cusp = sum_n Gamma_n (alpha_s/4pi)^(n+1) (QCD); Gamma_cusp = 4 g^2 - 8 zeta2 g^4 + 88 zeta4 g^6
with g^2 = N alpha_s/(4 pi) (N=4, as in the repository).
"""
from __future__ import annotations

import math

import mpmath as mp
import sympy as sp

# PDG 2024 (S. Navas et al., Phys. Rev. D 110, 030001), review 10 (Erler and Freitas): the MSbar couplings at
# M_Z, alpha^(5)(M_Z)^-1 = 127.930 and s_Z^2 = 0.23129 (global fit), and M_W = 80.3692 GeV (eq. 10.62, the
# average without CDF II).
ALPHA_MZ = 1 / 127.930
SIN2_THETA_W = 0.23129
M_W = 80.3692  # GeV


def qcd_cusp(CR=None, CA=None, TF=None, nf=None, CF=None):
    """Gamma_0, Gamma_1, Gamma_2 of the light-like cusp anomalous dimension in QCD, exactly (sympy).

    Korchemsky-Radyushkin (two loops), Moch-Vermaseren-Vogt (three loops). C_R is the Casimir of the Wilson lines
    (C_F for quarks, C_A for gluons); CF is the fundamental Casimir of the quark loop in the C_F T_F n_f term of
    Gamma_2. Omitted arguments stay symbols."""
    s = sp.symbols("C_R C_A T_F n_f C_F")
    CR, CA, TF, nf, CF = [s[i] if v is None else sp.nsimplify(v) for i, v in enumerate((CR, CA, TF, nf, CF))]
    z3, pi = sp.zeta(3), sp.pi
    g0 = 4 * CR
    g1 = 4 * CR * ((sp.Rational(67, 9) - pi**2 / 3) * CA - sp.Rational(20, 9) * TF * nf)
    g2 = 4 * CR * (CA**2 * (sp.Rational(245, 6) - 134 * pi**2 / 27 + 11 * pi**4 / 45 + 22 * z3 / 3)
                   + CA * TF * nf * (-sp.Rational(418, 27) + 40 * pi**2 / 27 - 56 * z3 / 3)
                   + CF * TF * nf * (-sp.Rational(55, 3) + 16 * z3)
                   - sp.Rational(16, 27) * TF**2 * nf**2)
    return g0, g1, g2


def highest_weight_in_g(order: int):
    """The part of highest transcendental weight of Gamma_{order-1} at C_R = C_A = N, as the coefficient of
    g^(2 order) with g^2 = N alpha_s/(4 pi). Weight 2(L-1) at L loops: 1, pi^2, pi^4 (the coefficient of
    pi^(2(L-1)); valid through three loops, where zeta3, of weight 3, is not of top weight)."""
    if order not in (1, 2, 3):
        raise ValueError("order must be 1, 2 or 3")
    N = sp.symbols("N", positive=True)
    gam = qcd_cusp(CR=None, CA=None, TF=0, nf=0, CF=0)[order - 1]
    CRs, CAs = sp.symbols("C_R C_A")
    gam = sp.expand(gam.subs({CRs: N, CAs: N}))
    # the leading power of pi at this order, (pi^2)^(order-1)
    top = sp.expand(gam).coeff(sp.pi, 2 * (order - 1)) * sp.pi ** (2 * (order - 1)) if order > 1 else gam
    return sp.simplify(top / N**order)


def sudakov_exponent(Q, M, alpha, casimir, gamma1=4.0):
    """Leading double logarithm of a form factor (two external legs) with a gauge boson of mass M:
    ln F = -(gamma1/4) casimir (alpha/4pi) ln^2(Q^2/M^2). gamma1 = 4 is the repository's Gamma^(1)."""
    L = math.log(Q**2 / M**2)
    return -(gamma1 / 4) * casimir * alpha / (4 * math.pi) * L * L


def ew_casimir_lepton_doublet(sin2w=SIN2_THETA_W):
    """C^ew = (Y/2)^2/c_w^2 + C/s_w^2 for a left-handed lepton doublet (Y/2 = -1/2, C = 3/4); Denner-Pozzorini
    (B.10), (B.16)."""
    c2 = 1 - sin2w
    return 0.25 / c2 + 0.75 / sin2w


def ew_example(energies=(250.0, 1000.0, 3000.0)):
    """The leading soft-collinear factor of a two-leg amplitude with external left-handed leptons,
    exp(-C^ew (alpha/4pi) L^2): Denner-Pozzorini eq. (3.7), symmetric-electroweak term only, exponentiated (they
    give one loop). It multiplies the amplitude; a cross-section gets its square. Returns rows
    (Q, exponent, factor)."""
    C = ew_casimir_lepton_doublet()
    rows = []
    for Q in energies:
        e = sudakov_exponent(Q, M_W, ALPHA_MZ, C)
        rows.append((Q, e, math.exp(e)))
    return rows


def triangle_massive_exchange(m, dps=30):
    """The scalar triangle with massless external legs (Euclidean Q^2 = 1) and one massive exchanged boson,
    T(m) = int over the simplex of dx dy / (x y + (1 - x - y) m), m = M^2/Q^2, by two-dimensional quadrature."""
    with mp.workdps(dps):
        m = mp.mpf(m)
        inner = lambda x: mp.quad(lambda y: 1 / (x * y + (1 - x - y) * m), [0, (1 - x) * min(1, 10 * m), 1 - x])
        return mp.quad(inner, [0, m, mp.sqrt(m), 1])


def triangle_closed_form(m, dps=30):
    """T(m) = int_0^1 ln(x/m)/(x - m) dx = pi^2/6 - Li2(1 - 1/m) = (1/2) ln^2(1/m) + pi^2/3 + O(m ln^2 m).
    The coefficient of ln^2 is 1/2: half the 1/eps^2 coefficient (1) of the massless triangle in D = 4 - 2 eps."""
    with mp.workdps(dps):
        m = mp.mpf(m)
        return mp.pi**2 / 6 - mp.polylog(2, 1 - 1 / m)
