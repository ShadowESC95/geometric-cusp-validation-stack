"""Lemma E1 (docs/NORMALISATION.md section 7) by sector decomposition: the box with a different exponent on each edge.

    python external/pysecdec/box_edge_exponents.py A        (A, B, C or D; a few minutes each, in the current directory)

D = 4 - 2 eps with eps = -eta. The powers are 1 +- p + c_i eta. The coefficient of 1/eps^2 must be sin(pi p)/(pi p) times
the sum over the cusps of 1/(product of the two adjacent edge exponents), the exponents being 1 - c_i - c_(i+1) in units of eta.
"""

import math
import subprocess
import sys
from fractions import Fraction as F

CASES = {"A": (F(0), [F(-1, 2)] * 4),                              # every edge exponent 2 eta: two loops
         "B": (F(0), [F(-1)] * 4),                                 # 3 eta: three loops
         "C": (F(0), [F(1, 3), F(-1, 2), F(1, 4), F(-1)]),         # four different exponents
         "D": (F(1, 5), [F(-1, 2)] * 4)}


def build(case):
    from pySecDec.loop_integral import LoopIntegralFromPropagators, loop_package

    p, c = CASES[case]
    rules = [("p1*p1", 0), ("p2*p2", 0), ("p3*p3", 0), ("p4*p4", 0), ("p1*p2", "s/2"), ("p2*p3", "t/2"), ("p1*p3", "-s/2-t/2"),
             ("p1*p4", "t/2"), ("p2*p4", "-s/2-t/2"), ("p3*p4", "s/2")]
    integral = LoopIntegralFromPropagators(
        propagators=["k**2", "(k+p1)**2", "(k+p1+p2)**2", "(k-p4)**2"], loop_momenta=["k"], external_momenta=["p1", "p2", "p3", "p4"],
        powerlist=[f"1+({(-1) ** i * p})-({c[i]})*eps" for i in range(4)], replacement_rules=rules, dimensionality="4-2*eps")
    # enforce_complex: the prefactor (-1)^(sum of the powers) depends on eps here
    loop_package(name="e1" + case, loop_integral=integral, real_parameters=["s", "t"], requested_orders=[-1],
                 contour_deformation=False, enforce_complex=True, decomposition_method="iterative")
    subprocess.run(["make", "-C", "e1" + case, "pylink"], check=True, stdout=subprocess.DEVNULL)


def compare(case):
    from pySecDec.integral_interface import IntegralLibrary

    p, c = CASES[case]
    e = [1 - c[i] - c[(i + 1) % 4] for i in range(4)]
    want = float(sum(1 / (e[i - 1] * e[i]) for i in range(4))) * (math.sin(math.pi * p) / (math.pi * p) if p else 1.0)
    library = IntegralLibrary(f"e1{case}/e1{case}_pylink.so")
    library.use_Qmc(transform="korobov3", verbosity=0)
    for s, t in ((-1.0928, -2.9072), (-2.3, -0.7)):
        _, _, result = library(real_parameters=[s, t], epsrel=1e-9, epsabs=1e-12, maxeval=10 ** 7, format="json")
        value, _ = result["sums"]["e1" + case][(-2,)]
        value = s * t * (s / t) ** float(p) * complex(value).real
        print(f"{case} s={s} t={t}: pySecDec {value:.10f}, Lemma E1 {want:.10f}, relative difference {abs(value / want - 1):.1e}")


if __name__ == "__main__":
    build(sys.argv[1])
    compare(sys.argv[1])
