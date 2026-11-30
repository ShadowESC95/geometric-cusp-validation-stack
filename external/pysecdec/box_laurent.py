"""The regulated box by sector decomposition (pySecDec), against the expansion proved in the documents.

pySecDec is not a dependency of this package. In an environment that has it (it needs a C++
compiler; building one integral takes a few minutes):

    python external/pysecdec/box_laurent.py generate box_p0 0          # writes and compiles ./box_p0
    python external/pysecdec/box_laurent.py generate box_p15 1/5
    python external/pysecdec/box_laurent.py generate box_p0c 0 deform  # with contour deformation, for s or t > 0
    PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p0 0
    PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p15 1/5
    PYTHONPATH=src python external/pysecdec/box_laurent.py compare box_p0c 0 -1.0928077571488455 2.9071922428511545

The integral is the massless box with massless legs and propagator powers (1+p, 1-p, 1+p, 1-p) in
D = 4 - 2 eps. In dual coordinates it is the integral of z^p / prod x0i^2 of GATE_6_CONTOUR
Proposition 8, with eps = -eta: both are

    Gamma(2 + eps) / prod Gamma(a_i) * int d^4 alpha delta(1 - sum alpha) prod alpha_i^(a_i - 1)
                                        (-s alpha_1 alpha_3 - t alpha_2 alpha_4)^(-2 - eps).

So with P = P_-2/eps^2 + P_-1/eps + P_0 + ... from pySecDec, and N_eta(p; s/t) the Mellin-Barnes
function of GATE_6_BOUNDS,

    (-t)^eta N_eta(p; s/t) = s t (s/t)^p (P_-2 - eta P_-1 + eta^2 P_0 + ...),

and the leading coefficient must be the double pole 4 sin(pi p)/(pi p).

With a timelike diagonal the two conventions are complex conjugates of each other for real p:
pySecDec gives the invariants +i delta (momentum space), the documents give x^2 the prescription
-i0 (position space). In the convention of the documents (GATE_6_BOUNDS step B) the left side is

    |t|^eta N_eta(p; |s/t| e^(i pi))                    for s > 0,
    |t|^eta e^(i pi eta) N_eta(p; |s/t| e^(-i pi))      for t > 0,

and (s/t)^p has the argument +pi or -pi; the comparison conjugates both.
"""
import subprocess
import sys


def generate(name: str, p: str, deform: bool = False) -> None:
    import sympy as sp
    from pySecDec.loop_integral import LoopIntegralFromPropagators, loop_package

    power = sp.Rational(p)
    integral = LoopIntegralFromPropagators(
        propagators=["k**2", "(k+p1)**2", "(k+p1+p2)**2", "(k-p4)**2"],
        loop_momenta=["k"],
        external_momenta=["p1", "p2", "p3", "p4"],
        powerlist=[1 + power, 1 - power, 1 + power, 1 - power],
        replacement_rules=[("p1*p1", 0), ("p2*p2", 0), ("p3*p3", 0), ("p4*p4", 0),
                           ("p1*p2", "s/2"), ("p2*p3", "t/2"), ("p1*p3", "-s/2-t/2"),
                           ("p1*p4", "t/2"), ("p2*p4", "-s/2-t/2"), ("p3*p4", "s/2")],
        dimensionality="4-2*eps",
    )
    loop_package(name=name, loop_integral=integral, real_parameters=["s", "t"], requested_orders=[0],
                 contour_deformation=deform, decomposition_method="iterative")
    subprocess.run(["make", "-C", name, "pylink"], check=True)


def laurent(name: str, s: float, t: float) -> dict:
    """{-2: (value, error), -1: ..., 0: ...}, complex."""
    from pySecDec.integral_interface import IntegralLibrary

    library = IntegralLibrary(f"{name}/{name}_pylink.so")
    library.use_Qmc(transform="korobov3", verbosity=0)
    _, _, result = library(real_parameters=[s, t], epsrel=1e-8, epsabs=1e-12, maxeval=10**8, format="json")
    return {order[0]: (complex(value), abs(complex(error))) for order, (value, error) in result["sums"][name].items()}


def proved(p, s: float, t: float, orders: int = 3, points: int = 24, radius: float = 0.1) -> list:
    """Taylor coefficients in eta of (-t + i0)^eta N_eta(p; s/t) in the convention of the documents,
    from the form continued through eta = 0."""
    import mpmath as mp

    from geocusp import lorentzian_edges as le

    mp.mp.dps = 25
    p = mp.mpf(p.numerator) / p.denominator if hasattr(p, "numerator") else mp.mpf(p)
    if s > 0 and t > 0:
        raise ValueError("s and t cannot both be positive")
    theta = mp.pi if s > 0 else -mp.pi if t > 0 else mp.mpf(0)
    samples = []
    for m in range(points):
        eta = radius * mp.expjpi(mp.mpf(2 * m) / points)
        phase = mp.exp(1j * mp.pi * eta) if t > 0 else 1
        samples.append(mp.exp(eta * mp.log(abs(t))) * phase * le.box_continued(p, eta, abs(s / t), theta))
    return [sum(f * mp.expjpi(-mp.mpf(2 * m * k) / points) for m, f in enumerate(samples)) / points / mp.mpf(radius) ** k
            for k in range(orders)]


def compare(name: str, p: str, s: float = -1.0928077571488455, t: float = -2.9071922428511545) -> None:
    from fractions import Fraction

    import mpmath as mp

    power = Fraction(p)
    found = laurent(name, s, t)
    theta = mp.pi if s > 0 else -mp.pi if t > 0 else 0
    # (s/t)^p in the convention of the documents, conjugated for pySecDec
    scale = s * t * abs(s / t) ** float(power) * complex(mp.exp(-1j * theta * float(power)))
    ours = [complex(mp.conj(c)) for c in proved(power, s, t)]
    theirs = [scale * found[-2][0], -scale * found[-1][0], scale * found[0][0]]
    errors = [abs(scale) * found[k][1] for k in (-2, -1, 0)]
    limit = 4 * mp.sin(mp.pi * mp.mpf(power.numerator) / power.denominator) / (mp.pi * mp.mpf(power.numerator) / power.denominator) if power else 4
    print(f"p = {p},  s = {s},  t = {t}")
    print(f"double pole 4 sin(pi p)/(pi p) = {mp.nstr(limit, 14)}")
    for k, label in enumerate(("eta^0 (double pole)", "eta^1 (single pole)", "eta^2 (finite part)")):
        print(f"  {label:20s} pySecDec {theirs[k].real: .10f} {theirs[k].imag:+.10f}i +- {errors[k]:.1e}"
              f"   proved {ours[k].real: .10f} {ours[k].imag:+.10f}i   difference {abs(theirs[k] - ours[k]):.1e}")


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("generate", "compare"):
        sys.exit(__doc__)
    if sys.argv[1] == "generate":
        generate(sys.argv[2], sys.argv[3], len(sys.argv) > 4 and sys.argv[4] == "deform")
    else:
        compare(sys.argv[2], sys.argv[3], *(float(v) for v in sys.argv[4:6]))
