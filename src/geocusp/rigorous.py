"""Rigorous enclosures with Arb ball arithmetic (optional package python-flint).

The Mellin-Barnes function of docs/GATE_6_BOUNDS.md, for x = s/t > 0, is

    N_eta(p; x) = eta^2 / (Gamma(2 eta) Gamma(1+p)^2 Gamma(1-p)^2) * (1/2 pi) int dy G(y),
    G(y) = Gamma(eta/2 + i y)^2 Gamma(eta/2 - i y)^2 x^(eta/2 + i y)
           Gamma(1 + p - eta/2 - i y) Gamma(1 - p - eta/2 + i y).

Elsewhere it is evaluated by adaptive quadrature in mpmath, with an error
estimate. Here the result is a ball that contains the true value. G is
meromorphic in y, so `acb.integral` encloses the integral over [-Y, Y]. The
tails are bounded with

    |Gamma(sigma + i y)|^2 <= Gamma(sigma)^2 (1 + y^2) pi y / sinh(pi y)      (0 < sigma <= 2),

which follows from |Gamma(sigma + i y)|^2 = Gamma(sigma)^2 prod_k (1 + y^2/(sigma + k)^2)^(-1)
and sigma + k <= k + 2. For y >= 1 the right side is at most
4.02 pi Gamma(sigma)^2 y^3 exp(-pi y), so for y >= Y >= |Im p| + 10

    |G(y)| <= K y^6 (y + |Im p|)^3 exp(-3 pi y + pi |Im p|),
    K = x^(eta/2) Gamma(eta/2)^4 Gamma(1 + Re p - eta/2) Gamma(1 - Re p - eta/2) (4.02 pi)^3,

and the two tails together are at most
2 K exp(pi |Im p|) (Y + |Im p|)^9 exp(-3 pi Y) / (3 pi - 9/Y).
"""
from __future__ import annotations


def enclose_double_pole(p, eta, ratio, Y: int = 30, prec: int = 160):
    """A ball (flint.acb) that contains N_eta(p; ratio).

    p real or complex, given as a number or a decimal string (or a pair of strings for a complex
    value); eta and ratio likewise. Needs 0 < eta < 1, |Re p| + eta/2 < 1 and ratio > 0. Decimal
    strings are enclosed exactly; floats are taken as the binary numbers they are.
    """
    from flint import acb, arb, ctx

    old = ctx.prec
    ctx.prec = prec
    try:
        p = acb(*p) if isinstance(p, (tuple, list)) else acb(p)
        eta, x = arb(eta), arb(ratio)
        half = eta / 2
        tau = p.imag.abs_upper()                         # an upper bound for |Im p|, as a ball
        sigma1, sigma2 = 1 + p.real - half, 1 - p.real - half
        if not (eta > 0 and eta < 1 and sigma1 > 0 and sigma2 > 0 and x > 0):
            raise ValueError("need 0 < eta < 1, |Re p| + eta/2 < 1 and ratio > 0")
        if not arb(Y) >= tau + 10:
            raise ValueError("need Y >= |Im p| + 10")
        log_x, i = x.log(), acb(0, 1)

        def G(y, _):
            a, b = half + i * y, half - i * y
            return (a.gamma() * b.gamma()) ** 2 * (a * log_x).exp() * (1 + p - a).gamma() * (1 - p - b).gamma()

        body = acb.integral(G, -Y, Y)
        K = x ** half * half.gamma() ** 4 * sigma1.gamma() * sigma2.gamma() * (arb("4.02") * arb.pi()) ** 3
        cut = arb(Y)
        tail = 2 * K * (arb.pi() * tau).exp() * (cut + tau) ** 9 * (-3 * arb.pi() * cut).exp() / (3 * arb.pi() - 9 / cut)
        bound = tail.upper()
        integral = body + acb(arb(0, bound), arb(0, bound))
        front = eta ** 2 * (2 * eta).rgamma() * ((1 + p).rgamma() * (1 - p).rgamma()) ** 2
        return front * integral / (2 * arb.pi())
    finally:
        ctx.prec = old


def enclosure_report(p=0.0, eta=0.45, ratio=1.0) -> dict:
    """The enclosure as plain numbers: midpoint and radius of the real and imaginary parts."""
    ball = enclose_double_pole(p, eta, ratio)
    return {"real": float(ball.real.mid()), "imag": float(ball.imag.mid()),
            "radius": max(float(ball.real.rad()), float(ball.imag.rad())), "ball": ball.str(30)}
