"""Bounds for the longitudinal reverse-trial state using exact interval arithmetic."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from check_coupled_rays import log_hi
from check_exact_witness import Box


@lru_cache(None)
def log_lo(x):
    """Rational lower bound, with range reduction."""
    if x < 1:
        return -log_hi(1 / x)
    log2 = 2 * sum(Q(1, 3) ** (2*j+1) / (2*j+1) for j in range(16))
    exponent = 0
    while x >= 2:
        x /= 2
        exponent += 1
    z = (x - 1) / (x + 1)
    return exponent * log2 + 2 * sum(z**(2*j+1)/(2*j+1) for j in range(16))


def sqrt_lo(x):
    scale = 10**10
    return Q(isqrt((x.numerator*scale**2)//x.denominator), scale)


def axial_boxes(bottom, top, cost_cap, initial_min, kappa, W_cap):
    """Exclude W >= W_cap for all a in [bottom, top] under the given cost cap."""
    # Remaining decrease <= cost_cap - omega(initial_min) + omega(a).
    omega_initial_lo = initial_min - log_hi(1 + initial_min)
    rho_domain = Box(1/(1+top), 1/(1-top))

    def visit(a, rho, depth=0):
        if rho.hi < 1/(1+a.hi) or rho.lo > 1/(1-a.hi):
            return 1
        reciprocal = 1/rho
        tmin = 1 + rho - 4/(1 + a + reciprocal)
        tmax_hi = 4/(1 + reciprocal.lo - a.hi) - 1 - rho.lo
        tlo = max(tmin.lo, W_cap+kappa*rho.lo)
        if tlo > tmax_hi:
            return 1
        # We evaluate the minimum moment at max(tmin, W_cap + kappa*rho)
        # by monotonicity in T. On the surviving states this is feasible.
        tstar = Box(tlo, min(tmax_hi, max(tmin.hi, W_cap+kappa*rho.hi)))
        d = (tstar + rho - 1) * Q(1, 2)
        C = a + 1 - reciprocal
        product_hi = max(0, d.hi) * max(0, C.hi)
        term_hi = 8 / (1 + sqrt_lo(1+8/product_hi)) if product_hi else Q(0)
        estimate = (2*d*reciprocal).lo + log_lo(rho.lo) - term_hi
        # The common a cancels from the two cost expressions.
        if estimate > cost_cap - omega_initial_lo - log_lo(1 + a.lo):
            return 1
        assert depth < 36, (a.lo, a.hi, rho.lo, rho.hi, W_cap)
        choose_a = 4*(a.hi-a.lo) > rho.hi-rho.lo
        b = a if choose_a else rho
        mid = (b.lo + b.hi)/2
        parts = (Box(b.lo, mid), Box(mid, b.hi))
        return sum(visit(part, rho, depth+1) if choose_a else visit(a, part, depth+1)
                   for part in parts)

    return visit(Box(bottom, top), rho_domain)


if __name__ == "__main__":
    cells = axial_boxes(*map(Q, [".45", ".875", ".43", ".873", ".329", ".88"]))
    print("W < 0.88, a from 0.45 through 0.875:", cells, "terminal interval boxes")
