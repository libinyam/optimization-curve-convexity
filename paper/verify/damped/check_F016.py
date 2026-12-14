#!/usr/bin/env python3
"""Independent audit of F016 (exact rational interval certificate)."""
from fractions import Fraction
from math import isqrt
import sys
sys.set_int_max_str_digits(0)

class Interval:
    def __init__(self, lower, upper=None):
        self.lower = Fraction(lower)
        self.upper = self.lower if upper is None else Fraction(upper)
        assert self.lower <= self.upper
    @staticmethod
    def coerce(value):
        return value if isinstance(value, Interval) else Interval(value)
    def __add__(self, other):
        other = self.coerce(other)
        return Interval(self.lower + other.lower, self.upper + other.upper)
    __radd__ = __add__
    def __neg__(self):
        return Interval(-self.upper, -self.lower)
    def __sub__(self, other):
        return self + (-self.coerce(other))
    def __rsub__(self, other):
        return self.coerce(other) - self
    def __mul__(self, other):
        other = self.coerce(other)
        products = [self.lower * other.lower, self.lower * other.upper,
                    self.upper * other.lower, self.upper * other.upper]
        return Interval(min(products), max(products))
    __rmul__ = __mul__
    def reciprocal(self):
        assert self.lower > 0 or self.upper < 0
        return Interval(1 / self.upper, 1 / self.lower)
    def __truediv__(self, other):
        return self * self.coerce(other).reciprocal()
    def __rtruediv__(self, other):
        return self.coerce(other) / self
    def square(self):
        if self.lower <= 0 <= self.upper:
            return Interval(0, max(self.lower**2, self.upper**2))
        squares = [self.lower**2, self.upper**2]
        return Interval(min(squares), max(squares))
    def sqrt(self, digits=80):
        assert self.lower >= 0
        scale = 10**digits
        def floor_scaled_sqrt(value):
            return isqrt((value.numerator * scale * scale) // value.denominator)
        lower = Fraction(floor_scaled_sqrt(self.lower), scale)
        upper = Fraction(floor_scaled_sqrt(self.upper) + 1, scale)
        if lower**2 == self.lower == self.upper:
            upper = lower
        return Interval(lower, upper)
    def log(self, terms=100):
        assert self.lower > 0
        return Interval(log_point(self.lower, terms).lower,
                        log_point(self.upper, terms).upper)
    def width(self):
        return self.upper - self.lower

def log_series(z, terms=100):
    assert 0 <= z <= Fraction(1, 3)
    total = Fraction(0)
    power = z
    for index in range(terms):
        total += power / (2 * index + 1)
        power *= z * z
    return Interval(total, total + power / ((2 * terms + 1) * (1 - z * z)))

LOG_TWO = 2 * log_series(Fraction(1, 3))

def log_point(value, terms=100):
    assert value > 0
    reduced = value
    exponent = 0
    while reduced >= 2:
        reduced /= 2
        exponent += 1
    while reduced < 1:
        reduced *= 2
        exponent -= 1
    z = (reduced - 1) / (reduced + 1)
    log_two = LOG_TWO if terms == 100 else 2 * log_series(Fraction(1, 3), terms)
    return exponent * log_two + 2 * log_series(z, terms)

def derivatives(x, b):
    one_minus_x = 1 - x
    first = b - 1 / x + 1 / one_minus_x
    second = 1 / x.square() + 1 / one_minus_x.square()
    return first, second

def newton_step(x, b):
    first, second = derivatives(x, b)
    direction = -first / second
    decrement = (first.square() / second).sqrt()
    return x + direction / (1 + decrement), decrement

def decrease(x, next_x, b):
    ratio = next_x * (1 - next_x) / (x * (1 - x))
    return ratio.log() + b * (x - next_x)

def main():
    # Algebraic SC identity: (a^2+c^2)^3 - (c^3-a^3)^2 = a^2 c^2 (3a^2+2ac+3c^2)
    from sympy import symbols, simplify, expand
    a, c = symbols('a c', positive=True)
    lhs = (a**2 + c**2)**3 - (c**3 - a**3)**2
    rhs = a**2 * c**2 * (3*a**2 + 2*a*c + 3*c**2)
    assert simplify(expand(lhs - rhs)) == 0
    print("SC identity OK")

    b = Interval(4)
    x0 = Interval(Fraction(4, 5))
    x1, lambda0 = newton_step(x0, b)
    x2, lambda1 = newton_step(x1, b)
    delta0 = decrease(x0, x1, b)
    delta1 = decrease(x1, x2, b)
    print("x1", float(x1.lower), float(x1.upper))
    print("lam0", float(lambda0.lower), float(lambda0.upper))
    print("x2", float(x2.lower), float(x2.upper))
    print("lam1", float(lambda1.lower), float(lambda1.upper))
    print("d0", float(delta0.lower), float(delta0.upper))
    print("d1", float(delta1.lower), float(delta1.upper))
    margin = delta1.lower - delta0.upper
    print("margin", float(margin))
    assert 0 < x2.lower and x2.upper < x1.lower and x1.upper < x0.lower
    assert x0.lower == x0.upper == Fraction(4, 5)
    for value in (x1, lambda0, x2, lambda1, delta0, delta1):
        assert value.width() < Fraction(1, 10**60)
    assert margin >= Fraction(89757298328142057284909885818, 10**30)
    # Claimed 30-digit windows contain our floats
    assert 0.683467558716543302161687895382 <= float(x1.lower)
    assert float(x1.upper) <= 0.683467558716543302161687895383 + 1e-28
    assert float(delta0.upper) < float(delta1.lower)
    # Exact lambda0 formula
    import mpmath as mp
    mp.mp.dps = 80
    lam0_exact = mp.mpf(31) / (5 * mp.sqrt(17))
    assert float(lambda0.lower) <= float(lam0_exact) <= float(lambda0.upper)
    x1_exact = (11747 - 961 * mp.sqrt(17)) / 11390
    assert float(x1.lower) <= float(x1_exact) <= float(x1.upper)
    print("PASS F016")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
