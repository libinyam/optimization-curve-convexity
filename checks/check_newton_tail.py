#!/usr/bin/env python3
"""Checks for the newton-tail scalar certificate and a nonconvexity sample.

The quartic p(lambda) = 4 lambda^4 - 16 lambda^3 + 17 lambda^2 - 14 lambda + 3
is the polynomial reduction in newton-tail F002. The endpoint identities below
are the ones used to prove p > 0 on [0, 1/4].

The separable logarithm f(x, y) = x - log x + y - log y, started at (2, 1/10),
is the explicit strict increase recorded as background for the later projects.
It shows that the optimization curve need not be convex before the tail. The
comparison is an independent numerical check, not a newton-tail fact.
"""

from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 60


def D(x):
    return Decimal(x)


def check_quartic():
    def p(lam):
        return (
            4 * lam**4
            - 16 * lam**3
            + 17 * lam**2
            - 14 * lam
            + 3
        )

    def p_prime(lam):
        return 16 * lam**3 - 48 * lam**2 + 34 * lam - 14

    def p_second(lam):
        return 48 * (1 - lam) ** 2 - 14

    quarter = Fraction(1, 4)
    assert p(quarter) == Fraction(21, 64)
    assert p_prime(quarter) == Fraction(-33, 4)
    assert p_second(quarter) == 13
    assert p_second(Fraction(0)) > p_second(quarter)
    # p'' decreases on [0, 1/4], so its minimum is the endpoint value 13.
    assert p(Fraction(0)) == 3
    assert p(Fraction(0)) > p(quarter) > 0


def g_prime(x, y, dx, dy, t):
    xx = x + t * dx
    yy = y + t * dy
    if xx <= 0 or yy <= 0:
        raise AssertionError("line point left the positive orthant")
    return dx * (1 - 1 / xx) + dy * (1 - 1 / yy)


def separable_step(x, y):
    dx = x * (1 - x)
    dy = y * (1 - y)
    assert g_prime(x, y, dx, dy, D(0)) < 0
    caps = []
    for value, direction in ((x, dx), (y, dy)):
        if direction < 0:
            caps.append(value / (-direction))
    right = min(caps) * (1 - D("1e-18")) if caps else D(2)
    # If both directions are positive the ray is unbounded; the derivative
    # still changes sign because each coordinate is pulled toward 1.
    if not caps:
        right = D(2)
        while g_prime(x, y, dx, dy, right) <= 0:
            right *= 2
    else:
        assert g_prime(x, y, dx, dy, right) > 0
    left = D(0)
    for _ in range(180):
        mid = (left + right) / 2
        if g_prime(x, y, dx, dy, mid) < 0:
            left = mid
        else:
            right = mid
    t = (left + right) / 2
    return x + t * dx, y + t * dy


def h(u):
    return u - u.ln()


def check_separable_sample():
    points = [(D(2), D("0.1"))]
    for _ in range(3):
        points.append(separable_step(*points[-1]))
    values = [h(x) + h(y) for x, y in points]
    deltas = [values[k] - values[k + 1] for k in range(3)]
    assert D("0.661494") < deltas[0] < D("0.661495")
    assert D("0.907354") < deltas[1] < D("0.907355")
    assert deltas[0] < deltas[1]
    assert deltas[1] > deltas[2]
    return deltas


def main():
    check_quartic()
    deltas = check_separable_sample()
    print("newton-tail scalar and separable-log sample checks passed.")
    print("delta0, delta1, delta2 =", deltas)


if __name__ == "__main__":
    main()
