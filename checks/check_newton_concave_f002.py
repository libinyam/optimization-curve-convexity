#!/usr/bin/env python3
"""High-precision check of newton-concave F002.

Recomputes the first three exact-line-search Newton decreases of
f(x) = sum_i (a_i x_i - log x_i) on (0, infinity)^3, with
a = (1600, 1/25000, 32) and z0 = (17/10000, 3/4, 23/500).
The published rational brackets and decrease enclosures are from
proofs/newton/concave/F002-208761b7fc65b020.md.
"""

from decimal import Decimal, getcontext

getcontext().prec = 80


def D(x):
    return Decimal(x)


A = (D(1600), D(1) / D(25000), D(32))
Z0 = (D(17) / D(10000), D(3) / D(4), D(23) / D(500))
MINIMIZER = (D(1) / D(1600), D(25000), D(1) / D(32))

BRACKETS = (
    (D("0.399767631556"), D("0.399767631557")),
    (D("2.973192"), D("2.973193")),
    (D("2.50268"), D("2.50270")),
)
ENCLOSURES = (
    (D("1.11173337"), D("1.11173338")),
    (D("1.19718056"), D("1.19718175")),
    (D("1.28611926"), D("1.28615442")),
)


def newton_direction(z):
    return tuple(z[i] - A[i] * z[i] * z[i] for i in range(3))


def g_prime(z, d, t):
    total = D(0)
    for i in range(3):
        zi = z[i] + t * d[i]
        if zi <= 0:
            raise AssertionError("line point left the positive orthant")
        total += d[i] * (A[i] - D(1) / zi)
    return total


def f_value(z):
    total = D(0)
    for i in range(3):
        total += A[i] * z[i] - z[i].ln()
    return total


def bisect(z, d, left, right):
    gl = g_prime(z, d, left)
    gr = g_prime(z, d, right)
    if not (gl < 0 < gr):
        raise AssertionError(f"bracket sign failure: {gl}, {gr}")
    for _ in range(200):
        mid = (left + right) / 2
        if g_prime(z, d, mid) < 0:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def main():
    grad_min = newton_direction(MINIMIZER)
    assert all(abs(component) < D("1e-60") for component in grad_min)

    z = Z0
    decreases = []
    steps = []
    for k in range(3):
        d = newton_direction(z)
        assert g_prime(z, d, D(0)) < 0
        left, right = BRACKETS[k]
        t = bisect(z, d, left, right)
        assert left < t < right
        nxt = tuple(z[i] + t * d[i] for i in range(3))
        delta = f_value(z) - f_value(nxt)
        lo, hi = ENCLOSURES[k]
        assert lo <= delta <= hi
        decreases.append(delta)
        steps.append(t)
        z = nxt

    assert ENCLOSURES[0][1] < ENCLOSURES[1][0]
    assert ENCLOSURES[1][1] < ENCLOSURES[2][0]
    assert decreases[0] < decreases[1] < decreases[2]

    print("newton-concave F002 checks passed.")
    for k, (delta, t) in enumerate(zip(decreases, steps)):
        print(f"delta_{k} = {delta}")
        print(f"t_{k} = {t}")


if __name__ == "__main__":
    main()
