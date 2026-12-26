"""Check the separated potential identities and enclose the progress constant."""

from fractions import Fraction as Q
from math import isqrt
from sympy import symbols, cancel, diff

from check_exact_witness import log_lower


def identities():
    a = symbols("a", positive=True)
    w = a**2
    z = (1 - w) ** Q(1, 2)
    den = (1 - w) * (1 + 4 * w)
    h = a * (1 + w - 4 * w**2) / den
    p = w * (4 * w - 1) / (z * (1 + 4 * w))
    assert cancel((a - h) ** 2 - (a * h + z * p) ** 2 - 4 * w * p**2) == 0
    assert cancel(h + a * p / z - a / den) == 0
    assert h.subs(a, Q(1, 2)) == Q(1, 3) and p.subs(a, Q(1, 2)) == 0
    x = symbols("x")
    assert (
        cancel(
            diff(x * (4 * x - 1) / (1 + 4 * x), x)
            - (16 * x * x + 8 * x - 1) / (1 + 4 * x) ** 2
        )
        == 0
    )
    ratio = (1 + 4 * w) / (1 - w)
    assert cancel(diff(ratio, a) / ratio - 10 * a / den) == 0


def sqrt_lo(q):
    d = 10**14
    return Q(isqrt(q.numerator * d * d // q.denominator), d)


def bracket():
    step = Q(1, 10**14)
    w = (1 + sqrt_lo(Q(17))) / 8
    W = w + step
    assert 4 * w * w - w - 1 < 0 < 4 * W * W - W - 1
    z = sqrt_lo(1 - W)
    Z = sqrt_lo(1 - w) + step
    assert 0 < z < Z < 1
    n = 65536

    def integral(t, offset):
        # Decreasing integrand, one-sided rational bounds on all ordinates.
        d = (t.denominator * n) ** 2
        total = 0
        for i in range(offset, n + offset):
            j = (t.numerator * i) ** 2
            total += isqrt(((d - j) * 10**28) // (4 * d - 3 * j))
        return t * Q(total, n * 10**14)

    def ratio(x):
        return 3 * (1 + 4 * x) / (8 * (1 - x))

    lo = Q(1, 2) + log_lower(Q(2, 3)) + log_lower(ratio(w)) / 10 + integral(z, 1)
    hi = (
        Q(1, 2)
        - log_lower(Q(3, 2))
        - log_lower(1 / ratio(W)) / 10
        + integral(Z, 0)
        + step
    )
    assert Q(".520086") < lo < hi < Q(".520087")
    print("Progress identities and 0.520086 < C < 0.520087 certified.")


if __name__ == "__main__":
    identities()
    bracket()
