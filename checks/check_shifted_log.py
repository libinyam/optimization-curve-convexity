"""Exact arithmetic for the shifted logarithm on an open convex domain."""

from fractions import Fraction as Q
from check_exact_witness import Box, log_lower

k, c, d = map(Q, ["0.47828", "0.106525137", "1.117864620"])
one = Q(1)


def data(x, y):
    r = x * y + k
    X, Y = c - y / r, d - x / r
    h, b, j = y**2 / r**2, -k / r**2, x**2 / r**2
    return X, Y, h, b, j


def direction(x, y):
    X, Y, h, b, j = data(x, y)
    det = h * j - b * b
    return (b * Y - j * X) / det, (b * X - h * Y) / det


def lower(z):
    return log_lower(Q((z * 10**15) // 1, 10**15))


def verify():
    X, Y, *_ = data(one, one)
    u, v = direction(one, one)
    assert Q(".88915") ** 2 < -X * u - Y * v < Q(".88916") ** 2

    def sign(t):
        x, y = 1 + t * u, 1 + t * v
        assert min(x, y) > 0 and x * y > 2 * k
        X, Y, *_ = data(x, y)
        return X * u + Y * v

    step = Box("1.18255676", "1.18255681")
    assert sign(step.lo) < 0 < sign(step.hi)
    x, y = one + step * u, one + step * v
    assert min(x.lo, y.lo) > 0 and (x * y).lo > 2 * k
    r, s = direction(x, y)
    a, b = x + Q("1.245067") * r, y + Q("1.245067") * s
    assert min(a.lo, b.lo) > 0 and (a * b).lo > 2 * k
    gap = (c * (2 * x - a - 1) + d * (2 * y - b - 1)).lo + lower(
        ((1 + k) * (a * b + k) / (x * y + k) ** 2).lo
    )
    assert gap > Q(1, 500000)
    assert lower((a * b + k).lo) > (c * a + d * b).hi
    # Boundary infimum is positive by AM-GM and log(3k)<3k-1.
    assert 3 * k > 1 and 8 * k * c * d > (3 * k - 1) ** 2
    print("Open shifted logarithm: violation > 2e-6 and a negative feasible value.")


if __name__ == "__main__":
    verify()
