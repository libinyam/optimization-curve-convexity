"""Rational verification of the explicit square-root/logarithm example."""

from fractions import Fraction as Q
from math import isqrt
from check_exact_witness import log_lower


def witness():
    theta = Q(".567744")
    B = theta * theta / 2 + Q(1, 10**9)
    A = B / (2 * theta - 1)
    R = A / theta
    k = 2 * A * (R - 1)
    h = R**2 - k
    assert R > h > 1 and k > 0 and 3 * R**2 - 4 * h * R + h > 0
    assert A == k / (2 * (R - 1)) and B == k * (R - h) / (2 * R * (R - 1) ** 2)
    K, J = (A + B) / 2, (B - A) / 2
    x = Q("1.788365")
    y = 1 / x
    u, v = x - 1, y - 1
    p, q = K * u + J * v, J * u + K * v
    H = p * u + q * v
    delta = A * (x + y - 2)
    c, d = A - 2 * delta * p / H, A - 2 * delta * q / H
    assert min(c, d) > 0 and c * u + d * v == -delta
    assert (c - A / x) * u + (d - A / y) * v == 0
    lam2 = 4 * delta * delta / H
    assert Q(".867502") ** 2 < lam2 < Q(".867503") ** 2
    # Hessian in relative coordinates equals [[K,J],[J,K]] at both points.
    b1, b2 = A - c * x, A - d * y
    s = Q("1.624124")
    X = x * (1 + s * (K * b1 - J * b2) / (K * K - J * J))
    Y = y * (1 + s * (K * b2 - J * b1) / (K * K - J * J))
    assert min(X, Y) > 0 and X * Y > 1
    scale = 10**14
    S = Q(isqrt(((k * X * Y + h) * scale**2) // 1), scale)
    assert S > R and S**2 <= k * X * Y + h
    arg = Q((((S - 1) / (R - 1)) * scale) // 1, scale)
    upper = R - S - log_lower(arg) + c * X + d * Y
    assert 4 * c * d > max(k, Q("1.8") ** 2) and upper < Q("1.6")
    margin = c + d - 2 * delta - upper
    assert margin > Q(6, 10**7)
    print(
        "Square-root/logarithm witness: 0.867502 < decrement < 0.867503, violation > 6e-7."
    )


if __name__ == "__main__":
    witness()
