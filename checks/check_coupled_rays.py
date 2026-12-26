"""Rational verification of the coupled-ray inequalities."""

from fractions import Fraction as Q
from math import comb, isqrt, lcm
from functools import lru_cache
from itertools import product
from pathlib import Path
import numpy as np
import sympy as sp

R = 10**12


def ceil(x, y):
    return -((-x) // y)


def z_bounds(n, top):
    assert (top * n).denominator == 1
    # z in units 1/(R*n), a=i/n, p in units 1/R
    z = 0
    out = [Q(0)]

    def trial(i, j):
        rad = isqrt((n * j) ** 2 + 4 * i * i * (n * n - i * i) * R * R) + 1
        return max(ceil(j, n - i), ceil(rad - i * j, n * n - i * i))

    for i in range(int(top * n), 0, -1):
        p = trial(i, z)
        while trial(i - 1, z + p) > p:
            p = trial(i - 1, z + p)
        for a, v in [(i, z), (i - 1, z + p)]:
            assert (n - a) * p >= v and (n * p) ** 2 >= (2 * a * R) ** 2 + (
                v - a * p
            ) ** 2
        z += p
        out.append(Q(z, n * R))
    return out[::-1]


@lru_cache(None)
def log_hi(x):
    # log(x) for x>=1
    assert x >= 1
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    if k:  # reduce log 2 separately
        base = log_small(Q(2))
    else:
        base = 0
    return Q(ceil_frac((k * base + log_small(x)) * R), R)


@lru_cache(None)
def log_small(x):
    z = (x - 1) / (x + 1)
    return 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(16)) + 2 * z**33 / (
        33 * (1 - z * z)
    )


def ceil_frac(x):
    return ceil(x.numerator, x.denominator)


def tangent(t):
    # phi(t) >= x - (1-t)*log(1/(1-x))
    x = Q(min(511, round(512 * t)), 512)
    return x, log_hi(1 / (1 - x))


def bound_dot(a, z, lo, hi):
    # max of a*x+z*y over the specified angular interval
    def fg(p):
        return (2 * a * p + z * (1 - p * p)) / (1 + p * p), a * (1 - p * p) - 2 * z * p

    f0, g0 = fg(lo)
    f1, g1 = fg(hi)
    if g0 < 0:
        return f0
    if g1 >= 0:
        return f1
    v = (a * a + z * z) * R * R
    return Q(isqrt(v.numerator // v.denominator) + 1, R)


def prune(box, zs, minv, initial=False):
    (a, b), (t, u), (lo, hi) = box
    z = Q(0) if initial else zs[int(a * 16000)]
    g = max(bound_dot(x, z, lo, hi) for x in [a, b])
    k = minv + a - log_hi(1 + a)
    v, L = tangent((t + u) / 2)
    return all(s * g - v + (1 - s) * (L - k) < 0 for s in (t, u))


def data(q, t, w, co, i, h, mode, m):
    # Degree bounds 2, 3, 8 after multiplying by (1+w^2)^4.
    a = h * (i + q)
    x, y = 2 * w / (1 + w * w), (1 - w * w) / (1 + w * w)
    c = [(1 - q) ** 2 / 2, Q(1, 2) + q - q * q, q * q / 2]
    r = [(q - 1) / h, (1 - 2 * q) / h, q / h]
    X = [sum(u * v for u, v in zip(c, col)) for col in zip(*co)]
    Y = [sum(u * v for u, v in zip(r, col)) for col in zip(*co)]
    g = X[-1]

    def scaled(Z):
        return (
            Z[0] * (1 - t)
            + t * (Z[1] * y + Z[2] * x)
            + t * t * (Z[3] * y * y + Z[4] * x * y + Z[5] * x * x)
        )

    F = scaled(X)
    A = scaled(Y)
    f = t * t * (X[3] * y * y + X[4] * x * y + X[5] * x * x)
    B = X[2] + t * (X[4] * y + 2 * X[5] * x) - x * f
    C = X[1] + t * (2 * X[3] * y + X[4] * x) - y * f
    vals = [
        (1 - t) * (mode * a - B) - A + g * t * t * x,
        B * x * t + g * t * t * x * x - a * A,
        -2 * B * y * t - 2 * g * t * t * x * y,
        C * y * t + g * t * t * y * y,
        F - a * x * t,
        m * (1 - t) - F,
        Q(1),
        1 - t,
    ]
    return [v * (1 + w * w) ** 4 for v in vals]


@lru_cache(None)
def inverse(n):
    mat = sp.Matrix(
        [
            [
                comb(n, j) * sp.Rational(i, n) ** j * sp.Rational(n - i, n) ** (n - j)
                for j in range(n + 1)
            ]
            for i in range(n + 1)
        ]
    )
    inv = mat.inv()
    d = lcm(*(int(x.q) for x in inv))
    return np.array(
        [[int(inv[i, j] * d) for j in range(n + 1)] for i in range(n + 1)], dtype=object
    )


def coefficients(co, i, h, mode, m, evaluate=data):
    grid = [
        evaluate(Q(k, 2), Q(j, 3), Q(l - 4, 4), co, i, h, mode, m)
        for k, j, l in product(range(3), range(4), range(9))
    ]
    den = lcm(*(v.denominator for row in grid for v in row))
    A = np.array(
        [[v.numerator * (den // v.denominator) for v in row] for row in grid],
        dtype=object,
    ).reshape(3, 4, 9, len(grid[0]))
    for j, n in enumerate([2, 3, 8]):
        A = np.moveaxis(np.tensordot(inverse(n), A, axes=(1, j)), 0, j)
    return A


def split(A, j):
    Y = np.moveaxis(A, j, 0)
    n = len(Y) - 1
    L = []
    R0 = []
    for k in range(n + 1):
        L.append(Y[0] * (1 << (n - k)))
        R0.append(Y[-1] * (1 << (n - k)))
        if k < n:
            Y = Y[1:] + Y[:-1]
    return np.moveaxis(np.array(L), 0, j), np.moveaxis(np.array(R0[::-1]), 0, j)


def OK(C, typ, box):
    if typ == "move":
        for r, u, b, c in C.reshape(-1, 4):
            if r < abs(u + c) or r * r < (u - c) ** 2 + b * b:
                return False
        return True
    if typ == "end":
        return C.min() > 0
    v, L = tangent(sum(box[1]) / 2)
    A = (
        C[:, :, :, 0] * v.denominator * L.denominator
        + C[:, :, :, 1] * v.numerator * L.denominator
        - C[:, :, :, 2] * L.numerator * v.denominator
    )
    return A.min() >= 0


def boxes(C, typ, box, zs, minv, bottom, level=0):
    if typ == "start" and box[0][1] < bottom:
        return 1
    if OK(C, typ, box) or prune(box, zs, minv, typ == "start"):
        return 1
    if level >= 40:
        print(typ, np.array(box, dtype=float))
        raise AssertionError("Unverified box")
    lengths = [float(v - u) * 2**j for (u, v), j in zip(box, [2, 0, 0])]
    j = lengths.index(max(lengths))
    a, b = box[j]
    m = (a + b) / 2
    count = 0
    for A, I in zip(split(C, j), [(a, m), (m, b)]):
        count += boxes(
            A, typ, box[:j] + [I] + box[j + 1 :], zs, minv, bottom, level + 1
        )
    return count


def run(file, mode, bottom, top, m, minv, *, orthogonal):
    lower = bottom - log_hi(1 + bottom)
    if file.name == "after_cost.txt":
        # Only failures are being excluded, after proving their 0.31 cost.
        assert mode == 2 and m == 0 and bottom >= Q(".84") and top <= Q(".88")
        lower = max(lower, Q(".31"))
    assert (mode - 1) * lower + m >= minv
    rows = [list(map(Q, line.split())) for line in Path(file).read_text().splitlines()]
    n = len(rows) - 2
    assert all(len(row) == 7 for row in rows)
    assert 0 <= rows[0][-1] <= rows[-1][-1] <= 1
    assert all(x[-1] <= y[-1] for x, y in zip(rows, rows[1:]))
    h = top / n
    zs = z_bounds(16000, top)
    total = 0
    for i in range(n):
        A = coefficients(rows[i : i + 3], i, h, mode, m)
        box = [(h * i, h * (i + 1)), (Q(0), Q(1)), (Q(-1), Q(1))]
        if i == 0:
            C = A[0:1, :, :, 5:6]
            sub = [(Q(0), Q(0))] + box[1:]
            if orthogonal:
                C = split(C, 2)[0][:, :, -1:, :]
                sub[2] = (Q(0), Q(0))
            total += boxes(C, "end", sub, zs, minv, bottom)
        total += boxes(A[:, :, :, [4, 6, 7]], "start", box, zs, minv, bottom)
        total += boxes(A[:, :, :, :4], "move", box, zs, minv, bottom)

    return total


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "ray_certificates"
    # Table, k, lambda interval, additive offset, pruning bound, endpoint restriction.
    for name, k, lo, hi, m, b, orthogonal in [
        ("orthogonal", "2", ".8", ".843", "0", ".212", True),
        ("residual", "1", ".8", ".868", ".59", ".59", False),
        ("cost_low", "3.5", ".84", ".88", "-.465", ".11", True),
        ("cost_high", "4", ".88", ".891", "-.62", ".125", True),
        ("after_cost", "2", ".843", ".844", "0", ".31", True),
        ("halving", "2", ".8", ".825", "0", ".212", False),
        ("cap", "1", ".8", ".825", ".446", ".446", False),
    ]:
        if name == "cap":
            assert Q(m) < 2 * (Q(hi) - log_hi(1 + Q(hi)))
        if Q(k) > 2:
            assert Q(m) == (2 - Q(k)) * Q(".31")
        count = run(
            folder / (name + ".txt"), *map(Q, [k, lo, hi, m, b]), orthogonal=orthogonal
        )
        print(name, count, "Bernstein boxes certified", flush=True)
