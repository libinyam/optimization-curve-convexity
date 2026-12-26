"""Exact check over a triangle, using integer Bernstein coefficient lower bounds."""

from pathlib import Path
from math import comb, lcm
import numpy as np
from sympy import Poly, symbols, Rational, ZZ


def polynomials(file, lo, hi):
    lines = Path(file).read_text().splitlines()
    k, t, n, D = lines[0].split()
    k, t = Rational(k), Rational(t)
    n, D = int(n), int(D)
    assert min(k, t, n, D) > 0 and len(lines) == n + 2
    u, v, r = symbols("u v r")
    co = {}
    for i, row in enumerate(lines[1:]):
        vals = list(map(int, row.split()))
        assert len(vals) == n + 1 - i
        for j, val in enumerate(vals):
            co[i, j, 0] = val
    P = Poly.from_dict(co, (u, v, r), domain=ZZ)

    def at(A, i):
        return A.eval({u: int(i == 1), v: int(i == 2), r: 0}) / D

    A = P.diff(u)
    B = P.diff(v)
    L = A.diff(u)
    M = A.diff(v)
    N = B.diff(v)
    assert at(A, 0) + t * at(L, 0) == 0
    assert at(B, 0) + t * (at(M, 0) - k * at(A, 0) / (1 + k)) == 0
    assert at(A, 1) == 0 and at(M, 1) == at(L, 1)
    assert at(A, 2) == at(B, 2) == 0
    margin = 2 * at(P, 1) - at(P, 0) - at(P, 2)
    dec = t * t * at(L, 0)
    print("margin", float(margin), "decrement", float(dec) ** 0.5, flush=True)
    assert margin > Rational(9, 10**6)
    assert Rational(lo) ** 2 < dec < Rational(hi) ** 2
    z = Poly(k.q + k.p - k.p * v, u, v, r, domain=ZZ)
    b = Poly(k.p * r, u, v, r, domain=ZZ)
    y = Poly(r, u, v, r, domain=ZZ)
    d1 = A + y * B
    d2 = L + 2 * y * M + y * y * N
    d3 = L.diff(u) + 3 * y * L.diff(v) + 3 * y * y * N.diff(u) + y**3 * N.diff(v)
    H = z * d2 - 2 * b * d1
    T = z * z * d3 - 6 * b * z * d2 + 6 * b * b * d1
    return 4 * z * H**3 - D * T**2


def coeffs(P):
    # u=s(1-v), 0<=s,v<=1.  r=+/- w/(1-w).
    n = max(i + j for i, j, k in P.monoms())
    assert P.degree(2) <= 6
    B = np.zeros((n + 1, n + 1, 7), dtype=object)
    for (i, j, k), v in P.terms():
        for l in range(i + 1):
            B[i, j + l, k] += int(v) * (-1) ** l * comb(i, l)
    C = lcm(*(comb(n, i) for i in range(n + 1)))
    change = np.array(
        [[comb(i, j) * (C // comb(n, j)) for j in range(n + 1)] for i in range(n + 1)],
        dtype=object,
    )
    for j in range(2):
        B = np.moveaxis(np.tensordot(change, B, axes=(1, j)), 0, j)
    B *= np.array([60 // comb(6, k) for k in range(7)], dtype=object)
    return B


def split(A, j):
    X = np.moveaxis(A, j, 0)
    n = len(X)
    L = np.empty_like(X)
    R = np.empty_like(X)
    for k in range(n):
        L[k] = X[0]
        R[n - 1 - k] = X[-1]
        if k < n - 1:
            X = (X[1:] + X[:-1]) >> 1
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


def prove(A, depth=0, box=((0.0, 1.0),) * 3):
    if A.min() > 0:
        return 1
    if depth >= 56 or A[:: A.shape[0] - 1, :: A.shape[1] - 1, ::6].min() <= 0:
        raise ArithmeticError(box, A.min())
    # Choose the split using second differences, only a speed heuristic.
    j = np.argmax(
        [
            np.max(np.abs(np.diff(A, 2, axis=k))) * (d - 1.0)
            for k, d in enumerate(A.shape)
        ]
    )
    L, R = split(A, j)
    a, b = box[j]
    m = (a + b) / 2
    return prove(L, depth + 1, box[:j] + ((a, m),) + box[j + 1 :]) + prove(
        R, depth + 1, box[:j] + ((m, b),) + box[j + 1 :]
    )


def main(file, lo, hi):
    B = coeffs(polynomials(file, lo, hi))
    den = max(abs(x) for x in B.flat)
    for sign in [1, -1]:
        mat = B * np.array([sign**i for i in range(7)], dtype=object)
        A = np.asarray((mat * (1 << 59)) // den, dtype=np.int64)
        print(sign, prove(A), "boxes verified", flush=True)


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "ray_certificates"
    main(folder / "triangle7.txt", ".860311", ".860312")
    main(folder / "triangle11.txt", ".852661", ".852662")
    main(folder / "triangle15.txt", ".851310", ".851311")
