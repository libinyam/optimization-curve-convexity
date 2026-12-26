"""Independent algebra checks. Finite examples supplement the general proofs."""

from fractions import Fraction as Q
from pathlib import Path
from math import comb
import sympy as sp


def slices():
    # A noncommuting symmetric pair, exact Hadamard slack and mixed Hessian.
    s, t, a, b, c, d, e = sp.symbols("s t a b c d e", real=True)
    A = sp.diag(a, b)
    B = sp.Matrix([[c, d], [d, e]])
    M = sp.eye(2) + s * A + t * B
    assert sp.expand(M[0, 0] * M[1, 1] - M.det() - t * t * d * d) == 0
    f = -sp.log(M.det())
    for var, matrix in ((s, A), (t, B)):
        value = sp.diff(f, s, var).subs({s: 0, t: 0})
        assert sp.expand(value - sp.trace(A * matrix)) == 0
    # A scalar may be maximized at the endpoint of its comparator segment.
    # Check the centering identity with a generic affine pullback.
    U = sp.Matrix([[1, 2], [-2, 1], [3, 1]])
    C = sp.diag(2, 3, 5)
    x, y, h, j = sp.symbols("x y h j")
    g = sp.Matrix([x, y])
    H = U.T * C * U
    D = -H.inv() * g
    W = sp.Matrix([h, j])
    assert sp.expand((U * D).dot(C * U * W) + g.dot(W)) == 0


def line_jet(data, x, y, xi, eta):
    # Direct univariate Taylor coefficients of f(x+s*xi,y+s*eta).
    # This never forms the transformed derivative polynomials.
    k, D, terms = data
    result = [Q(0)] * 4
    for i, j, c in terms:
        q = i + j
        factor = Q(c, D) * (1 + k) ** j / (1 + k * y) ** q
        for l in range(min(3, i) + 1):
            left = comb(i, l) * (x - y) ** (i - l) * (xi - eta) ** l
            for m in range(min(3 - l, j) + 1):
                coeff = factor * left * comb(j, m) * y ** (j - m) * eta**m
                for r in range(4 - l - m):
                    if r and not q:
                        continue
                    rn = comb(q + r - 1, r) if r else 1
                    result[l + m + r] += coeff * rn * (-k * eta / (1 + k * y)) ** r
    return result


def triangle(path):
    lines = path.read_text().splitlines()
    k, t, n, D = lines[0].split()
    k, t, n, D = Q(k), Q(t), int(n), int(D)
    terms = [
        (i, j, int(c))
        for i, row in enumerate(lines[1:])
        for j, c in enumerate(row.split())
    ]
    assert len(terms) == (n + 1) * (n + 2) // 2
    points = [(0, 0), (1, 0), (1, 1), (Q(1, 2), Q(1, 3)), (Q(3, 5), 0)]
    grad = []
    hess = []
    vals = []
    for x, y in points:
        X, Y, W = [line_jet((k, D, terms), x, y, *h) for h in [(1, 0), (0, 1), (1, 1)]]
        vals.append(X[0])
        grad.append((X[1], Y[1]))
        hess.append((2 * X[2], W[2] - X[2] - Y[2], 2 * Y[2]))
        for jet in (X, Y, W):
            assert jet[2] > 0 and 9 * jet[3] ** 2 < (2 * jet[2]) ** 3
    assert grad[0][0] == -t * hess[0][0] and grad[0][1] == -t * hess[0][1]
    assert grad[1][0] == 0 and grad[1][1] < 0 and hess[1][1] == 0
    assert grad[2] == (0, 0)
    assert 2 * vals[1] - vals[0] - vals[2] > Q(9, 10**6)
    print(
        path.stem,
        "direct squared decrement",
        t * t * hess[0][0],
        "gap",
        2 * vals[1] - vals[0] - vals[2],
    )


if __name__ == "__main__":
    slices()
    print("Mixed Hessian, determinant slack and centering identities verified")
    for file in sorted(
        (Path(__file__).resolve().parent / "ray_certificates").glob("triangle*.txt")
    ):
        triangle(file)
