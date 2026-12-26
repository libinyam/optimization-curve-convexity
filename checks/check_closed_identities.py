"""Supplementary exact algebra cross-checks, separate from the global sign tests."""

from fractions import Fraction as Q
from pathlib import Path
from math import lcm, comb
from unittest.mock import patch

import sympy as S
import numpy as np

import check_closed_extension as ce
import check_closed_rays as cr
import check_coupled_rays as rays


def evaluate(poly, x, y):
    if not poly:
        return Q(0)
    m, n = map(int, poly.degrees())

    def homogeneous(a, d):
        return [a.numerator**j * a.denominator ** (d - j) for j in range(d + 1)]

    X, Y = homogeneous(x, m), homogeneous(y, n)
    return Q(
        sum(int(c) * X[int(i)] * Y[int(j)] for (i, j), c in poly.to_dict().items()),
        x.denominator**m * y.denominator**n,
    )


def extension():
    x, y, b, h = S.symbols("x y b h")
    # Integrate the boundary data, independently of the coefficient dictionary.
    P = -924 * x**18 * (1 - x)
    for lower in [1, 0, 0]:
        P = S.integrate(P, (x, lower, x))
    outer = 11 * x / 5 - 1
    assert all((P - outer).diff(x, n).subs(x, 1) == 0 for n in range(4))
    for mixed in [False, True]:
        F = x * y + S.Rational(25, 66) * P * (outer if mixed else P).subs(x, y)
        den = lcm(*(int(c.q) for c in S.Poly(F, x, y).coeffs()))
        det, coeffs = ce.forms(mixed)
        for X, Y in [(Q(1), Q(1)), (Q(1, 2), Q(3) if mixed else Q(1, 3))]:
            Z = 1 / Y if mixed else Y
            line = F.subs({x: X * (1 + h), y: Y * (1 + b * h)})
            scale = den * line.subs(h, 0) / (X * Y)
            # Differentiate the log directly, with b still indeterminate.
            H = (-S.log(line)).diff(h, 2).subs(h, 0) * scale**2
            T = (-S.log(line)).diff(h, 3).subs(h, 0) * scale**3
            h2, h1, h0 = S.Poly(H, b).all_coeffs()
            assert 4 * h2 * h0 - h1 * h1 == evaluate(det, X, Z)
            sextic = S.Poly(4 * H**3 - T**2, b)
            assert [sextic.nth(i) for i in range(7)] == [
                evaluate(c, X, Z) for c in coeffs
            ]
    print("Independent logarithmic derivatives agree at patch samples and seam.")


def transport():
    a, b, c, u, z, U, V, q, alpha, mu, v, C, J, R = S.symbols(
        "a b c u z U V q alpha mu v C J R"
    )
    A = S.Matrix([[u, b], [b, c]])
    W = S.Matrix([[-u, -2 * b], [0, -c]])
    assert 2 * A + W.T + W == S.zeros(2)
    change = S.Matrix([1, 0]) + W.T * S.Matrix([-a, z])
    h = S.Matrix([U, -V])
    dh = S.Matrix([-1, 0]) + (W.T + 2 * A) * h
    assert S.expand(change[1] * V - z * dh[1] - 2 * a * b * V) == 0
    assert (
        S.expand(
            J
            - 2 * q
            + (2 - mu * v) * q
            + mu * (q + C - alpha * a) * V
            - (J + mu * ((C - alpha * a) * V + q * (V - v)))
        )
        == 0
    )
    # Y-X1 = U1 e1 - V1 w1.  No assumption on U1 in the projection.
    U1, V1, r, l, al, be = S.symbols("U1 V1 r l al be")
    w1 = S.Matrix([(l + r * U1 - U) / V1, V / V1])
    M = S.Matrix.hstack(S.Matrix([r, 0]), w1)
    assert S.cancel((M.inv() * S.Matrix([al - l, be]))[1] - be * V1 / V) == 0
    L = S.symbols("L:6")
    d = S.symbols("d:6")
    f = (
        L[0]
        + L[1] * V
        + L[2] * U
        + (L[3] * V**2 + L[4] * U * V + L[5] * U**2) / (1 + R)
    )
    df = (
        f.subs(dict(zip(L, d))) * (-1 - u * a)
        + (f.diff(U) + f.diff(R) * U / R) * dh[0]
        - (f.diff(V) + f.diff(R) * V / R) * dh[1]
    )

    class End(Exception):
        pass

    def capture(co, j, h0, mode, m, closed):
        h0 = Q(1, 2)
        j = 1
        gamma = Q(1, 3)
        rows = [[x + e * y / 4 for x, y in zip(L, d)] + [gamma] for e in [-1, 1, 3]]
        for w, t in [(Q(-2, 5), Q(7, 9)), (Q(0), Q(1, 2)), (Q(4, 7), Q(3, 8))]:
            T = t / (1 - t)
            X = T * 2 * w / (1 + w * w)
            Y = T * (1 - w * w) / (1 + w * w)
            T0 = {R: T, U: X, V: Y, a: h0, z: 0}
            state = closed(Q(0), t / tmax, w, rows, j, h0, mode, m)
            factor = (1 + w * w) ** 4 * (1 - t)
            motion = (
                df
                + (2 - mm * vv) * a
                + gamma * (U * R + (h.T * A * h)[0]) / (1 + R)
                + mm * Q(".39") * (change[1] * V - z * dh[1])
            ).subs(T0)
            assert (
                S.cancel(
                    factor * motion
                    - (state[0] + state[1] * u + state[2] * b + state[3] * c)
                )
                == 0
            )
            assert (
                S.cancel(
                    factor * ((mm * Q(".39") * Q(".27") * V - f).subs(T0)) - state[5]
                )
                == 0
            )
            for index, cost in [(4, lo), (8, hi)]:
                starts = (
                    f
                    - a * U
                    - mm * ((Q(".27843") - Q(".37") * a) * V + cost * (V - vv))
                ).subs(T0)
                assert S.cancel(factor * starts - state[index]) == 0
        raise End

    root = Path(__file__).resolve().parent / "ray_certificates"
    for name, top, bottom, lo, hi, mm, vv, orthogonal in [
        ("band2", ".87", ".86", ".39", ".41", ".64", "1.15", True),
        ("half8", ".891", ".825", ".27", ".295", ".55", "-1.81", False),
        ("half3", ".83", ".825", ".35", ".37", ".415", "1.27", False),
    ]:
        top, bottom, lo, hi, mm, vv = map(Q, [top, bottom, lo, hi, mm, vv])
        tmax = Q(1) if orthogonal else 1 - (1 - top) ** 2
        with patch.object(cr, "coefficients", capture):
            try:
                cr.one(
                    root / (name + ".txt"),
                    top,
                    lo,
                    hi,
                    mm,
                    vv,
                    bottom=bottom,
                    orthogonal=orthogonal,
                )
            except End:
                print(name, "frame, projection, motion and endpoint samples agree.")
            else:
                raise AssertionError("Transport test was not called")


def interpolation():
    # Recover original values by evaluating the tensor basis away from the grid.
    path = Path(__file__).resolve().parent / "ray_certificates/band2.txt"
    rows = [list(map(Q, line.split())) for line in path.read_text().splitlines()]

    def grid(A, point):
        for t in point:
            n = len(A) - 1
            A = sum(comb(n, j) * t**j * (1 - t) ** (n - j) * a for j, a in enumerate(A))
        return A

    for i in [0, 8, 17]:
        args = (rows[i : i + 3], i, Q(".87") / 18, Q(2), Q(0))
        A = rays.coefficients(*args)
        for s, t, w in [
            (Q(0), Q(0), Q(0)),
            (Q(1), Q(1), Q(1)),
            (Q(1, 7), Q(2, 5), Q(5, 9)),
        ]:
            ref = rays.data(s, t, 2 * w - 1, *args)
            val = grid(A, [s, t, w])
            assert val[6] > 0 and all(
                u * val[6] == v * ref[6] for u, v in zip(ref, val)
            )
            for j, point in enumerate([s, t, w]):
                for side in [0, 1]:
                    x = [s, t, w]
                    x[j] = (point + side) / 2
                    b = grid(rays.split(A, j)[side], [s, t, w])
                    assert np.array_equal(b, 2 ** (A.shape[j] - 1) * grid(A, x))
        end = rays.split(A, 2)[0][:, :, -1, :]
        assert np.array_equal(grid(end, [s, t]), 256 * grid(A, [s, t, Q(1, 2)]))
    print("Tensor interpolation, both halves and zero-angle extraction agree.")


if __name__ == "__main__":
    extension()
    transport()
    interpolation()
