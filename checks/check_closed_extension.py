"""Exact test of the closed extension. Requires python-flint and assertions."""

from fractions import Fraction as Q
from math import comb, prod, lcm
from flint import fmpz_mpoly_ctx, fmpz_poly
from check_exact_witness import Box, log_lower

ctx = fmpz_mpoly_ctx.get(("x", "y"))
ctx3 = fmpz_mpoly_ctx.get(("x", "y", "b"))


def extension_data(m):
    u = Q(2 * (m + 4), m + 2)
    t = 1 / (u * (u - 1))
    s = 1 / (2 * u - 1)
    eta = t / (1 + t * u * (u - 1)) ** 2
    scale = 2 * (m + 3) * (m + 4)
    inner = {
        1: Q(scale, 2 * (m + 1) * (m + 2)),
        m + 2: -Q(scale, (m + 1) * (m + 2) * (m + 3)),
        m + 3: Q(scale, (m + 2) * (m + 3) * (m + 4)),
    }
    outer = {0: u, -1: Q(-1)}
    return u, t, s, eta, scale, inner, outer


def falling(a, r):
    return prod(range(a + 1 - r, a + 1))


def formulas(m=18):
    u, t, s, eta, scale, inner, outer = extension_data(m)
    for r in range(4):

        def at_one(piece):
            return sum(v * falling(j + 1, r) for j, v in piece.items())

        assert at_one(inner) == at_one(outer)
    assert inner[m + 2] * falling(m + 3, 3) == -scale
    assert inner[m + 3] * falling(m + 4, 3) == scale
    assert t > 0 and u > 1 and s == t * u / (1 + t * u**2)
    assert eta == t / (1 + t * u * u) ** 2 / (1 - s) ** 2
    if m == 18:
        assert (u, t, eta) == (Q(11, 5), Q(25, 66), Q(25, 264))
    assert 2 * eta < 1


def forms(mixed, m=18):
    _, t, _, _, _, inner, outer = extension_data(m)
    return extension_forms(t, inner, outer if mixed else inner)


def extension_forms(t, inner, vertical):
    """Hessian determinant and cubic inequality for two polynomial profiles."""
    # Optional reciprocal only AFTER differentiating. A monomial x^(i+1)y^(j+1)
    # contributes falling factorials along (x, b*y), then is divided by xy.
    co = {(0, 0): Q(1)}
    for i, v in inner.items():
        for j, w in vertical.items():
            co[i, j] = t * v * w
    den = lcm(*(c.denominator for c in co.values()))

    def jet(n):
        return ctx3.from_dict(
            {
                (i, abs(j), r): int(c * den)
                * comb(n, r)
                * falling(i + 1, n - r)
                * falling(j + 1, r)
                for (i, j), c in co.items()
                for r in range(n + 1)
            }
        )

    F, D, L, T = map(jet, range(4))
    H = D * D - F * L
    R = -2 * D**3 + 3 * D * L * F - F**2 * T

    def terms(p, n):
        assert p.degrees()[2] <= n
        rows = [{} for _ in range(n + 1)]
        for (a, b, j), v in p.to_dict().items():
            rows[int(j)][int(a), int(b)] = int(v)
        return [ctx.from_dict(row) for row in rows]

    h0, h1, h2 = terms(H, 2)
    return 4 * h0 * h2 - h1 * h1, terms(4 * H**3 - R**2, 6)


shift = fmpz_poly([1, 1])


def certify(c, strict=False):
    # In each variable reverse to full degree, then Taylor shift by 1.
    # Coefficients are the Bernstein coefficients times positive binomials
    # in reverse order. No floating-point operations are used.
    if not c:
        assert not strict
        return
    a, b = map(int, c.degrees())
    Z = [[0] * (b + 1) for _ in range(a + 1)]
    for (i, j), v in c.to_dict().items():
        Z[int(i)][int(j)] = int(v)
    for n in (b, a):

        def convert(row):
            assert len(row) == n + 1
            p = fmpz_poly(list(row[::-1]))(shift)
            return [int(p[j]) for j in range(n + 1)]

        Z = list(zip(*(convert(row) for row in Z)))
    assert min(map(min, Z)) >= int(strict)


def nonnegative(C, mixed, test=certify):
    for j, c in enumerate(C):
        if j != 3 or not mixed:
            test((-1) ** j * c)
    if mixed:
        assert not C[5] and not C[6]
        test(4 * C[2] * C[4] - C[3] ** 2)
        test(4 * C[0] * C[2] - C[1] ** 2)
    for co in (C, C[::-1]):
        c0, c1, c2, c3, c4, c5, c6 = co
        assert c2
        test(6 * c4 + c5)
        if c0:
            test(6 * c2 + 5 * c3)
            test(4 * c0 * (4 * c2**2 - 5 * c3 * c1) - 4 * c1**2 * c2)
        else:
            assert not c1
            test(6 * c2 + c3)
        # Substitute b=(1/6+r)/(1+r) with r nonnegative.
        for j in range(7):
            test(
                sum(
                    c
                    * 6 ** (6 - i)
                    * sum(
                        comb(i, h) * 6**h * comb(6 - i, j - h)
                        for h in range(min(j, i) + 1)
                    )
                    for i, c in enumerate(co)
                )
            )


def witness(halving=False):
    c, d = Q(".10634885"), Q("1.3344212")
    l = Q(1)
    z = Q(".46")
    if halving:
        z, c, d = map(Q, [".468", ".12401217", "1.33754423"])
    k = z * extension_data(18)[3]

    def data(x, y):
        r = x * y + k
        return c - y / r, d - x / r, y * y / (r * r), -k / (r * r), x * x / (r * r)

    def direction(x, y):
        A, B, H, L, J = data(x, y)
        det = H * J - L * L
        return (L * B - J * A) / det, (L * A - H * B) / det

    p, v = direction(l, l)
    A, B, *_ = data(l, l)
    lam2 = -A * p - B * v
    if halving:
        assert lam2 == Q(298167047152704243701, 336400000000000000000)
        assert Q(".9414599") ** 2 < lam2 < Q(".94146") ** 2
    else:
        assert lam2 == Q(1526152060786390607, 1666500000000000000)
        assert Q(".9569654") ** 2 < lam2 < Q(".9569655") ** 2

    def g(step):
        a, b = l + step * p, l + step * v
        assert a >= 1 and b >= z
        A, B, *_ = data(a, b)
        return p * A + v * B

    step = Box("1.459383563116", "1.459383563117")
    if halving:
        step = Box("1.418965074576", "1.418965074577")
    assert g(step.lo) < 0 < g(step.hi)
    x, y = l + p * step, l + v * step
    if halving:
        W, Z = Box("8.004"), Box(".7421")
    else:
        r, b = direction(x, y)
        T = Q("2.675107")
        W = x + T * r
        Z = y + T * b
    assert min(W.lo, x.lo) >= 1 and min(Z.lo, y.lo) >= z
    ratio = ((l + k) * (W * Z + k) / (x * y + k) ** 2).lo
    delta = (c * (2 * x - W - 1) + d * (2 * y - Z - 1)).lo + log_lower(
        Q(int(ratio * 10**12), 10**12)
    )
    if halving:
        assert delta > Q(2, 10**7)
        print("Squared decrement", lam2, "and residual excess > 2e-7")
    else:
        assert delta > Q(7, 10**7)
        print("Squared decrement", lam2, "and decrease gap > 7e-7")


if __name__ == "__main__":
    formulas()
    witness()
    witness(True)
    for mixed in (False, True):
        H, C = forms(mixed)
        certify(H, True)
        nonnegative(C, mixed)
        print("Certified", "mixed region" if mixed else "inner square", flush=True)
