"""A locally realizable pair of jets passes all forward trials but fails in reverse."""

from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from itertools import product
import sympy as sp

from check_coupled_rays import log_hi

u, b = Q(3, 5), Q(16, 25)
L, r, h = Q(1, 2), Q(7, 10), Q(68, 125)
lam = Q(5, 7)
z = Q(16, 49)


def jets():
    x, y, v, w = sp.symbols("x y v w")
    R = 1 - u * x
    H = b / u * (1 - R**2)
    F = (-sp.log(R) - u * x) / u**2 - lam * x
    G = b * x * x / R
    J = R**2 + H**2 / R**2
    K = -b * R**3 - 3 * u * H * R + 3 * b * H**2 / R + u * H**3 / R**3
    f = F + G * y + J * y * y / 2 + K * y**3 / 3
    a, c = v * R - w * H / R, w / R

    def diff(n):
        return sp.cancel(
            sum(
                sp.binomial(n, i)
                * a ** (n - i)
                * c**i
                * f.diff(x, n - i, y, i).subs(y, 0)
                for i in range(n + 1)
            )
        )

    assert diff(2) == v**2 + w**2
    assert (
        sp.expand(diff(3) / 2 - u * (v**3 - 3 * v * w * w) - b * (3 * v * v * w - w**3))
        == 0
    )
    assert u * u + b * b < 1
    assert R.subs(x, L) == r and H.subs(x, L) == h
    assert diff(1).subs(x, 0) == -lam * v
    assert sp.cancel(diff(1).subs(x, L) - z * w) == 0
    assert (
        sp.simplify(-F.subs(x, L) - (lam / u - sp.log(1 / sp.Rational(r)) / u**2)) == 0
    )


def root(q, up=True):
    den = 10**10
    return Q(isqrt(q.numerator * den**2 // q.denominator) + int(up), den)


@lru_cache(None)
def minus(q):
    # Lower bound for log(1+sqrt(q))-sqrt(q).
    t = root(q)
    return -t + Q(693147180559, 10**12) * 3 - log_hi(8 / (1 + t))


def forward():
    lower = lam / u - log_hi(1 / r) / u**2
    assert 2 * sum(Q(1, 3) ** (2 * j + 1) / (2 * j + 1) for j in range(16)) > Q(
        693147180559, 10**12
    )

    def boxes(a, c, d):
        if max(0, abs(a) - d) ** 2 + max(0, abs(c) - d) ** 2 >= 1:
            return 1
        scale = 1 / (1 - min(Q(".90"), root(a * a + c * c, False)))
        A, B = a * scale, c * scale
        # The support vector may exceed norm 7 near the disk rim.
        t = root(A * A + B * B)
        k = lower + Q(693147180559, 10**12) * 4 - log_hi(16 / (1 + t)) - t
        for i, j in product([-1, 1], repeat=2):
            x, y = a + i * d, c + j * d
            U = (x - L + h * y) / r
            V = y * r
            if k + (A - lam) * x + (B - z * r) * y + minus(U * U + V * V) <= Q(".003"):
                assert d > Q(1, 4096)
                return sum(
                    boxes(a + i * d / 2, c + j * d / 2, d / 2)
                    for i, j in product([-1, 1], repeat=2)
                )
        return 1

    return boxes(Q(0), Q(0), Q(1))


def reverse():
    x, y = Q("-.26"), Q(".39")
    S = L + r * x - h * y / r
    T = y / r
    a = root(x * x + y * y)
    t = root(S * S + T * T, False)
    minus_q = log_hi(1 / r) / u**2 - lam / u
    gap = minus_q + z * y + lam * S - a + log_hi(1 / (1 - a)) - t + log_hi(1 + t)
    assert a < 1 and gap < Q("-.012")


def transport():
    # One scalar W suffices in the signed reverse comparison.
    U0, V0, V1, L1, rho1, kappa, d = sp.symbols("U0 V0 V1 L1 rho1 kappa d")
    x, y = -kappa*(1+d), d*V1
    W0 = L1 - kappa*rho1
    S = L1 + x*rho1 - y*(U0-L1)/V1
    assert sp.expand(S-(1+d)*W0+d*U0) == 0
    assert sp.cancel(y*V0/V1-d*V0) == 0
    a, b, c, u, z, V, W, rho, L = sp.symbols("a b c u z V W rho L")
    state = (W0-L)/rho
    assert sp.cancel(state.diff(L)*rho-state.diff(rho)*u*rho + 1-u*state) == 0
    mu, beta, nu = sp.symbols("mu beta nu")
    flow = (-mu*beta+nu*d)*z*V
    derivative = flow.diff(z)*(2*a*b-c*z)+flow.diff(V)*c*V
    assert sp.expand(derivative+2*(mu*beta-nu*d)*a*b*V) == 0
    print("Reverse projection, state and transport coefficient verified.")


if __name__ == "__main__":
    transport()
    jets()
    reverse()
    print("Strict jets and reverse gap < -0.012 certified.")
    print("Forward gap > 0.003 on the open disk,", forward(), "terminal boxes.")
