"""Numerical discovery experiment for a projective triangle example.

The small sampled LP is deliberately insufficient. A finer grid falsifies
its candidate. For exact witnesses, use checks/check_triangle.py instead.
NumPy and SciPy are required. No file is written by this experiment.
"""

from math import sqrt
import numpy as np
from scipy.optimize import linprog
from scipy.special import comb


def radial(theta=0.567744, r=1.788365, s=1.624124):
    A = theta**2 / (4 * theta - 2)
    R = A / theta
    k = 2 * A * (R - 1)
    h = R**2 - k
    H = np.array([[theta, theta - 1], [theta - 1, theta]]) * A
    v = np.array([r - 1, 1 / r - 1])
    delta = A * sum(v)
    t = 2 * delta / (v @ H @ v)
    cd = A - t * H @ v
    w = (1 + v) * np.linalg.solve(H, A - cd * (1 + v)) * s

    def compute(x, y):
        X, Y = (1 + np.outer(x, v) + np.outer(y, w)).T
        b = np.sqrt(k * X * Y + h)
        a = k * X * Y / (2 * (b - 1))
        z = a / b
        K = a * z
        J = K - a
        H = np.array([[K / X**2, J / X / Y], [J / X / Y, K / Y**2]])
        W = np.array([v, w])
        return np.einsum("ij,jkn,lk->iln", W, H, W)

    print("initial t", t, "delta", delta, "v,w", v, w)
    return compute


def triangle(n):
    return np.array([(i / n, j / n) for i in range(n + 1) for j in range(n + 1 - i)]).T


def basis(u, v, n):
    ij = np.array([(i, j) for i in range(n + 1) for j in range(n + 1 - i)])

    def bern(N, i, j):
        p = N - i - j
        return (
            comb(N, i)
            * comb(N - i, j)
            * u[:, None] ** np.maximum(0, i)
            * v[:, None] ** np.maximum(0, j)
            * (1 - u - v)[:, None] ** np.maximum(0, p)
        )

    from functools import lru_cache

    @lru_cache(None)
    def b(r, s, p, q, N):
        if r:
            return (N) * (b(r - 1, s, p + 1, q, N - 1) - b(r - 1, s, p, q, N - 1))
        if s:
            return (N) * (b(r, s - 1, p, q + 1, N - 1) - b(r, s - 1, p, q, N - 1))
        return bern(N, ij[:, 0] - p, ij[:, 1] - q)

    out = [b(r, s - r, 0, 0, n) for s in range(4) for r in range(s, -1, -1)]
    b.cache_clear()
    return out


def jets(u, v, n, k):
    F, A, B, D, E, G, R, S, T, V = basis(u, v, n)
    l = (k / (1 + k - k * v))[:, None]
    return np.array(
        [
            F,
            A,
            B,
            D,
            E - l * A,
            G - 2 * l * B,
            R / 2,
            S / 2 - l * D,
            T / 2 - 2 * l * E + l * l * A,
            V / 2 - 3 * l * G + 3 * l * l * B,
        ]
    )


def eq(n, k, t):
    u = np.array([0.0, 1.0, 0.0])
    v = np.array([0.0, 0.0, 1.0])
    F, A, B, D, E, G, *_ = jets(u, v, n, k)
    # at X0 x direction (a,b)=(1,0), y direction (-1,1+k)
    eq = [F[0], A[0] + t * D[0], B[0] + t * E[0], A[1], E[1] - D[1]]
    # at X2: (a,b)=(1,0),(-1,1)
    eq.extend([A[2], B[2]])
    return np.array(eq), 2 * F[1] - F[0] - F[2], D[0] * t * t


class System:
    def __init__(self, n=7, k=1.4, m=14, p=48):
        self.n = n
        self.k = k
        self.dim = (n + 1) * (n + 2) // 2
        u, v = triangle(m)
        self.u = u
        self.v = v
        self.J = jets(u, v, n, k)[3:]
        phi = np.pi * np.arange(p) / p
        a, b = np.cos(phi), np.sin(phi)
        self.H = np.array([a * a, 2 * a * b, b * b])
        self.T = np.array([a**3, 3 * a * a * b, 3 * a * b * b, b**3])
        compute = radial()
        Z = 1 + k - k * v
        xx = u * (1 + k) / Z + v / Z
        yy = v / Z
        H = compute(xx, yy)
        d = (1 + k * u) / Z
        # a=dx-(1+k*u)dy, b=Z dy
        W = np.array([[np.ones(len(u)), d], [np.zeros(len(u)), 1 / Z]])
        self.h0 = np.einsum("ijn,ikn,kln->jln", W, H, W) * (1 + k * yy) ** 2
        self.h0 = 1.35 * np.array([self.h0[0, 0], self.h0[0, 1], self.h0[1, 1]])

    def hessian(self, x):
        return self.J[:3] @ x

    def solve(self, t, X=None, safety=0.9995, maxiter=70, verbose=False):
        conditions, gap, obj = eq(self.n, self.k, t)
        # tangent matrix: sign*T -1.5*sqrt(h0)*H <= -.5*h0^1.5
        h = self.H.T @ (self.h0 if X is None else self.hessian(X))
        assert h.min() > 0
        A = []
        B = []

        def add(i, j, sign):
            val = h[i, j]
            hmat = np.einsum("bj,jbc->bc", self.H[:, i].T, self.J[:3, j])
            tmat = np.einsum("bj,jbc->bc", self.T[:, i].T, self.J[3:, j])
            A.extend(
                sign[:, None] * tmat / safety / val[:, None] ** 1.5
                - 1.5 * hmat / val[:, None]
            )
            B.extend([-0.5] * len(j))

        for i in range(0, len(h), max(1, len(h) // 8)):
            subset = np.arange(len(self.u))[:: max(1, len(self.u) // 30)]
            for sign in [1, -1]:
                add(subset * 0 + i, subset, subset * 0 + sign)
        for it in range(maxiter):
            r = linprog(
                obj,
                np.asarray(A),
                np.array(B),
                np.vstack([conditions, gap]),
                np.r_[np.zeros(len(conditions)), 1.0e-5],
                bounds=(-100.0, 100.0),
                method="highs-ipm",
                options={"primal_feasibility_tolerance": 1.0e-8},
            )
            if not r.success:
                raise RuntimeError(r.message)
            x = r.x
            tmp = self.J @ x
            T = self.T.T @ tmp[3:]
            H = self.H.T @ tmp[:3]
            g = np.abs(T) / safety / h**1.5 - 1.5 * H / h + 0.5
            if verbose:
                print(it, r.fun, np.max(g), len(B), flush=True)
            if g.max() < 1.0e-6:
                break
            j = np.where(g.max(axis=0) > 1.0e-6)[0]
            i = np.argmax(g[:, j], axis=0)
            add(i, j, np.sign(T[i, j]))
        if g.max() >= 1.0e-6:
            raise RuntimeError("Unresolved sampled cuts")
        print(
            "n,k",
            self.n,
            self.k,
            "t",
            t,
            "iter",
            it,
            "obj",
            sqrt(r.fun),
            "max",
            np.max(np.abs(T) / H**1.5),
            "gap",
            gap @ x,
            flush=True,
        )
        return x


def ratio(s, x):
    J = s.J @ x
    h = s.H.T @ J[:3]
    T = s.T.T @ J[3:]
    g = np.abs(T) / h**1.5
    i, j = np.unravel_index(np.argmax(g), g.shape)
    print("max", g[i, j], s.u[j], s.v[j], i / g.shape[0], h[i, j])


if __name__ == "__main__":
    s = System(7, 1.3, 12, 36)
    x = None
    for i in range(8):
        x = s.solve(0.91, x, safety=0.9997)
    print("Checking the final candidate on a denser grid")
    ratio(System(7, 1.3, 64, 360), x)
