"""Univariate interval checks for sharp separable residual halving."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from check_exact_witness import Box as I

LO, HI = Q(".94823090"), Q(".94823092")
LEFT, RIGHT = Q(".875"), Q(".884")
SCALE = 10**16


def down(x):
    return Q((x * SCALE) // 1, SCALE)


def up(x):
    return -down(-x)


@lru_cache(None)
def series(x):
    z = (x - 1) / (x + 1)
    assert 0 <= z <= Q(1, 3)
    h = 2 * sum(z ** (2 * i + 1) / (2 * i + 1) for i in range(18))
    return I(down(h), up(h + 2 * z**37 / (37 * (1 - z * z))))


@lru_cache(None)
def log(x):
    x = Q(x)
    assert x > 0
    j = 0
    while x > 2:
        x /= 2
        j += 1
    while x < 1:
        x *= 2
        j -= 1
    return series(x) + series(Q(2)) * j


def interval(x):
    return x if isinstance(x, I) else I(x)


def logI(x):
    y = interval(x)
    return I(log(y.lo).lo, log(y.hi).hi)


def w(x):
    return x - logI(1 + x)


def root(x):
    assert x >= 0
    y = Q(isqrt((x * SCALE**2) // 1), SCALE)
    return I(y, y + Q(1, SCALE)) if y * y < x else I(y)


def A(p, s, k=2):
    return w(-p) + k * (w(p * s) - s * p * p)


def B(q, s, k=2):
    return w(q) + k * (w(-q * s) - s * q * q)


def peak(t):
    return 2 * log(1 + t) - log(1 + 2 * t)


def deriv(p, q, s):
    return p * p * (s / (1 + s * p) - 1) + q * q * (s / (1 - s * q) - 1)


def minimizer(p, q):
    lo, hi = Q(1), Q(2)
    for _ in range(55):
        s = (lo + hi) / 2
        if deriv(p, q, s) < 0:
            lo = s
        else:
            hi = s
    return (lo + hi) / 2


def critical_box(p0, p1, l0, l1):
    p = I(p0, p1)
    q = I(root(l0 * l0 - p1 * p1).lo, root(l1 * l1 - p0 * p0).hi)
    s0 = minimizer(p0, q.hi)
    s1 = minimizer(p1, q.lo)
    bump = Q(1, 10**12)
    # Enclose the unconstrained minimizer by checking derivative signs.
    while True:
        left = down(s0 - bump)
        right = up(s1 + bump)
        if deriv(p, q, left).hi < 0 and deriv(p, q, right).lo > 0:
            break
        bump *= 2
        assert bump < Q(1, 10)
    s = I(left, right)
    u = 1 + s * p
    v = 1 - s * q
    assert left > 1 and v.lo > 0
    bx = 1 / (2 * (1 + q)) - 2 * s + s * s / v
    fx = 1 / (2 * (1 - p)) - 1 / (2 * (1 + q)) + s * s * (1 / u - 1 / v)
    fxx = (
        1 / (4 * p * (1 - p) ** 2)
        - 1 / (4 * q * (1 + q) ** 2)
        - s**3 / (2 * p * u * u)
        + s**3 / (2 * q * v * v)
    )
    fxs = 2 * s * (1 / u - 1 / v) - s * s * (p / (u * u) + q / (v * v))
    fss = 2 * p * p / (u * u) + 2 * q * q / (v * v)
    assert bx.lo > 0 and fss.lo > 0 and fxs.hi < 0
    assert fxx.hi - fxs.hi**2 / fss.hi < -1
    assert B(q.lo, left).lo > 0 and B(q.hi, right).hi < peak(p0).lo
    return A(p, s) + B(q, s), fx


def critical():
    n = 80
    for i in range(n):
        a = LEFT + (RIGHT - LEFT) * i / n
        critical_box(a, a + (RIGHT - LEFT) / n, LO, HI)
    assert critical_box(LEFT, LEFT, LO, HI)[1].lo > 0
    assert critical_box(RIGHT, RIGHT, LO, HI)[1].hi < 0
    p = Q(".87917265")
    v, d = critical_box(p, p, LO, LO)
    assert v.hi + max(abs(d.lo), abs(d.hi)) ** 2 / 2 < 0
    assert critical_box(p, p, HI, HI)[0].lo > 0
    print("Strict concavity and threshold bracket verified")


def base():
    # Both normalized functions are convex in p, so endpoints suffice.
    for s, p, q in [
        (Q(".85"), Q(".75"), Q(".75")),
        (Q(".7"), Q(".59"), HI),
        (Q(".65"), Q(".66"), Q("1.18")),
        (Q(".8"), Q(".75"), Q(".85")),
    ]:
        assert Q(1, 2) - 2 * s + s * s < 0
        assert A(p, s).hi < 0 and B(q, s).hi < 0
    assert HI**2 - Q(".75") ** 2 < Q(".581") ** 2
    assert B(Q(".581"), Q(1)).hi < Q(".03")
    assert (w(Q("1.4") * Q(".75")) - Q("1.4") * w(Q(".75"))).lo > Q(".03")
    assert w(-Q(".75")).hi * HI**2 / Q(".75") ** 2 < Q("1.6")


def outer(a, b, depth=0):
    # Search for a single comparison time for the entire interval.
    # At fixed s, A(p,s) and A+B are convex in p^2.
    p = (a + b) / 2
    q = root(HI**2 - p * p).hi
    s = max(Q(1), min(Q("2.2"), Q(round(minimizer(p, q) * 10**6), 10**6)))
    if p > Q(".91"):
        s = min(Q("2.2"), Q("1.88") + 24 * (p - Q(".91")))
    q0 = root(HI**2 - a * a).hi
    assert 1 <= s <= Q(7, 2)
    ok = s * q0 < 1 and B(q0, s).hi < peak(a).lo
    for x in [a, b]:
        if not ok:
            break
        y = root(HI**2 - x * x).hi
        ok = A(x, s).hi + max(0, B(y, s).hi) < 0
    if ok:
        return 1
    assert depth < 18, (float(a), float(b), float(s))
    return outer(a, p, depth + 1) + outer(p, b, depth + 1)


def remainder():
    # Conservative trial times for r_+ after a step from lambda <= HI.
    parts = [
        (".75", ".85", "1"),
        (".85", ".89", "1.4"),
        (".89", ".91", "1.8"),
        (".91", ".92", "2.2"),
        (".92", ".93", "2.6"),
        (".93", ".94", "3.1"),
        (".94", str(HI), "3.5"),
    ]
    last = Q(".75")
    for a, b, t in parts:
        a, b, s = map(Q, (a, b, t))
        assert last == a
        assert 1 <= s <= Q(7, 2)
        last = b
        for p in [a, b]:
            q = root(HI**2 - p * p).hi
            assert s * q < 1 and A(p, s, 1).hi + B(q, s, 1).hi < Q(".8"), (a, b, t)
    assert last == HI


def excess(s, p, h, b):
    t = s * p
    assert w(-b).hi < h and log(1 + t).lo - (1 - b) * t / (1 + t) > h


def small_gap():
    assert w(Q("1.18")).lo > Q(".4")
    assert Q("1.18") ** 2 - Q(".66") ** 2 < Q(".98") ** 2
    excess(Q(".65"), Q(".66"), Q(".20"), Q(".50"))
    for x in [Q(".85"), Q(".98")]:
        assert Q(".65") * x * x - w(-Q(".65") * x).hi > Q(".20")
    s = Q(".8")
    n = 100
    for i in range(n):
        a = Q(".75") + Q(".43") * i / n
        b = a + Q(".43") / n
        q0 = root(max(0, Q(".948") ** 2 - b * b)).lo
        q1 = root(Q("1.18") ** 2 - a * a).hi
        h = up(Q(".4") - min(s * x * x - w(-s * x).hi for x in (q0, q1)))
        # Obtain a lower bound on omega_*^{-1}(h).
        l, r = Q(0), Q(".99")
        for j in range(12):
            m = (l + r) / 2
            if w(-m).hi < h:
                l = m
            else:
                r = m
        excess(s, a, h, l)
    print("Low residual regime verified")


if __name__ == "__main__":
    base()
    print("Outer intervals", outer(Q(".75"), LEFT), outer(RIGHT, HI))
    critical()
    remainder()
    small_gap()
