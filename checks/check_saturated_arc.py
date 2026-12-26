"""Exact two-sided Dikin trial expansion in the two positive contact directions."""

import sympy as s


def point():
    # Second variation at a single contact. A linear change of direction
    # agrees with rotation to this order, since the first variation vanishes.
    a, w, k, h, R = s.symbols("a w k h R")
    norm = 1 + k**2 * h**2
    dot = a + w * k * h
    H = (norm + 2 * h * (a * (1 - k**2 * h**2) - 2 * w * k * h)
         + h**2 * ((a**2 + w**2) * norm + 2 * dot**2))
    T = 1 - 3 * k**2 * h**2 + 3 * h * dot * norm + h**2 * R / 2
    gap = s.expand(T - 1 - 3 * (H - 1) / 2 - 3 * (H - 1)**2 / 8)
    assert gap.coeff(h, 0) == gap.coeff(h, 1) == 0
    assert 2 * gap.coeff(h, 2) == R - 12*a**2 - 3*w**2 + 18*k*w - 9*k**2
    print("Second variation at a saturated point verified.")


def check():
    point()
    A, B, x, y, h, t = s.symbols("A B x y h t")
    # e = A i + B j and v = x i + y j in the basis of contact rays.
    H = x**2 - x * y + y**2
    C = x**3 + y**3 - s.Rational(3, 2) * x * y * (x + y)
    J = s.sqrt(3) * s.Rational(3, 2) * x * y * (x - y)

    def direction(f):
        return A * f.diff(x) + B * f.diff(y)

    def at(f, p, q):
        return s.expand(f.subs({x: p, y: q}))

    kernel = at(direction(J) / 3, A * (1 - t), -B * t)
    assert s.integrate(kernel, (t, 0, 1)) == 0
    assert (
        s.simplify(
            s.integrate(kernel * t, (t, 0, 1)) + s.sqrt(3) * A * B * (A + B) / 24
        )
        == 0
    )

    # P(s,v)=T_s[e,v,v]. Its first two derivatives are forced by
    # the transport identity on a saturated interval.
    P = direction(C) / 3
    D = direction(H) / 2
    N = at(H, A, B)
    P1 = N * H + 2 * D**2
    P2 = 2 * at(C, A, B) * H + 2 * N * P + 4 * D * direction(P)
    trial = A * h * (1 - B * h)
    dx, dy = trial - h * A, -B * h
    norm2 = at(H + 2 * h * P + h**2 * P1 + h**3 * P2 / 3, dx, dy)
    a = s.cancel(norm2.coeff(h, 3) / (2 * B**2))
    b = s.cancel((norm2.coeff(h, 4) / B**2 - a * a) / 2)
    assert norm2.coeff(h, 2) == B**2
    assert a == B - A
    assert s.expand(b + A**2 / 4 + 3 * A * B / 2 - B**2) == 0
    end = B * h * (1 + a * h + b * h * h)
    integral = h * s.integrate(
        at(P + h * t * P1 + (h * t) ** 2 * P2 / 2, trial - t * h * A, -B * t * h),
        (t, 0, 1),
    )
    gap = s.expand(
        sum((trial**r + (-1) ** (r + 1) * end**r) / r for r in [3, 4, 5]) - integral
    )
    assert all(gap.coeff(h, j) == 0 for j in range(5))
    assert s.factor(gap.coeff(h, 5)) == -3 * A**2 * B**2 * (A + B) / 40
    print("Contact kernel moments and fifth-order obstruction verified.")


if __name__ == "__main__":
    check()
