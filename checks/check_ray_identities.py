"""Independent symbolic checks of the formulas used by the rational tests."""

import sympy as s


def zero(v):
    assert s.cancel(v) == 0


def radial():
    # Relative directions (alpha+beta,alpha-beta) at any base point.
    a, b, z, h = s.symbols("a b z h")
    r = s.Symbol("r", positive=True)
    R = s.sqrt(r**2 + (r**2 - h) * ((1 + z * (a + b)) * (1 + z * (a - b)) - 1))
    f = -R - s.log(R - 1)
    A = (r * r - h) / (2 * (r - 1))
    B = (r * r - h) * (r - h) / (2 * r * (r - 1) ** 2)
    theta = A / r

    def at_zero(n):
        return s.diff(f, z, n).subs(z, 0)

    H = 2 * (B * a * a + A * b * b)
    zero(at_zero(1) + 2 * A * a)
    zero(at_zero(2) - H)
    zero(at_zero(3) / 2 - 4 * (theta * a) ** 3 + 3 * theta * a * H)
    zero(1 - theta**2 / (2 * B) - (3 * r * r - 4 * h * r + h) / (4 * r * (r - h)))


def scalar():
    p, q, t = s.symbols("p q t", positive=True)

    def w(a):
        return a - s.log(1 + a)

    def dx(f):
        return s.diff(f, p) / (2 * p) - s.diff(f, q) / (2 * q)

    A = w(-p) + 2 * (w(p * t) - t * p * p)
    B = w(q) + 2 * (w(-q * t) - t * q * q)
    F = A + B
    u, v = 1 + t * p, 1 - t * q
    zero(s.diff(F, t) / 2 - p * p * (t / u - 1) - q * q * (t / v - 1))
    zero(s.diff(F, q) / (2 * q) - (1 / (2 * (1 + q)) - 2 * t + t * t / v))
    zero(dx(F) - (1 / (2 * (1 - p)) - 1 / (2 * (1 + q)) + t * t * (1 / u - 1 / v)))
    zero(
        dx(dx(F))
        - (
            1 / (4 * p * (1 - p) ** 2)
            - 1 / (4 * q * (1 + q) ** 2)
            - t**3 / (2 * p * u * u)
            + t**3 / (2 * q * v * v)
        )
    )
    zero(
        s.diff(dx(F), t)
        - (2 * t * (1 / u - 1 / v) - t * t * (p / (u * u) + q / (v * v)))
    )
    zero(s.diff(F, t, 2) - 2 * p * p / (u * u) - 2 * q * q / (v * v))


def storage():
    # Compare the actual rational data generator against differentiation
    # of a generic L = constant + linear + quadratic / (1+R).
    from check_coupled_rays import data
    from fractions import Fraction as Q

    U, V, R = s.symbols("U V R", positive=True)
    coeff = s.symbols("l:7")
    L = (
        coeff[0]
        + coeff[1] * V
        + coeff[2] * U
        + (coeff[3] * V**2 + coeff[4] * U * V + coeff[5] * U**2) / (1 + R)
    )
    R0, w, a, g, k, m = map(Q, ["2.5", ".375", ".5", ".3", "3.5", "-.465"])
    t = R0 / (1 + R0)
    u = R0 * 2 * w / (1 + w * w)
    v = R0 * (1 - w * w) / (1 + w * w)
    vals = {U: u, V: v, R: R0}
    B = (s.diff(L, U) + (U / R) * s.diff(L, R)).subs(vals)
    C = (s.diff(L, V) + (V / R) * s.diff(L, R)).subs(vals)
    deriv = s.symbols("d:6")
    A = L.subs(dict(zip(coeff, deriv))).subs(vals)
    actual = [
        k * a - B - A + g * u * R0 / (1 + R0),
        B * u - a * A + g * u * u / (1 + R0),
        -2 * B * v - 2 * g * u * v / (1 + R0),
        C * v + g * v * v / (1 + R0),
        L.subs(vals) - a * u,
        m - L.subs(vals),
    ]
    # At the left knot take h=1/2, i=1. Average rows 0,1 to get L.
    rows = [[x + j * y / 4 for x, y in zip(coeff, deriv)] + [g] for j in [-1, 1, 3]]
    calc = data(Q(0), t, w, rows, 1, Q(1, 2), k, m)
    for computed, expected in zip(calc, actual):
        zero(computed - (1 + w * w) ** 4 * (1 - t) * expected)


if __name__ == "__main__":
    radial()
    scalar()
    storage()
    print(
        "Directional derivatives, scalar envelope derivatives and storage coefficients agree."
    )
