"""Symbolic coefficients in the longitudinal Hessian rigidity comparison."""

import sympy as sp


def main():
    t, b = sp.symbols("t b", positive=True)
    alpha = 4 - 3 / b**2
    left = 2 / b - 3 * t
    right = 1 / (2 * t) - (1 + alpha / 2) * t
    assert sp.simplify((left - right).subs(t, b)) == 0

    def moment(k):
        return sp.integrate(t**k * left, (t, 0, b)) + sp.integrate(
            t**k * right, (t, b, 1)
        )

    assert sp.simplify(2 * moment(1) - (1 - alpha) / 3) == 0
    assert sp.simplify(moment(2) - (1 / (4 - alpha) - alpha) / 8) == 0
    assert sp.simplify(moment(2).subs(b, 1)) == -sp.Rational(1, 12)
    assert sp.simplify(moment(2).subs(b, sp.sqrt(3) / 2)) == sp.Rational(1, 32)

    x, u = sp.symbols("x u", real=True)
    depth = sp.Function("S")(x)
    k, j = depth.diff(x), depth.diff(x, 2)
    projection = u + (-2 * depth - 4 * k * x + k**2).diff(x) / 2
    expected = u - 2*x - 2*k - (j-1)*(2*x-k)
    assert sp.expand(projection - expected) == 0
    print("Joint rigidity projection, breakpoint and both scalar moments verified.")


if __name__ == "__main__":
    main()
