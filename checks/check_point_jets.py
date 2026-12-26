"""Exact local derivatives and chord constants in the planar one-point theorem."""

import sympy as sp


def check():
    x, y, r, t, z = sp.symbols("x y r t z", real=True)
    p = sp.symbols("p", nonnegative=True)
    q = sp.sqrt(3)
    f = (x**2 + y**2)/2 + (x**3 - 3*x*y**2)/3 + (x**2 + y**2)**2/4
    # Move to (t x,t y), then vary in direction (1,t y).
    line = f.subs({x: x*t + z, y: y*t + t*y*z}, simultaneous=True)
    H = sp.diff(line, z, 2).subs(z, 0)
    C = sp.diff(line, z, 3).subs(z, 0)
    gap = sp.series(2*H**sp.Rational(3, 2)-C, t, 0, 3).removeO()
    assert sp.expand(gap - t**2*(12*x**2 - 6*y**2)) == 0
    assert sp.integrate(6*x**2*(r-x)**2, (x, 0, r)) == r**5/5
    chord = -sp.integrate((r**2/4-x**2)*(12*x**2-6*3*r**2/4), (x, -r/2, r/2))
    assert chord == 13*r**5/20
    normal = (1 + q*z)/2 * ((q-z)/2)**3
    assert sp.diff(normal, z, 3).subs(z, 0) == 3
    print("Tilted derivative, chord integral, ray integral and normal jump verified.")

    y = sp.symbols("y", positive=True)
    d = 3*(1-p)/(9-p)
    G = x*y**(2+p) - d*x**3*y**p
    assert sp.simplify(G.subs(p, 0) + (x**3 - 3*x*y**2)/3) == 0
    assert sp.simplify((G.diff(x)-G.diff(y)/q).subs(x, y/q)) == 0
    assert sp.simplify(G.diff(x, 3)+6*d*y**p) == 0
    ray = G.subs({x: (t-1)/(q*(t+1))-z/2, y: 1+q*z/2}, simultaneous=True)
    coeff = sp.diff(ray, z, 3).subs(z, 0)
    poly = sp.Poly(sp.cancel(-2*(9-p)*(1+t)**3*coeff/3), t)
    expected = [(p-3)*(p**2-9*p-4), (p+1)*(p**3-10*p**2+21*p+36),
                (6-p)*(p+1)*(p+2)*(p+3), 2*(p+1)*(p+2)*(p+3)]
    assert poly.degree() == 3
    for expr, val in zip(poly.all_coeffs(), expected):
        assert sp.expand(expr-val) == 0
        # Map the closed p-interval to the nonnegative half-line.
        v = sp.Poly(sp.cancel((1+z)**4*expr.subs(p, z/(1+z))), z)
        assert v.degree() == 4 and all(b > 0 for b in v.all_coeffs())
    print("Sector matching and all four strict signs on the exponent interval verified.")


if __name__ == "__main__":
    check()
