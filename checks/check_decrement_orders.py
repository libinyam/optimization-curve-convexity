"""Symbolic checks for the hexagon, endpoint strip, and local expansion."""

import sympy as sp


def geometry():
    r = sp.symbols("r", positive=True)
    q = sp.sqrt(3)

    def harmonic(x, y):
        return 3*x**2*y-y**3

    for sign in (1, -1, 0):
        x = sign*q*r/2
        y = r/2 if sign else -r
        s = x if sign else q*r
        d = x-s
        l = sp.sqrt(d*d + y*y)
        assert harmonic(x, y) == r**3 and harmonic(x, -y) == -r**3
        assert harmonic(d, y) == -l**3 and harmonic(d, -y) == l**3
        assert sp.expand(2*y*s**2 + 4*s*d*y - 2*l**3/3) == 2*r**3/3
    h, k, l = sp.symbols("h k l", positive=True)
    terms = [(l*l + sign*k*h)**sp.Rational(3, 2) for sign in (1, -1)]
    assert sp.series(sum(terms), h, 0, 2).removeO() == 2*l**3
    print("Hexagon directions, cubic cancellation and three paired inequalities verified.")


def moving_frame():
    a, b, c, u = sp.symbols("a b c u")
    x, y, p, q = sp.symbols("x y p q")
    # A^2 - g_second = A^2 - norm(cov)^2 + norm(cov-HW)^2.
    h, j, k = sp.symbols("h j k")
    H = sp.Matrix([[h, j], [j, k]])
    cov = sp.Matrix([p, q])
    D, W = sp.Matrix([1, -x]), sp.Matrix([0, 1])
    A = D.dot(H*D)
    v = cov-H*W
    g2 = 2*q-k
    assert sp.cancel(A**2-g2-(A**2-cov.dot(H.inv()*cov)+v.dot(H.inv()*v))) == 0
    assert sp.cancel(A*v.dot(H.inv()*v)-D.dot(v)**2-(v.dot(H.adjugate()*sp.Matrix([x, 1])))**2/H.det()) == 0
    assert sp.integrate((1-x)*(1+x)**2, (x, 0, 1)) == sp.Rational(11, 12)
    U = 2-3*x
    assert sp.integrate((1-3*x**2)*U-x*U**2, (x, 0, 1)) == sp.Rational(1, 2)
    a, z = sp.symbols("a z")
    assert sp.cancel((2*a*b-c*z)/(1+a*u) - 2*a
                     - (-2*a*(1-b) + u*(z-2*a*a) - (u+c)*z)/(1+a*u)) == 0
    print("Parabolic square, exact clock and matching fourth-order coefficients verified.")


def tetrahedron():
    t, A, k, R = sp.symbols("t A k R")
    H = 1 + t**2*(k*k-2*k+A)
    T = 1 + t**2*(-3*k*k/2 + 3*A*k + R/2)
    c2 = sp.series(2*(H**sp.Rational(3, 2)-T), t, 0, 3).removeO().coeff(t, 2)
    assert sp.expand(c2 - (6*k*k-6*(1+A)*k+3*A-R)) == 0
    assert sp.expand(c2.subs(k, (1+A)/2)+R) == -3*(1+A*A)/2
    v = sp.ones(3, 1)/sp.sqrt(3)+t*sp.Matrix([1, -1, 0])/sp.sqrt(2)
    quintic = 3*sp.sqrt(3)*sp.prod(v)*v.dot(v)
    assert sp.expand(quintic).coeff(t, 2)/10 == -sp.Rational(1, 20)
    print("Tetrahedral second variation and quintic coefficient verified.")


if __name__ == "__main__":
    geometry()
    moving_frame()
    tetrahedron()
