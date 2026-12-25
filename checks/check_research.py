"""Exact arithmetic for the independent studies. Run with Python 3 and SymPy."""

from fractions import Fraction as Q
from math import comb, factorial, isqrt

import sympy as s


def bernstein(poly, x, y):
    """Return the bivariate Bernstein coefficients on [0,1]^2, using rationals."""
    p = s.Poly(poly, x, y, domain=s.QQ)
    n, m = p.degree_list()
    return [sum(c * comb(i, k) * comb(j, l) / (comb(n, k) * comb(m, l))
                for (k, l), c in p.terms() if k <= i and l <= j)
            for i in range(n + 1) for j in range(m + 1)]


def damped():
    x, y, a, t = s.symbols("x y a t")
    for m, R, k, T in [
        (3, (20 - 40*t + 18*t**2 - 46*t**3 + 29*t**4)/20, 8, s.Rational(1, 2)),
        (s.Rational(19, 10),
         (100 - 200*t + 97*t**2 - 228*t**3 + 252*t**4 - 133*t**5)/100,
         7, s.Rational(23, 43)),
    ]:
        J = 2*R - (1+t)*R.diff(t)
        K = -2*R - (1-t)*R.diff(t)
        A = (1+t)*a - t
        S = 12*t**2*(1-A)**2
        P = 2*(A - 4*t**3*(1-A))*(a+t) - m*t**2/(1+t)
        F = 2*P + (1-t)*S
        G = s.cancel((1+t)*(J*F - (4*a - k*t**2*(1-A))**2))
        H = s.cancel((1-t)**2 * G.subs(a, (t + (1-2*t)*y)/(1-t)))
        E = J*(2*(1+t)**2-m*t**2)-8*(1+t)
        polys = [R.subs(t, T*x), (12*(1+t)*K - k*k*t**2).subs(t, T*x)]
        polys += [E.subs(t, T*(i+x)/4) for i in range(4)]
        polys += [H.subs(t, (i+x)/8) for i in range(4)]
        minima = [min(bernstein(poly, x, y)) for poly in polys]
        assert minima[0] > 0 and min(minima) >= 0
        print("Damped potential m =", m, "Bernstein checks OK, min R coefficient", minima[0])
    b = x/(1+x)
    A0 = 2*x*b
    U = (x-1)*b + s.log(1+b)
    assert s.cancel(x**2 - A0**2 - 4*b**3*(1-A0)**2 -
                    x**2*(1-x)*(19*x**4+10*x**3+2*x+1)/(1+x)**5) == 0
    assert s.cancel(U.diff(x)/(2*x) - s.Rational(1, 3) -
                    (1-x)*(4*x**2+8*x+1)/(6*(1+x)**2*(2*x+1))) == 0
    p = 2*(1+b)/3
    poly = 210*x**4 + 87*x**3 - 216*x**2 - 171*x - 38
    bound = m*((x-1)*b + 2*(p-1)/(p+1)) - A0**2 + x**2
    assert s.cancel(bound + (x-1)*poly/(10*(x+1)**2*(7*x+5))) == 0
    assert max(bernstein(poly.subs(x, 1+3*x/20), x, y)) < 0
    # log(1.5) - omega(l) = log(3*(1+l)/2) - l.
    for l, limit in [(Q(23, 20), Q(21, 1000)), (Q(117, 100), Q(11, 1000)), (Q(6, 5), Q(0))]:
        assert sum((l+limit)**i/factorial(i) for i in range(19)) > 3*(1+l)/2
    def C(l):
        return 2*sum(c*((1+l)**j-1)/j for j, c in enumerate([1, 2, 1], 3))

    assert C(Q(117, 100)) < 47 and 47*Q(21, 1000) < 1
    assert C(Q(6, 5)) < 50 and 50*Q(11, 1000) < 1

    # Independent differentiation in intrinsic arc length.
    u = s.Symbol("u")
    def dot(expr):
        return s.cancel(expr.diff(a)*(-1-u*a) + expr.diff(t)*(-1+u*t))

    assert s.cancel(dot((1-t)*a-t)-(1-u)*(a+t)) == 0
    assert s.cancel(dot(A)+(1+u)*(a+t)) == 0
    assert s.cancel(dot((a-1)*t+s.log(1+t))+a+(1+u)*t**2/(1+t)) == 0
    assert s.cancel(dot((a+1)*t+s.log(1-t))+a-(1-u)*t**2/(1-t)) == 0
    assert s.cancel(1+dot(t/(1-t))+u*t/(1-t)+(1-u)*t*(2-t)/(1-t)**2) == 0
    print("Damped endpoint identities and large-step estimates OK")


def residual_root():
    for x, sign in [(Q(48699, 100000), 1), (Q(487, 1000), -1)]:
        z = 3*x
        lower = sum(z**i / factorial(i) for i in range(19))
        upper = lower + z**19 / factorial(19) / (1-z/20)
        target = (1+x)**2/(1-x)
        assert (lower > target if sign > 0 else upper < target)
    print("Common threshold in (0.48699, 0.487)")


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(19))


def bound_cell(top, m, signed=False):
    # Grid a = i/n. Both functions use units 1/(n*D), slopes use 1/D.
    n, D = 1000, 10**9
    Z = W = 0

    def ceil(x, y):
        return -((-x)//y)

    def slope(i, z, m):
        r = isqrt((n*z+m*i*i)**2+4*i*i*(n*n-i*i)*D*D)+1
        return max(ceil(z-m*i, n-i), ceil(r-i*(n*m+z), n*n-i*i))

    def verify(i, z, m, y):
        # Direct test independent of the choice of trial slope.
        assert n*y + m*i >= 0 and (n-i)*y + m*i >= z
        assert (n*y+m*i)**2 >= (2*i*D)**2 + (z-i*y)**2

    for i in range(top, 0, -1):
        y = slope(i, Z, 0)
        for _ in range(20):
            yy = slope(i-1, Z+y, 0)
            if yy <= y:
                break
            y = yy
        w = max(slope(i, Z, m), slope(i-1, Z+y, m), slope(i, 0, m), slope(i-1, 0, m))
        for j, z in [(i, Z), (i-1, Z+y)]:
            verify(j, z, 0, y)
            verify(j, z, m, w)
            verify(j, 0, m, w)
        assert y >= 0 and (signed or w >= 0)
        if i == top:
            correction = max(0, -w)
        Z += y
        W += w
    return Z, W, correction


def exact_cost():
    n, D = 1000, 10**9
    minima = []
    for j in range(651, 941):
        m = next(k for top, k in [(790, D*5//4), (835, 2*D), (865, 3*D),
                  (890, 4*D), (910, 6*D), (925, 8*D), (940, 10*D)] if j <= top)
        _, W, correction = bound_cell(j, m, signed=True)
        minima.append(Q((j-1)*D-W-correction, n*m))
    assert min(minima) >= Q(11, 40), min(minima)
    assert exp_lower(Q(94, 100)-Q(11, 40)) > Q(194, 100)
    print("Exact-search cost, 290 cells OK. Minimum", min(minima))


def exact_tail():
    n, D = 1000, 10**9
    Z, W, _ = bound_cell(650, D*5//4)
    assert (Z, W) == (525602769992, 241380377969)
    assert exp_lower(Q(48699, 100000) - Q(9, 100)) > 1+Q(48699, 100000)
    for x in [Q(3545, 10000), Q(526, 1000)]:
        d = (x-Q(242, 1000))*Q(4, 5)
        assert exp_lower(x+d)*(1-x) > 1
    print("Exact search, 650 intervals verified", Q(Z, n*D), Q(W, n*D))


def log_bounds(x):
    t = (x-1)/(x+1)
    assert abs(t) < 1
    a = 2*sum(t**(2*j+1)/(2*j+1) for j in range(40))
    err = 2*abs(t)**81/(81*(1-t*t))
    return a-err, a+err


def original_log_example():
    """Outward rational checks of Proposition 3.1, including the decimal prefixes."""
    def product(x, y):
        v = [i*j for i in x for j in y]
        return min(v), max(v)

    def scale(u, t):
        low, high = product(t, (1-u[1], 1-u[0]))
        return 1+low, 1+high

    def derivative(t):
        low = high = 0
        for u in box:
            v, w = scale(u, (t, t))
            assert v > 0
            r, q = product((1-u[1], 1-u[0]), (u[0]-1/v, u[1]-1/w))
            low += r
            high += q
        return low, high

    box = [(Q(2),)*2, (Q(1, 10),)*2]
    for i, (lam, delta, center) in enumerate([
        (13453, 6614940532, "0.5991511079130801644974593814089415118032"),
        (8690, 9073542247, "4.3054204764694795324353334969894825187459"),
        (5637, 1294527759, "0.7318116147730432335773551428430709640719"),
        (1426, 111273884, "1.1455093896315598201797845655508326075021"),
    ]):
        squares = [product((1-v, 1-u), (1-v, 1-u)) for u, v in box]
        assert Q(lam, 10000)**2 < sum(v for v, _ in squares)
        assert sum(v for _, v in squares) < Q(lam+1, 10000)**2
        radius = Q(1, 10**(38-6*i))
        t = Q(center)-radius, Q(center)+radius
        assert derivative(t[0])[1] < 0 < derivative(t[1])[0]
        new = []
        low = high = 0
        for u in box:
            ratio = scale(u, t)
            v = product(u, ratio)
            low += u[0]-v[1]+log_bounds(ratio[0])[0]
            high += u[1]-v[0]+log_bounds(ratio[1])[1]
            new.append(v)
        assert Q(delta, 10**10) < low <= high < Q(delta+1, 10**10)
        box = new
    print("Original two-log example, four rational enclosures OK")


def exact_example():
    x = (Q(1352474, 10**6), Q(1045013, 10**7))
    assert sum((1-u)**2 for u in x) < Q(96237, 100000)**2

    def phi(t):
        return sum((1-u)*(u-1/(1+t*(1-u))) for u in x)

    lo, hi = Q(15243537, 10**7), Q(15243539, 10**7)
    assert phi(lo) < 0 < phi(hi)
    for _ in range(10):
        mid = (lo+hi)/2
        if phi(mid) < 0:
            lo = mid
        else:
            hi = mid
    margin = Q(0)
    for u in x:
        v, w = sorted(u*(1+t*(1-u)) for t in (lo, hi))
        assert 0 < v <= w < 1
        # Compare delta_0 with the second step at t = 2.8519.
        t = Q(28519, 10000)
        margin += log_bounds(1+t*(1-w))[0] - t*w*(1-v)
        margin -= u-v+log_bounds(w/u)[1]
    assert margin > Q(1, 10**6)
    print("Exact-search counterexample, rational margin > 10^-6")


if __name__ == "__main__":
    damped()
    residual_root()
    exact_tail()
    original_log_example()
    exact_example()
    exact_cost()
