"""Exact finite witnesses for both planar mechanisms and symbolic slack identities."""

from fractions import Fraction as Q

import sympy as s


def slack_algebra():
    a, u, v, l, m, x, y, r, z = s.symbols("a u v l m x y r z")
    h = 2-a
    p = h-1
    # Gram coordinates: g.d, (g-d).e, d.d, e.e, d.e, g.g.
    gd, ge = (x+u+l)/h, (y+v+m)/h+r
    g1 = z-2*gd+x
    delta, next_delta = h*z-x/2-u, h*g1-y/2-v
    twice = (1-2*a)*x-y-2*u-4*l-2*v
    upper = h*(2*z-gd)-(x+y+2*r)/2-delta-next_delta
    lower = delta+next_delta-h*(2*z-3*gd-2*ge+x+r)-(x+y+2*r)/2
    assert s.cancel(2*(next_delta-delta)-twice) == 0
    assert s.cancel(upper-(2*u+l+v-p*x-r)) == 0
    assert s.cancel(lower-(l+2*m+v+y+p*r)) == 0
    assert s.cancel(twice+p*upper+lower-(2*m-a**2*x-2*a*u-(2+a)*l-a*v)) == 0
    assert s.cancel(twice+2*p*upper+p*p*x+2*p*r+y -
                    (-a*a*x+(2-4*a)*u-(2+2*a)*l-2*a*v)) == 0


def wedge():
    # Rays in directions (1, +/- k). Verify each projection, without trigonometry.
    k, h = Q(1, 200), Q(199999, 100000)
    x, y = Q(0), Q(1)
    values = []
    for i in range(62):
        slope = (-1)**i*k
        t = (x+slope*y)/(1+k*k)
        assert t > 0 and ((-1)**i)*(y-slope*x) > 0
        gx, gy = x-t, y-slope*t
        values.append((gx*gx+gy*gy)/2)
        x, y = x-h*gx, y-h*gy
    assert all(2*b > a+c for a, b, c in zip(values, values[1:], values[2:]))


def interpolation():
    # A polynomial profile on [0, 1/10] makes the witness entirely rational.
    a, c, n = Q(1, 1000), Q(1, 20), 100
    h, p = 2-a, 1-a
    t = [i*a for i in range(n+1)]
    A = [1-c*a*q for q in t]
    W = [Q(1, 20)+Q(41, 20)*q+Q(3, 4)*q*q for q in t]
    y, P, V = [Q(1)], [Q(0)], [Q(0)]
    for i in range(n):
        y.append(p*y[i]-a*(W[i]+W[i+1]))
        P.append(P[i]-p*A[i]-A[i+1])
        V.append(V[i] - ((A[i]+A[i+1])*(P[i]-P[i+1]) +
                         (y[i]+y[i+1])*a*(W[i]-W[i+1]))/2)
    b = [(P[i], (-1)**i*a*W[i]) for i in range(n+1)]
    g = [(A[i], (-1)**i*y[i]) for i in range(n+1)]
    f = [V[i]+(A[i]**2+y[i]**2)/2 for i in range(n+1)]
    for i in range(n+1):
        for j in range(n+1):
            assert V[j]-V[i] >= sum(g[i][k]*(b[j][k]-b[i][k]) for k in (0, 1))
        if i < n:
            for k in (0, 1):
                assert b[i][k]+g[i][k]-b[i+1][k]-g[i+1][k] == h*g[i][k]
    assert all(2*v > u+w for u, v, w in zip(f, f[1:], f[2:]))


if __name__ == "__main__":
    slack_algebra()
    wedge()
    interpolation()
    print("GD identities OK. Rational planar blocks of lengths 60 and 99 verified.")
