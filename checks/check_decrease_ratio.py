"""Exact identities for the averaged parabolic comparison. L is scaled to one."""

import sympy as s

x, p, t = s.symbols("x p t", real=True)
b = s.sqrt(3)/2
a = 1-b
F1 = 4/s.sqrt(3) - 3*t
F2 = 1/(2*t)-t
target = s.Rational(5, 48) + s.log(s.Rational(4, 3))/8


def check_zero(expr):
    assert s.simplify(s.expand_log(s.expand(expr), force=True)) == 0


def mean(expr):
    return s.integrate(s.expand(expr), (p, 0, 2))/2


def upper():
    # Treat h, h' and the chosen support U as independent formal symbols.
    h, hp, U = s.symbols("h hprime U")
    extra = 2
    future = 0
    for lo, hi, depth, profile in [
        (a, 1, p*(x-a)**2/(2*b**2), F1),
        (0, a, s.Integer(0), F2),
    ]:
        K = depth.diff(x)
        J = K.diff(x)
        Achange = h-2*depth-4*x*K+K**2
        projection = (Achange.diff(x)+hp)/2 + (J-1)*(2*x-K)
        v = U-2*x-2*K
        rhs = 1+2*Achange+(1-J)*(1+4*x**2-h+2*depth)-2*v*projection+v**2
        const = -2*(1+J)*depth-16*K*x-2*K**2-4*J*x**2
        check_zero(rhs - (2-J+const+(1+J)*h+2*(x+K)*hp+U**2-U*hp))
        # Verify the coefficient after replacing h by its antiderivative.
        weight = (1-x)*mean(s.expand(rhs).coeff(h))-(1+x)
        tail = s.integrate(weight.subs(x, t), (t, x, hi)) + future
        coef = (1-x)*mean(s.expand(rhs).coeff(hp))+tail
        check_zero(coef.subs(U, profile.subs(t, 1-x)))
        future = tail.subs(x, lo)
        extra += s.integrate((1-x)*mean(const), (x, lo, hi))
    check_zero(extra-(3*b*b-4)/12)
    check_zero(extra+s.integrate(t*F1**2, (t, 0, b))
               +s.integrate(t*F2**2, (t, b, 1))-target)
    print("Parabolic projection, both antiderivatives and upper coefficient verified.")


def lower():
    check_zero((F1-F2).subs(t, b))
    assert F1.diff(t) == -3
    assert F2.diff(t).subs(t, b) > -3 and s.simplify(F2.diff(t, 2)-t**(-3)) == 0
    total = -s.Rational(1, 3)
    for lo, hi, F in [(0, b, F1), (b, 1, F2)]:
        z4 = s.integrate((1-3*t**2)*F-t*F**2, (t, lo, hi))
        q4 = s.integrate(-t**2*F, (t, lo, hi))
        total += z4-q4
    check_zero(total-target)
    # The vertical derivative from Q differs from the radial quartic test.
    k, y = s.symbols("k y")
    quartic = k*x**4+6*(4-k)*x**2*y**2+3*y**4
    radial = 3*(x**2+y**2)**2
    check_zero((quartic-radial).diff(y)/4 - 3*(3-k)*x**2*y)
    print("Matching profiles, vertical sign and lower coefficient verified.")
    print("Ratio coefficient", s.expand(2*target), s.N(2*target, 18))


def joint():
    # Use b as free variable, with alpha = 4 - 3/b^2.
    from sympy import Rational as Q
    B = s.symbols("B", positive=True)
    alpha = 4-3/B**2
    split = 1-B

    def mixture(expr):
        return s.factor(alpha*expr.subs(p, 1)+(1-alpha)*mean(expr))

    def integral(expr, lo, hi):
        return s.factor(s.integrate(s.cancel(expr), (x, lo, hi)))

    depth = p*(x-split)**2/(2*B**2)
    K, J = depth.diff(x), depth.diff(x, 2)
    const = mixture(-2*(1+J)*depth-16*K*x-2*K**2-4*J*x**2)
    extra = 2+alpha/4+integral((1-x)*const, split, 1)
    check_zero(extra-(B**2/4+1-B**(-2)))
    profile1 = 2/B-3*t
    profile2 = 1/(2*t)-(1+alpha/2)*t
    check_zero((profile1-profile2).subs(t, B))
    check_zero(profile2.diff(t).subs(t, B)+3-1/B**2)
    future = 0
    upper_value = extra
    lower_value = -(1-alpha)/3
    for lo, hi, d, F in [(split, 1, depth, profile1), (0, split, s.Integer(0), profile2)]:
        weight = (1-x)*(1+mixture(d.diff(x, 2)))-(1+alpha)-(1-alpha)*x
        tail = s.integrate(weight.subs(x, t), (t, x, hi)) + future
        check_zero((1-x)*(2*(x+mixture(d.diff(x)))-F.subs(t, 1-x))+tail)
        future = tail.subs(x, lo)
        upper_value += s.integrate(t*F**2, (t, 1-hi, 1-lo))
        lower_value += s.integrate((1-(2+alpha)*t**2)*F-t*F**2, (t, 1-hi, 1-lo))
    a0 = s.symbols("a0", real=True)
    G = Q(5, 48)+a0/3+a0**2/16+s.log((4-a0)/3)/8
    for value in (upper_value, lower_value):
        check_zero(value-G.subs(a0, alpha))
    check_zero(G.subs(a0, 0)-target)
    check_zero(G.subs(a0, 1)-Q(1, 2))
    check_zero((G-G.diff(a0)).subs(a0, 1)-Q(1, 12))
    check_zero(G.diff(a0, 2)-(1-(4-a0)**(-2))/8)
    check_zero(s.integrate((1-x)*(4*x*x-(1-x)*(1+x)), (x, 0, 1))+Q(1, 12))
    print("Weighted upper and lower formulas, both breakpoints and endpoint rigidity verified.")


if __name__ == "__main__":
    joint()
    upper()
    lower()
