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


if __name__ == "__main__":
    upper()
    lower()
