"""Critical simplex edge, exact order-two arithmetic in Q(sqrt(3))[e]/e^3."""

import sympy as s

root = s.sqrt(3)
field = s.QQ.algebraic_field(root)
zero = field.zero
one = field.one
r = field.from_sympy(2 + root)
B = field.from_sympy(s.Rational(15, 4)*(root-1))
z0 = field.from_sympy(2*root/3-1)


class Jet:
    def __init__(self, a=0, b=0, c=0):
        self.coef = tuple(field.convert(t) for t in (a, b, c))

    def __getitem__(self, i):
        return self.coef[i]

    def __add__(self, other):
        q = jet(other)
        return Jet(*(self[i]+q[i] for i in range(3)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-a for a in self.coef))

    def __sub__(self, other):
        return self + (-jet(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        q = jet(other)
        return Jet(*(sum((self[j]*q[i-j] for j in range(i+1)), zero) for i in range(3)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        q = jet(other)
        a, b, c = q.coef
        assert a != zero
        return self * Jet(one/a, -b/(a*a), (b*b-a*c)/(a*a*a))

    def log_without_constant(self):
        normalized = self / self[0] - 1
        return normalized - normalized*normalized/2


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def evaluate(y, z, step):
    w = 1-y
    ell = -(1+y*y*B)/((w*w+z)/2+y*y)
    rho = 1+y*(ell+B)
    rate = 1+ell*w
    scale = 1+step*rho
    Y = y*scale
    change = 1+step*rate
    Z = z*change*change
    area = (1-Y)*(1-Y)-Z
    area_t = -2*((1-Y)*y*rho+z*change*rate)
    equation = y*rho*B + rho/scale + area_t/area
    D = (Y-y)*B + scale.log_without_constant() + (area/(w*w-z)).log_without_constant()
    return equation, Y, Z, D


def check():
    e = Jet(0, 1)
    T = Jet(r-one)
    z = Jet(z0)
    eq, Y, Z, D = evaluate(e, z, T)
    assert eq[0] == zero and Z[0] == z0 and Y[1] == r
    # First derivative transverse to the invariant graph, i.e. along y=0.
    m = evaluate(Jet(), z, T+e)[0][1]
    assert m != zero
    k = -evaluate(Jet(), z+e, T)[0][1]/m
    _, _, X, V = evaluate(Jet(), z+e, T+e*k)
    assert X[1] == -one/r and V[1] != zero
    print("Boundary multiplier and decrease slope", field.to_sympy(X[1]), field.to_sympy(V[1]))
    # At order n solve the two affine equations for step[n] and z[n].
    for n, basis in [(1, e), (2, e*e)]:
        def equations(u, v):
            eq, Y, Z, D = evaluate(e, z+basis*v, T+basis*u)
            graph = Jet(z0) + Y*(z+basis*v)[1] + Y*Y*(z+basis*v)[2]
            return eq[n], (Z-graph)[n]

        f, g = equations(zero, zero)
        a, c = equations(one, zero)
        b, d = equations(zero, one)
        a, b, c, d = a-f, b-f, c-g, d-g
        det = a*d-b*c
        assert det != zero
        u, v = (b*g-d*f)/det, (c*f-a*g)/det
        assert equations(u, v) == (zero, zero)
        z, T = z+basis*v, T+basis*u
    eq, Y, Z, D = evaluate(e, z, T)
    assert eq.coef == (zero,)*3
    assert Z.coef == (Jet(z0)+Y*z[1]+Y*Y*z[2]).coef
    assert D[1] == zero
    d2 = field.to_sympy(D[2])
    assert d2 < -21 and d2 > -22
    print("Graph coefficients", *(field.to_sympy(j) for j in z.coef))
    print("Step coefficients", *(field.to_sympy(j) for j in T.coef))
    print("Critical quadratic decrease coefficient", d2)


if __name__ == "__main__":
    check()
