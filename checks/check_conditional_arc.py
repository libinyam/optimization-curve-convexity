"""Symbolic checks for the fixed-cost, fixed-scale ray comparisons."""

import sympy as sp


def check():
    a, ell, hi, k, s = sp.symbols("a l h k s", positive=True)
    scale = (1 + hi) * (1 - ell) / ((1 + a) * (1 - hi) * (1 + ell))
    middle = (hi - ell) * (1 + hi) / ((1 + a) * (1 - hi))
    assert sp.cancel((a-hi)/(1+a) + middle + ell*scale - (1-scale+2*middle)) == 0
    scale = (1 - hi) * (1 + ell) / ((1 - a) * (1 + hi) * (1 - ell))
    middle = (hi - ell) * (1 - hi) / ((1 - a) * (1 + hi))
    assert sp.cancel((a-hi)/(1-a) + middle + ell*scale - (scale-1+2*middle)) == 0
    ell_of_hi = (hi - k) / (1 - k*hi)
    assert sp.cancel((hi-ell_of_hi)/(1-hi*ell_of_hi) - k) == 0
    assert sp.cancel(((hi-ell)*(1+hi)/(1-hi)).subs(ell, ell_of_hi)
                     - k*(1+hi)**2/(1-k*hi)) == 0
    assert sp.cancel(((hi-ell)*(1-hi)/(1+hi)).subs(ell, ell_of_hi)
                     - k*(1-hi)**2/(1-k*hi)) == 0
    assert sp.expand((ell+hi)*s - (s*s+ell*hi) + (s-ell)*(s-hi)) == 0
    theta = sp.symbols("theta", real=True)
    den = 1 + (2*theta-1)*s
    u = (1-2*theta-s)/den
    assert sp.cancel(1-u - 2*theta*(1+s)/den) == 0
    assert sp.cancel(1+u - 2*(1-theta)*(1-s)/den) == 0
    print("Conditional arc endpoints, affine speeds, loss, and cubic factors verified.")


def check_spectral():
    E, B, rho, S = sp.symbols("E B rho S", positive=True)
    H = sp.Matrix([[1,S], [S,S*S+(B*rho)**2]])/rho**2
    first = (rho*rho*E*E-1)*(1-B*B/(E*E))
    second = (1-rho*rho/(E*E))*(B*B*E*E-1)
    assert sp.cancel((E*E*sp.eye(2)-H).det() - E*E/rho**2*(first-S*S)) == 0
    assert sp.cancel((H-sp.eye(2)/E**2).det() - 1/(rho*E)**2*(second-S*S)) == 0
    assert sp.cancel(first-second-(E**2-E**-2)*(rho**2-B**2)) == 0
    a,g = sp.symbols("a g", real=True)
    initial = sp.Matrix([a,g])
    change = sp.Matrix([[rho,-S/B],[0,1/B]])
    assert all(sp.cancel(x) == 0 for x in change.T*initial-sp.Matrix([a*rho,(g-a*S)/B]))
    print("The two spectral determinants and signed dual coordinates agree.")


def check_second_ray():
    r,v = sp.symbols("r v", positive=True)
    for m in (1,-1):
        P = 1+2*m*r-m*v
        C = 1+2*m*r
        R = 1+m*r
        # Complete both affine-curvature integrals using their primitives.
        gradient = m*(1-2/R+1/P)
        cost = sp.log(P)+C/P-1-2*m*r/R
        assert sp.cancel(sp.diff(gradient,v)-P**-2) == 0
        assert sp.cancel(sp.diff(cost,v)-v*P**-2) == 0
        assert sp.simplify(gradient.subs(v,r)-r/R) == 0
        assert sp.simplify(cost.subs(v,r)-(sp.log(R)+1/R-1)) == 0
    print("Both second-ray curvature primitives agree.")


if __name__ == "__main__":
    check()
    check_spectral()
    check_second_ray()
