"""Rational Schur bounds from the sharp cubic projection."""

from fractions import Fraction as Q

from check_ray_coupling import exp_upper
from check_reachable_rays import sqrt_upper


def eta_upper(x):
    """Upper bound for the root of 6*d^2+4*d^3=x on [0,1/2]."""
    assert 0 <= x <= 2
    lo,hi = Q(0),Q(1,2)
    for _ in range(22):
        d = (lo+hi)/2
        if (6+4*d)*d*d >= x:
            hi = d
        else:
            lo = d
    return hi


def exp_outward(x):
    pieces = 1+int(x)
    cap = exp_upper(x/pieces)**pieces
    return Q((10**10*cap).__ceil__(),10**10)


def radius_interval(L, logP):
    """Outward terminal Schur interval, using an upper intrinsic length."""
    assert L > 0
    growth = min(Q(2),max(Q(0),1+logP.hi/L))
    shrink = min(Q(2),max(Q(0),1-logP.lo/L))
    return (1/exp_outward(L*(Q(1,2)+eta_upper(shrink))),
            exp_outward(L*(Q(1,2)+eta_upper(growth))))


def envelope_radius(M, logM, log_ratio, surplus, fallback):
    """Upper uniform radius retaining the direction of the envelope slopes."""
    defect = sqrt_upper(M.hi**3*surplus)
    if defect >= M.lo:
        return fallback
    delta = M.hi*surplus/2
    tail = max(Q(0),log_ratio.hi)
    mass = delta+defect/(M.lo-defect)
    return min(fallback,exp_outward(logM.hi+tail/2+delta+
                                    sqrt_upper((tail+delta)*mass/6)))


def check_projection():
    import sympy as sp

    a,k,d,v = sp.symbols("a k d v")
    p = 3*k*v+(a-3*k)*v**3
    assert sp.expand(sp.diff(p,v)-3*(a*v*v-3*k*v*v+k)) == 0
    r = k/(3*k-a)
    assert sp.cancel(r*(3*k+(a-3*k)*r)**2-4*k**3/(3*k-a)) == 0
    assert sp.expand(3*(Q(1,2)+d)-4*(Q(1,2)+d)**3-1+6*d**2+4*d**3) == 0
    for x in (Q(0),Q(1,10),Q(1),Q(2)):
        h = eta_upper(x)
        assert (6+4*h)*h*h >= x
    print("Sharp cubic projection and outward cubic-root bounds verified.")


def check_radius():
    from check_exact_witness import Box

    L,logP = Q(1),Box(Q(1,3))
    lo,hi = radius_interval(L,logP)
    assert 1/exp_outward(L)<lo<1<hi<exp_outward(L)
    M,P = Q(2),Q(1)
    from check_terminal_moments import outward_log
    old = M*M/P
    r = envelope_radius(Box(M),outward_log(Box(M)),outward_log(Box(M/P)),Q(0),old)
    assert M**3/P<r*r<old*old
    print("Both exact radius limits strengthen the symmetric length comparison.")


if __name__ == "__main__":
    check_projection()
    check_radius()
