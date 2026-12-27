"""Exact scalar integrals for the axial shear inequality."""

from fractions import Fraction as Q
from math import isqrt
from sympy import Symbol, integrate, simplify
from check_coupled_rays import ceil_frac, log_hi


def weights_and_half_lines():
    t, l, r, d, gap = (
        Symbol(name, positive=True) for name in ("t","l","r","d","gap")
    )
    weights = (
        integrate(l+gap-t, (t,l-d,l)),
        integrate(l+d+gap-t, (t,l,l+d)),
        integrate(t-(r-d-gap), (t,r-d,r)),
        integrate(t-(r-gap), (t,r,r+d)),
    )
    assert all(simplify(w-d*d/2-d*gap)==0 for w in weights)

    # On each tail the kth term of sqrt(1+x^-4)-1 integrates
    # to binom(1/2,k)/(4*k-3), after multiplication by x^2.
    series = Q(2,3)
    coefficient = Q(1)
    for k in range(1,10):
        coefficient *= (Q(3,2)-k)/k
        series += coefficient*(Q(1,4*k+1)+Q(1,4*k-3))
    assert series == Q(2161497777187,1748334182400)
    assert 864*series**2 < 1321
    print("Four exact cost weights and the half-line bound 1321 verified.")


def phi_sum(g, end, offset=Q(0)):
    """Upper left sum for sqrt(1+y^2)-y with y=x^2+2*g*x+offset."""
    assert g >= 0 and end >= 0
    if end == 0:
        return Q(0)
    scale = 10**9
    n = ceil_frac(end*1024)
    step = end/n
    a,b,c = step**2,2*g*step,offset
    denominator = a.denominator*b.denominator*c.denominator
    a,b,c = (int(x*denominator*scale) for x in (a,b,c))
    total = 0
    for i in range(n):
        y = ((a*i+b)*i+c)//denominator
        total += isqrt(scale**2+y*y)+1-y
    return step*total/scale


def outer_integral(g, offset=Q(0)):
    assert offset >= 0
    end = Q(4)
    tail = log_hi(1+2*g/end)/(4*g) if g else 1/(2*end)
    return phi_sum(g,end,offset)+tail


def balanced_switch_bound():
    # On a g-interval [l,h] replace g in each decreasing integrand
    # by l and integrate the middle part to h.
    intervals = [
        (".075","2"),(".15","1.2"),(".22",".72"),(".29",".5"),
        (".36",".37"),(".42",".28"),(".46",".214"),(".52",".175"),
        (".58",".136"),(".68",".102"),(".8",".073"),("1",".049"),
        ("1.2","0"),
    ]
    bound = Q(5,4)

    def verify(lo,hi,multiplier,depth=0):
        estimate = outer_integral(lo,multiplier)+phi_sum(lo,hi,-multiplier)
        if estimate < bound:
            return 1
        assert depth < 18, (lo,hi,multiplier)
        mid = (lo+hi)/2
        return (verify(lo,mid,multiplier,depth+1)
                +verify(mid,hi,multiplier,depth+1))

    lo = Q(0)
    count = 0
    for hi,multiplier in intervals:
        hi,multiplier = Q(hi),Q(multiplier)
        count += verify(lo,hi,multiplier)
        lo = hi
    # For larger g, the outer integral decreases. On the middle
    # interval, change d=g*u and use sqrt(y)*phi(y) <= 3^(-3/4).
    assert 27*Q(".439")**4 > 1 and Q("1.7321")**2 > 3
    middle_bound = Q(".439")*log_hi(2+Q("1.7321"))
    assert outer_integral(lo)+middle_bound < bound
    assert 216*bound**2 == Q(675,2)
    print(count,"rational intervals and one tail bound give 675/2.")


def main():
    weights_and_half_lines()
    balanced_switch_bound()
    assert 27*Q(".77")**2 > 16


if __name__ == "__main__":
    main()
