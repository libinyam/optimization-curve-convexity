"""Exclude a larger shift throughout the polynomial closed-extension family."""

from fractions import Fraction as Q
from math import comb
from sympy import Poly, Symbol
from check_axial_bound import log_lo
from check_closed_extension import extension_data, falling


ETA = Q(729, 7192)
RATIO = Symbol("r")


def admissible_ratio_interval(t_opt):
    """Enclose all r with t_opt*r/(1+r)^2 >= ETA, using symmetry."""
    assert t_opt/4 > ETA
    lo, hi = 0, 10000
    while hi-lo > 1:
        middle = (lo+hi)//2
        r = Q(middle, 10000)
        if t_opt*r/(1+r)**2 < ETA:
            lo = middle
        else:
            hi = middle
    lower = Q(lo, 10000)
    assert 0 < lower < 1 and t_opt*lower/(1+lower)**2 < ETA
    return lower, 1/lower


def check_degree(m):
    u, t_opt, _, _, _, inner, _ = extension_data(m)
    x = 1 - Q(5, 4*(m+1))
    F, D, L, T = (
        datum + RATIO*sum(
            c * falling(j+1, n) * x**(j+1-n) for j, c in inner.items()
        ) / (u-1)
        for n, datum in enumerate((x, 1, 0, 0))
    )
    H = D**2-F*L
    R = -2*D**3+3*F*D*L-F*F*T
    gap = Poly(4*H**3-R**2, RATIO)
    assert gap.degree() <= 6
    lower, upper = admissible_ratio_interval(t_opt)
    coefficients = [Q(gap.nth(j)) for j in range(7)]
    # Power coefficients after mapping [0,1] onto [lower,upper].
    powers = [
        sum(coefficients[j]*comb(j,k)*lower**(j-k)*(upper-lower)**k
            for j in range(k,7))
        for k in range(7)
    ]
    # Degree-six Bernstein coefficients on [0,1].
    bernstein = [
        sum(powers[j]*Q(comb(k,j),comb(6,j)) for j in range(k+1))
        for k in range(7)
    ]
    assert all(c < 0 for c in bernstein), m


def analytic_margins():
    assert extension_data(25)[3] == ETA
    anchor = Q(39,100)
    assert anchor/(2*(1+anchor)**2) < ETA
    assert anchor*Q(7,8) > Q(1,3) and 1/anchor < Q(8,3)
    assert 2*(1-Q(5,4*27))-1 > Q(9,10)
    assert log_lo(Q(4)) > Q(4,3)
    for sigma in (Q(1,3), Q(8,3)):
        assert (1+Q(15,7)*sigma)**3/(sigma*(1+sigma)**2) < 9
    assert Q(5*72,8) > Q(400,9)


if __name__ == "__main__":
    analytic_margins()
    for degree in range(26, 72):
        check_degree(degree)
    print("46 degree-six Bernstein tests exclude the larger shift at m=26,...,71.")
    print("The rational margins for the analytic obstruction at m >= 72 pass.")
