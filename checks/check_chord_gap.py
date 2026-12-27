"""Rational start-state exclusions using second-ray stationarity."""

from fractions import Fraction as Q
from functools import lru_cache
from check_axial_bound import log_lo
from check_coupled_rays import ceil_frac, log_hi
from check_reachable_rays import arc_switch, cube_upper, sqrt_upper, tangent_bounds


@lru_cache(maxsize=2048)
def distance_lower(a, q, grid=1000):
    """Round the switch in the sharp lower-distance comparator up."""
    target = log_hi(1/(1-a))-a-q
    left,right = 0,grid-1
    while right-left > 1:
        middle = (left+right)//2
        b = Q(middle,grid)
        if log_lo((1+b)/(1-b))-2*b >= target:
            right = middle
        else:
            left = middle
    b = Q(right,grid)
    assert log_lo((1+b)/(1-b))-2*b >= target
    return b


@lru_cache(maxsize=2048)
def chord_constant(R, gap):
    eta = cube_upper(12*gap)
    z = 2*sqrt_upper(gap*eta)/(1-eta)
    assert 0 < eta < 1 and z < 1
    A = 1+R
    return 8*(A*A-1/A)/(3*(1-eta)**4*(1-z))


def chord_gap(box, low, high, *, refined=False, coupling=None, desired=None, signed=False):
    (a0,a1),(t0,t1),(w0,w1) = box
    if a0 < Q(".87") or w0 <= 0 or t0 <= Q(".65"):
        return Q(0)
    R0,R1 = t0/(1-t0),t1/(1-t1)
    x = 2*w1/(1+w1*w1)
    b = distance_lower(a1,low,16000 if refined else 1000)
    T0 = max(a0/(1+a0),(a0-2*b*b/(1+b))/(1-a0))
    high_rounded = Q(ceil_frac(high*10000),10000)
    a_rounded = Q((a0*16000).__floor__(),16000)
    _,T1 = tangent_bounds(a0,a1,arc_switch(high_rounded,a_rounded))
    if R0 < T1*x or T0 > T1:
        return Q(0)
    axial = t0-a1*x
    scalar = axial*(R0/T1 if axial>=0 else R1/T0)+a0-t1*x
    if refined:
        gap = refined_chord_gap(box,T0,T1,R0,R1,scalar,desired,signed)
        if coupling is not None and (gap == 0 if desired else gap < Q(".0002")):
            from check_ray_coupling import coupled_loss
            gap = max(gap,coupled_loss(box,low,high,T0,T1,*coupling,desired=desired,signed=signed))
        return gap
    if scalar <= 0:
        return Q(0)
    y = (1-w0*w0)/(1+w0*w0)
    if y == 0:
        return Q(0)
    required = (scalar/y)**2
    R = Q(ceil_frac(R1*1000),1000)
    for gap in map(Q,(".0016",".0008",".0004",".0002",".0001",".00005",".000025")):
        if gap*chord_constant(R,gap) < required:
            return gap
    return Q(0)


def refined_chord_gap(box,T0,T1,R0,R1,scalar,desired,signed):
    from check_diagonal_interpolation import relative_defect_cap, signed_stationarity_upper, stratified_constant

    (a0,a1),(t0,t1),(w0,w1) = box
    if w1 == 1:
        return Q(0)
    y = (1-w0*w0)/(1+w0*w0)
    x = 2*w0/(1+w0*w0)
    positive = max(Q(0),scalar/y)
    axial = t1-a0*x
    k_upper = (axial*(R1/T0 if axial>=0 else R0/T1)+a1-t0*x)/y
    negative = max(Q(0),-k_upper)
    if not positive and not negative:
        return Q(0)
    gamma = (R1/T0-x)*(1+w1*w1)/(1-w1*w1)
    lower = Q((50*R0).__floor__(),50)
    upper = Q(ceil_frac(50*R1),50)
    gaps = (desired,) if desired else map(Q,(".004",".003",".002",".0016",".0012",".001",
            ".0008",".0006",".0005",".0004",".0003",".00025",".0002",".00015",".0001",
            ".000075",".00005",".000025"))
    for gap in gaps:
        required = positive
        if negative:
            eta = relative_defect_cap(gap,Q(0))
            excess = (1+1/(1+R0))*sqrt_upper(gap*eta)/(1-eta)**3
            required = max(required,negative-gamma*excess)
        if required**2 > gap*stratified_constant(lower,upper,gap):
            return gap
        if signed and positive:
            x1 = 2*w1/(1+w1*w1)
            gamma0 = (R0/T1-x1)/y
            if positive > signed_stationarity_upper(lower,upper,gamma0,gap):
                return gap
    return Q(0)


def check_identities():
    import sympy as sp

    r,s,t = sp.symbols("R s t", positive=True)
    A=1+r
    primitive = -A/(1+t)**2+2/(1+t)
    weight = (r-s)**2/((1+s)**2*A)
    assert sp.cancel(primitive.subs(t,r)-primitive.subs(t,s)-weight) == 0
    I = 1/(1+s)-1/A
    assert sp.cancel(I**2-weight/A) == 0
    print("Chord weight, curvature-defect comparator, and transport weight agree.")


def check_retained_states():
    cases = (
        (((".8739968",".874"),(".7703847",".7703865"),(".6522092",".6522103")),
         ".3995",".40"),
        (((".8732490",".87325"),(".7874635",".7874645"),(".6713786",".6713792")),
         ".41",".42"),
    )
    for intervals,lo,hi in cases:
        box = [tuple(map(Q,interval)) for interval in intervals]
        assert chord_gap(box,Q(lo),Q(hi)) >= Q(".0001")
    print("Two retained start boxes have a certified diagonal loss above 1/10000.")


if __name__ == "__main__":
    check_identities()
    check_retained_states()
