"""Rational motion exclusions from the remaining decrease and intrinsic length."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from check_axial_bound import log_lo
from check_coupled_rays import bound_dot, log_hi, tangent


@lru_cache(maxsize=2048)
def arc_switch(top_cost, initial):
    """Round the maximizing switch up on a 1/1000 grid."""
    defect = top_cost-initial+log_hi(1+initial)
    lo,hi = 0,999
    while hi-lo > 1:
        mid = (lo+hi)//2
        b = Q(mid,1000)
        if log_lo((1+b)/(1-b))-2*b >= defect:
            hi = mid
        else:
            lo = mid
    b = Q(hi,1000)
    assert log_lo((1+b)/(1-b))-2*b >= defect
    return b


def stretch(a, switch):
    """Upper bound on exp(intrinsic length) for the remaining first ray."""
    return (1+a)/(1-switch**2) if a>=switch else 1/(1-a)


def coordinates(box):
    """Bounds for the physical U,V components, before reachability tests."""
    _,(t0,t1),(w0,w1) = box
    R0,R1 = t0/(1-t0),t1/(1-t1)
    x0,x1 = (2*w/(1+w*w) for w in (w0,w1))
    p = min(abs(w0),abs(w1)) if w0*w1>0 else Q(0)
    q = max(abs(w0),abs(w1))
    return (min(R0*x0,R1*x0),max(R0*x1,R1*x1),
            R0*(1-q*q)/(1+q*q),R1*(1-p*p)/(1+p*p))


def arc_outside(box, switch, lower, upper):
    a0,a1 = box[0]
    U0,U1,V0,V1 = coordinates(box)
    B = stretch(a1,switch)
    V1 = min(V1,upper*B)
    shear = V1*(B**2-B**-2)/2
    return (V1<V0 or V1<lower/B or U0>a1/(1-a1)+shear
            or U1<a0/(1+a0)-shear)


def tangent_bounds(a0, a1, switch):
    """Upper bounds for the reciprocal tangent scale and affine length."""
    scale, length = Q(0), Q(0)
    if a0 <= switch:
        a = min(a1, switch)
        scale, length = 1/(1-a), a/(1-a)
    if a1 >= switch:
        a = max(a0, switch)
        offset = 2*switch**2/(1-switch)
        scale = max(scale, (1+switch)/((1+a)*(1-switch)))
        length = max(length, (a+offset)/(1+a), (a1+offset)/(1+a1))
    return scale, length


def joint_outside(box, switch, lower, upper):
    """Use the full endpoint metric comparison in the ray corridor."""
    a0,a1 = box[0]
    U0,U1,V0,V1 = coordinates(box)
    E = stretch(a1,switch)
    V0,V1 = max(V0,lower/E),min(V1,upper*E)
    if V0 > V1:
        return True
    rho,T = tangent_bounds(a0,a1,switch)
    B0,B1 = max(1/E,lower/V1),min(E,upper/V0)
    if B0 > B1:
        return True
    x,y = E**2,E**-2
    p,q = max(y,1/(1+a1)**2),min(x,rho**2)
    if p > q:
        return True
    z = min(q,max(p,(x+y)/2))
    squared = min((q*x-1)*(1-B0**2/x), (1-p/x)*(B1**2*x-1), (z*x-1)*(1-z/x))
    w = V1**2*max(0,squared)
    return ((U0>T and (U0-T)**2>w)
            or (U1<a0/(1+a0) and (a0/(1+a0)-U1)**2>w))


SCALE = 10**9


def cube_upper(x):
    scaled = (x.numerator*SCALE**3)//x.denominator
    root = 1 << ((scaled.bit_length()+2)//3)
    while root:
        candidate = (2*root+scaled//(root*root))//3
        if candidate >= root:
            break
        root = candidate
    assert root**3 <= scaled < (root+1)**3
    return Q(root+1,SCALE)


def sqrt_upper(x):
    return Q(1+isqrt((x.numerator*SCALE**2)//x.denominator),SCALE)


@lru_cache(maxsize=128)
def accumulated_defect_bound(q_hi,initial):
    return q_hi-initial+log_hi(1+initial)


def defect_cap(box, zs, q_lo, q_hi, initial):
    (a0,a1),(t0,t1),(w0,w1) = box
    z = zs[int(a0*16000)]
    g = max(bound_dot(a,z,w0,w1) for a in (a0,a1))
    p,L = tangent((t0+t1)/2)
    t = t1 if g>=p else t0
    from_comparator = (g-p)*t/(1-t)+L-p-q_lo-a0+log_hi(1+a0)
    return min(from_comparator,accumulated_defect_bound(q_hi,initial))


def deficit_outside(box, zs, q_lo, q_hi, initial):
    a0,a1 = box[0]
    defect = defect_cap(box,zs,q_lo,q_hi,initial)
    if defect < 0:
        return True
    if defect > Q(".01"):
        return False
    A = (1+a1)**2*defect
    mass = cube_upper(12*A)
    if mass >= 1-a1:
        return False
    cross = sqrt_upper(mass*A)
    b_mass = cube_upper(11*A)
    U0,U1,_,V1 = coordinates(box)
    factor = 2/(1-mass/(1-a1))
    transverse = factor*V1*(b_mass+cross/(1-a1*a1))
    longitudinal = factor*cross/(1-a1)
    return (U0 > a1/(1+a1)+transverse+longitudinal
            or U1 < a0/(1+a0)-transverse)
