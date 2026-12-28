"""Exact signs of the first-profile shape variation at the sharp two-log start."""

from check_separable import Q, I
from check_two_log_threshold import sq, sqrt, outward
from check_two_log_critical import PEAK_LEFT, PEAK_RIGHT, gap
from check_weighted_two_logs import time


def check():
    dec=I('.9623695308','.9623695309')
    v=I(PEAK_LEFT,PEAK_RIGHT)
    kappa=gap(dec,v,'lambda').d
    w=outward(1/(1+sq(v)))
    p=outward(dec*sqrt(w))
    q=outward(-v*p)
    t=time(p,q,w)
    e,f=outward(1+t*p),outward(1+t*q)
    P,R=outward(p*(1-t*(1-p))),outward(q*(1-t*(1-q)))
    T=time(P,R,sq(P)/(sq(P)+sq(R)))
    a,c=outward(t*p),outward(-t*q)
    b,d=outward(e*T*P),outward(-f*T*R)
    y,z=outward(a+b),outward(c+d)
    assert b.lo>0 and d.hi<0 and z.lo>0 and z.hi<c.lo
    S=sq(a)+sq(c)
    # Multiplier in phi'_i(y_i)=s*a_i-mu*a_i/P_i².
    mu=outward((p-y/(1+y))*sq(e)/a)
    assert mu.lo>0
    common=outward((a*b+c*d-S-kappa*sqrt(S))/S)
    c_plus,c_minus=outward(common*a),outward(common*c)

    # Positive profile: the vary-and-rescale score increases up to a.
    assert (y-2*a-c_plus).lo>0
    positive_bound=outward(-sq(b)/(2*sq(e)*(1+y))-mu*b*a/(e*sq(e)))
    assert 4*positive_bound.hi<Q('-1.49')

    # Negative profile: the bracket reaches its minimum at c+c_minus/2.
    x=outward(c+c_minus/2)
    assert (2*z-2*c-c_minus).hi<0
    assert z.hi<x.lo and x.hi<c.lo
    distance=-c_minus/2
    negative_bracket=outward(-sq(distance)/((1-x)*sq(f))-mu*d*c/(f*sq(f)))
    assert -4*negative_bracket.lo<Q('-.86')
    print('At fixed decrement and angle, all slope-defect scores are < -1.49 and < -0.86.')

    # Upper coefficient of the sum of squared first lengths of weak extra terms.
    s=outward(1/t)
    weak=(1-2*s+mu+sq(s-mu)/2+(a*b+c*d-S)*(1-s)/S
          -kappa*(1-s/2)/sqrt(S))
    assert weak.hi<Q('-1.02')
    print('At fixed decrement and angle, the weak-term coefficient is < -1.02.')


if __name__=='__main__':
    check()
