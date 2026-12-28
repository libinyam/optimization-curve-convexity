"""Exact demonstration of a physical two-term coalescence into one quadratic."""

from check_separable import Q, I, logI
from check_slice_profiles import Profile, second_trial
from check_two_log_threshold import outward, sq


def check():
    lengths=tuple(map(Q,('1.365','.5373','.0001','.0002')))
    signs=(1,-1,1,-1)
    profiles=tuple(Profile(a,a if s<0 else 0,0) for a,s in zip(lengths,signs))
    a,b,rate,S=second_trial(profiles)
    assert all(rate*x<1 for x in a)
    assert all(1+s*(x+y)>0 for s,x,y in zip(signs,a,b))
    q2=sum(x*x for x in a[2:])
    beta=sum(x*y for x,y in zip(a[2:],b[2:]))/q2
    variance=sum(y*y for y in b[2:])-q2*beta*beta
    assert variance>0
    assert a[0]*b[1]!=a[1]*b[0]
    assert sum(x*y for x,y in zip(a,b))-sum(x*y for x,y in zip(a[:2],b[:2]))==q2*beta
    assert S==sum(x*x for x in a[:2])+q2

    def value(x,y,coalesced):
        end=2 if coalesced else 4
        total=I(0)
        for s,h,k in zip(signs[:end],a[:end],b[:end]):
            u=outward(h*x+k*y)
            total+=(s-rate*h)*u-logI(1+s*u)
        if coalesced:
            u=outward(x+beta*y)
            total+=q2*(sq(u)/2-rate*u)
        return total

    original_gap=2*value(I(1),I(0),False)-value(I(1),I(1),False)
    assert original_gap.lo>Q('1e-5')

    def derivative(x):
        return sum(h*(h*x/(1+s*h*x)-rate*h) for s,h in zip(signs[:2],a[:2]))+q2*(x-rate)

    lo,hi=Q('.9999'),Q('1.0001')
    assert derivative(lo)<0<derivative(hi)
    for _ in range(36):
        m=(lo+hi)/2
        if derivative(m)<0:
            lo=m
        else:
            hi=m
    t=I(lo,hi)
    diagonal=I(q2)
    mixed=I(q2*beta)
    for s,h,k in zip(signs[:2],a[:2],b[:2]):
        entry=1/sq(1+s*h*t)
        diagonal+=h*h*entry
        mixed+=h*k*entry
    d=outward(-mixed/diagonal)
    gap=2*value(t,I(0),True)-value(t+d,I(1),True)
    assert gap.lo>Q('1e-5')
    assert Q('.96237')**2<rate**2*S<Q('.96239')**2
    print('Two weak logarithms replaced by one physical quadratic at exactly the same squared decrement.')
    print('Both first comparison gaps exceed 1e-5; the decrement lies in (.96237,.96239).')


if __name__=='__main__':
    check()
