"""Rational first-comparison certificate with shared endpoint stationarity."""

from check_separable import A, B, Q, excess, log, root, up, w
from check_slice_immediate import (
    axial_shortfall, comparisons, dominant_small, dominant_speed, other_norm,
    model_trial, projection_loss, time_upper, trial,
)

BOTTOM, TOP = Q(".95"), Q(".953")
LEFT, RIGHT = Q(".85"), Q(".9125")
PARTS = 20
RESIDUAL = Q(".815")


def reciprocal_lower(length, target, base):
    """Invert the least scalar curvature mass with both endpoint scales."""
    def mass(P):
        return 1+1/P-4/(1+P+length)

    lo,hi=base,max(base,1+length)
    if mass(lo)<=target:
        return lo
    for _ in range(16):
        p=(lo+hi)/2
        if mass(p)>target:
            lo=p
        else:
            hi=p
    return lo


def coupled_projection(p0,p1,q,s,t,chi,speed,settled):
    """Lower terminal residual for actual first times in [s,t]."""
    if t*q>=1:
        return Q(0)
    B0=(p0-chi)/(1-p0)-t*p1
    h=p0/(1+t*p1)**2
    K=q*q*(t-1/(1+q))/(1-t*q)**2
    N=q/(1-t*q)**2
    rest2=q*q-speed*speed
    under=max(0,1-s/(1+s*q))

    # The signed axial imbalance of the large coordinate over [s,t].
    def ratio(v):
        return (1-v/(1+v*p1))/(1-v*q)

    under_mass=rest2 if settled else q*q
    K=min(K,(p1*p1*max(0,ratio(s),ratio(t))+under_mass*under/(1-t*q))/(1+q))
    if speed:
        M=q+(p1*p1*max(0,1-s/(1+s*p1))+rest2*under)/speed
        P=reciprocal_lower(s*speed,M,1-t*q)
        dminus=q*(t-1/(1+q))
        dplus=q*max(0,1/(1-q)-s)
        distance=dminus if settled else max(dminus,dplus)
        rest=min(q,root(rest2).hi)
        K=min(K,q*dminus/P**2+rest2*(t-1/(1+rest))/(1-t*rest)**2)
        N=min(N,root((q*(1/P+distance/P**2))**2+rest2/(1-t*rest)**4).hi)
    value=max(0,B0-K/h)/root(1/(1-p1)**2+(N/h)**2).hi
    return w(value).lo


def interval_projection(p0,p1,q,s,t,chi,speed,settled,budget,depth=0):
    if coupled_projection(p0,p1,q,s,t,chi,speed,settled)>budget:
        return True
    if depth==5:
        return False
    m=(s+t)/2
    return interval_projection(p0,p1,q,s,m,chi,speed,settled,budget,depth+1) and \
        interval_projection(p0,p1,q,m,t,chi,speed,settled,budget,depth+1)


def cover_slack(p0,p1,q0,q1,s,chi,time_loss,slack,low,high,depth=0):
    """Split the allowance shared by small-profile loss and projection loss."""
    budget=slack-low
    speed=dominant_speed(q0,s,high)
    profile=dominant_small(q0,s,high)
    t=time_upper(p0,q0,s,time_loss,profile)
    if projection_loss(p0,p1,q1,s,chi)>budget and \
            interval_projection(p0,p1,q1,s,t,chi,speed,profile is not None,budget):
        return True
    if depth==4:
        return False
    middle=(low+high)/2
    return cover_slack(p0,p1,q0,q1,s,chi,time_loss,slack,low,middle,depth+1) and \
        cover_slack(p0,p1,q0,q1,s,chi,time_loss,slack,middle,high,depth+1)


def cover(p0,p1,depth=0):
    p=(p0+p1)/2
    s=trial(p,TOP) if p<=Q(".91") else min(Q("3"),Q("1.88")+24*(p-Q(".91")))
    margin=comparisons(p0,p1,s,TOP)
    if margin is not None and margin<=0:
        return 1,0
    if margin is not None and LEFT<=p0<p1<=RIGHT:
        q0,q1=other_norm(p1,BOTTOM).lo,other_norm(p0,TOP).hi
        assert 0<q0<=q1<Q(1,2)
        unit=margin/PARTS
        deficits=[axial_shortfall(unit*(i+1)) for i in range(PARTS)]
        if all(cover_slack(p0,p1,q0,q1,s,chi,unit*(j+1),slack,Q(0),slack)
               for i,chi in enumerate(deficits) for j in range(PARTS-i)
               for slack in (unit*(PARTS-i-j),)):
            return 0,1
    assert depth<13,(p0,p1,margin)
    mid=(p0+p1)/2
    a,b=cover(p0,mid,depth+1),cover(mid,p1,depth+1)
    return tuple(x+y for x,y in zip(a,b))


def initial_remainder(a,b,depth=0):
    p=(a+b)/2
    s=model_trial(p,other_norm(p,TOP).hi)
    assert 1<=s<=Q(7,2)
    if s*other_norm(a,TOP).hi<1 and all(
            (A(x,s,1)+B(other_norm(x,TOP).hi,s,1)).hi<RESIDUAL for x in (a,b)):
        return 1
    assert depth<15,(a,b,s)
    return initial_remainder(a,p,depth+1)+initial_remainder(p,b,depth+1)


def low_residual():
    half=RESIDUAL/2
    upper=Q("1.193")
    assert w(upper).lo>half
    assert B(upper,Q(".65")).hi<0
    assert upper**2-Q(".66")**2<Q(".995")**2
    excess(Q(".65"),Q(".66"),half/2,Q(".50"))
    for x in (Q(".85"),Q(".995")):
        assert Q(".65")*x*x-w(-Q(".65")*x).hi>half/2
    s=Q(".8")
    split=Q(".85")
    assert upper**2<2*split**2 and s*split**2>w(-s*split).hi
    high_coordinate=(log(1+s*split)-s*split/(1+s*split)).lo
    start=Q(".75")
    for i in range(100):
        a=start+(upper-start)*i/100
        b=a+(upper-start)/100
        q0=root(max(0,Q(".948")**2-b*b)).lo
        q1=root(upper**2-a*a).hi
        increase=min(s*x*x-w(-s*x).hi for x in (min(q0,split),min(q1,split)))
        if q1>split:
            increase=min(increase,high_coordinate)
        target=up(half-increase)
        lo,hi=Q(0),Q(".99")
        for _ in range(12):
            m=(lo+hi)/2
            if w(-m).hi<target:
                lo=m
            else:
                hi=m
        excess(s,a,target,lo)


if __name__=="__main__":
    assert B(TOP,Q(".7")).hi<0
    assert other_norm(Q(".75"),TOP).hi<Q(".59")
    assert (w(Q("1.4")*Q(".75"))-Q("1.4")*w(Q(".75"))).lo>Q(".06")
    assert B(other_norm(Q(".75"),TOP).hi,Q(1)).hi<Q(".06")
    results=[cover(a,b) for a,b in ((Q(".75"),LEFT),(LEFT,RIGHT),(RIGHT,TOP))]
    assert results==[(3,0),(0,18),(4,0)]
    print("Scalar-only and shared-stationarity boxes:",results)
    print(f"Immediate comparison certified at {TOP}.")
    assert w(-Q(".75")).hi*TOP**2/Q(".75")**2<2*RESIDUAL
    assert TOP**2+w(-other_norm(Q(".75"),TOP).hi).hi<2*RESIDUAL
    boxes=initial_remainder(Q(".75"),TOP)
    assert boxes==11
    print("Initial remainder boxes:",boxes)
    low_residual()
    print(f"Persistence certified by halving at residual <= {RESIDUAL}.")
