"""Rational first-comparison certificate for scalar Newton slices."""

from check_separable import A, B, LO, Q, peak, root, w


TOP = Q(".95")
LEFT, RIGHT = Q(".86"), Q(".90")
PARTS = 16


def other_norm(p, bound=TOP):
    return root(max(0,bound**2-p**2))


def trial(p, bound=TOP):
    """Choose a rational time. Its validity is checked on the whole box."""
    q = other_norm(p,bound).hi
    if p > Q(".91"):
        return min(Q("2.2"), Q("1.88")+24*(p-Q(".91")))
    return model_trial(p,q)


def model_trial(p,q):
    lo,hi = Q(1),min(Q(7,2),Q("0.999")/q) if q else Q(7,2)
    for _ in range(32):
        s = (lo+hi)/2
        d = p**2*(s/(1+s*p)-1)+q**2*(s/(1-s*q)-1)
        if d<0:
            lo=s
        else:
            hi=s
    return Q(round(10**7*(lo+hi)/2),10**7)


def comparisons(p0,p1,s,bound=TOP):
    q = other_norm(p0,bound).hi
    if not 1<=s<=Q(7,2) or s*q>=1 or B(q,s).hi>=peak(p0).lo:
        return None
    # A and B are convex as functions of squared magnitude here.
    return max(A(p,s).hi+max(0,B(other_norm(p,bound).hi,s).hi) for p in (p0,p1))


def dominant_speed(q,s,slack):
    beta=(s**3-1)/3
    return max(0,q-slack/(beta*q*q)) if beta>0 and q>0 else Q(0)


def dominant_small(q,s,slack):
    """A lower dominant speed and upper reciprocal at the trial."""
    if 12*slack>=1:
        return None
    speed=dominant_speed(q,s,slack)
    if not speed:
        return None
    x=s*speed
    if x>=1 or (w(-x)-w(x)-w(-speed)+w(speed)).lo<=slack:
        return None
    lo,hi=Q(0),Q(1)
    for _ in range(18):
        z=(lo+hi)/2
        if z**3>=12*slack:
            hi=z
        else:
            lo=z
    if hi>=1:
        return None
    return speed,(1-x)/(1-hi)


def time_upper(p,q,s,loss,dominant):
    """Upper actual time from the lower cost of moving past the trial."""
    def length_charge(speed,reciprocal,d):
        z=d*speed/(reciprocal+d*speed)
        return 2*sum(z**j/j for j in range(2,6))

    def charge(t):
        d=t-s
        smaller=length_charge(q,1+s*q,d)
        if dominant is not None:
            speed,reciprocal=dominant
            smaller=max(smaller,length_charge(speed,reciprocal,d))
        return length_charge(p,1+s*p,d)+smaller

    lo,hi = s,3*s
    for _ in range(18):
        t=(lo+hi)/2
        if charge(t)>=loss:
            hi=t
        else:
            lo=t
    assert charge(hi)>=loss
    return hi


def axial_shortfall(loss):
    """Upper inverse of omega_* obtained with positive Taylor terms."""
    lo,hi=Q(0),Q(1,2)
    assert sum(hi**j/j for j in range(2,7))>=loss
    for _ in range(18):
        x=(lo+hi)/2
        if sum(x**j/j for j in range(2,7))>=loss:
            hi=x
        else:
            lo=x
    return hi


def projection_loss(p0,p1,q,t,loss):
    """Lower residual of a second ray orthogonal in the endpoint metric."""
    if t*q>=1:
        return Q(0)
    B0=(p0-loss)/(1-p0)-t*p1
    h=p0/(1+t*p1)**2
    K=q*q*max(0,t-1/(1+q))/(1-t*q)**2
    N=max(q/(1-t*q)**2,q/(1-q)**3)
    distance=max(0,B0-K/h)/root(1/(1-p1)**2+(N/h)**2).hi
    return w(distance).lo


def cover(p0,p1,depth=0):
    s=trial((p0+p1)/2)
    margin=comparisons(p0,p1,s)
    if margin is not None and margin<=0:
        return 1,0
    if margin is not None and LEFT<=p0<p1<=RIGHT:
        # The theorem already covers lambda <= LO. Endpoints enclose all
        # small-coordinate norms in the remaining lambda range.
        q0,q1=other_norm(p1,LO).lo,other_norm(p0).hi
        assert 0<q0<=q1<Q(1,2)
        unit=margin/PARTS
        deficits=[axial_shortfall(unit*(i+1)) for i in range(PARTS)]
        dominant=[dominant_small(q0,s,(PARTS-k)*unit) for k in range(PARTS)]
        if all(projection_loss(
                p0,p1,q1,time_upper(p0,q0,s,unit*(j+1),dominant[i+j]),
                deficits[i])>(PARTS-i-j)*unit
               for i in range(PARTS) for j in range(PARTS-i)):
            return 0,1
    assert depth<14,(p0,p1,margin)
    mid=(p0+p1)/2
    a,b=cover(p0,mid,depth+1),cover(mid,p1,depth+1)
    return tuple(x+y for x,y in zip(a,b))


def remaining_cost():
    # All small-coordinate and short-time cases use the previous tests
    # with the larger TOP and its corresponding remaining norm.
    assert B(TOP,Q(".7")).hi<0
    assert B(other_norm(Q(".75")).hi,Q(1)).hi<Q(".03")
    assert w(-Q(".75")).hi*TOP**2/Q(".75")**2<Q("1.6")
    assert TOP**2+w(-other_norm(Q(".75")).hi).hi<Q("1.6")
    rows=((".75",".85","1"),(".85",".89","1.4"),(".89",".91","1.8"),
          (".91",".92","2.2"),(".92",".93","2.6"),(".93",".94","3.1"),
          (".94",str(TOP),"3.5"))
    for a,b,s in rows:
        a,b,s=map(Q,(a,b,s))
        assert s*other_norm(a).hi<1
        for p in (a,b):
            assert (A(p,s,1)+B(other_norm(p).hi,s,1)).hi<Q(".8")


if __name__=="__main__":
    remaining_cost()
    results=[cover(a,b) for a,b in ((Q(".75"),LEFT),(LEFT,RIGHT),(RIGHT,TOP))]
    assert results == [(4,0),(0,15),(4,0)]
    print("Scalar-only and projection boxes:",results)
    print(f"First comparison and persistence certified at {TOP}.")
