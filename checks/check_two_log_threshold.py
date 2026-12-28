"""Exact instantaneous and tail bounds for two equal-weight logarithms."""
from check_separable import Q, I, logI, root, w
from check_slice_profiles import Profile, second_trial

LOW, HIGH = Q(".95"), Q(".9623695")
GRID = 10**14

def outward(v):
    return I(Q((GRID*v.lo).__floor__(),GRID),Q((GRID*v.hi).__ceil__(),GRID))

def sq(v):
    return I(max(0,v.lo,-v.hi)**2,max(v.lo*v.lo,v.hi*v.hi))

def sqrt(v):
    return I(root(max(0,v.lo)).lo,root(v.hi).hi)

def magnitude(v):
    return max(abs(v.lo),abs(v.hi))

def coordinate_data(a,v,signs):
    n=sqrt(1+sq(v))
    x=outward(a/n)
    return x,outward(x*signs[0]),outward(v*x*signs[1])

def time(p,q):
    """The first feasible root of the quadratic stationarity equation."""
    S=sq(p)+sq(q)
    C=p*q*(p+q-S)
    B=S*(1-p-q)
    disc=sq(B)+4*C*S
    if disc.hi<0:
        return None
    den=B+sqrt(disc)
    if den.lo<=0:
        return None
    t=outward(2*S/den)
    if t.lo<0 or min((1+t*p).lo,(1+t*q).lo)<=0:
        return None
    return t

def decrease(p,q,t):
    return sum(logI(outward(1+t*x))-t*x*(1-x) for x in (p,q))

def residual_cap(p,q):
    if max(p.hi,q.hi)>=1:
        return None
    return sum(max(w(-x.lo).hi,w(-x.hi).hi) for x in (p,q))

def step(p,t):
    return outward(p*(1-t*(1-p)))

def dc(p,t):
    return outward(2*t*p-(t*t*p)/(1+t*p))

def dt(p,t):
    return outward(2*p*(t/(1+t*p)-1)-(t*t*sq(p))/sq(1+t*p))

def compare(a,v,signs,need_gradient=True):
    z,p,q=coordinate_data(a,v,signs)
    t=time(p,q)
    if t is None:
        return None,None,None
    P,V=step(p,t),step(q,t)
    f=decrease(p,q,t)
    cap=residual_cap(P,V)
    if cap is not None and cap<f.lo:
        return cap-f.lo,None,None
    T=time(P,V)
    if T is None:
        return None,None,None
    hi=(decrease(P,V,T)-f).hi
    if not need_gradient or hi<0:
        return hi,None,None
    curv=sq(p)/sq(1+t*p)+sq(q)/sq(1+t*q)
    if curv.lo<=0:
        return hi,None,None
    Sp,Sq=-dt(p,t)/curv,-dt(q,t)/curv
    m,n=dc(P,T),dc(V,T)
    time_as_parameter=-m*p*(1-p)-n*q*(1-q)
    gp=m*(1-t*(1-2*p))+time_as_parameter*Sp-dc(p,t)
    gq=n*(1-t*(1-2*q))+time_as_parameter*Sq-dc(q,t)
    return hi,(p*gp+q*gq)/a,(-p*v*gp+signs[1]*z*gq)/(1+sq(v))

def midpoint(v):
    return (v.lo+v.hi)/2

def cover(a,v,signs,depth=0):
    hi,ga,gv=compare(a,v,signs)
    if hi is not None and hi<0:
        return 1
    if ga is not None:
        if a.lo<a.hi and (ga.lo>=0 or ga.hi<=0):
            return cover(I(a.hi if ga.lo>=0 else a.lo),v,signs,depth+1)
        if v.lo<v.hi and (gv.lo>=0 or gv.hi<=0):
            return cover(a,I(v.hi if gv.lo>=0 else v.lo),signs,depth+1)
        center,_,_=compare(I(midpoint(a)),I(midpoint(v)),signs,False)
        if center is not None and center+magnitude(ga)*(a.hi-a.lo)/2+magnitude(gv)*(v.hi-v.lo)/2<0:
            return 1
        ra,rv=magnitude(ga)*(a.hi-a.lo),magnitude(gv)*(v.hi-v.lo)
    else:
        ra,rv=8*(a.hi-a.lo),v.hi-v.lo
    assert depth<39,(a.lo,a.hi,v.lo,v.hi,signs,hi)
    if ra>rv or v.lo==v.hi:
        m=midpoint(a)
        assert a.lo<m<a.hi
        return cover(I(a.lo,m),v,signs,depth+1)+cover(I(m,a.hi),v,signs,depth+1)
    m=midpoint(v)
    assert v.lo<m<v.hi
    return cover(a,I(v.lo,m),signs,depth+1)+cover(a,I(m,v.hi),signs,depth+1)


def continue_after_first(a,v,signs,depth=0):
    _,p,q=coordinate_data(a,v,signs)
    t=time(p,q)
    if t is not None:
        P,V=step(p,t),step(q,t)
        r=residual_cap(P,V)
        if (sq(P)+sq(V)).hi<=LOW**2 or (r is not None and r<=Q(".8")):
            return 1
    assert depth<28,(a.lo,a.hi,v.lo,v.hi,signs)
    if 8*(a.hi-a.lo)>v.hi-v.lo:
        m=midpoint(a)
        return continue_after_first(I(a.lo,m),v,signs,depth+1)+ \
            continue_after_first(I(m,a.hi),v,signs,depth+1)
    m=midpoint(v)
    return continue_after_first(a,I(v.lo,m),signs,depth+1)+ \
        continue_after_first(a,I(m,v.hi),signs,depth+1)


def witness():
    a0,a1=map(Q,("1.364992425595",".537293479095"))
    profiles=(Profile(a0,0,0),Profile(a1,a1,0))
    a,b,s,S=second_trial(profiles)
    assert a[0]+b[0]>a[0] and 0<a[1]+b[1]<a[1]
    assert a[0]*b[1]!=a[1]*b[0]
    assert sum((p.mass-s*x)*d for p,x,d in zip(profiles,a,b))<0
    gap=2*sum(p.value for p in profiles)-sum(
        p.at(x+d)[0] for x,d,p in zip(a,b,profiles))+s*(sum(x*d for x,d in zip(a,b))-S)
    assert Q(".96236955")**2<s*s*S<Q(".96236956")**2
    assert gap.lo>Q(".000000079")
    print("Two-log failure bracket: (0.96236955, 0.96236956), gap > 7.9e-8.")


if __name__=="__main__":
    box=(I(LOW,HIGH),I(0,1))
    signs=((1,1),(-1,-1),(1,-1),(-1,1))
    continuations=[continue_after_first(*box,pair) for pair in signs]
    assert continuations==[98,12,194,6]
    print("Continuation boxes:",continuations,flush=True)
    comparisons=[cover(*box,pair) for pair in signs]
    assert comparisons==[243,346,1653,59]
    print("First-comparison boxes:",comparisons,flush=True)
    witness()
