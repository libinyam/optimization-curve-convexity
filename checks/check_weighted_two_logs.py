"""Rational interval certification for two independent weighted logarithms."""

from functools import lru_cache

from check_separable import Q, I, log, root, down, up
from check_two_log_threshold import midpoint, magnitude, sq, sqrt, outward

LOW, HIGH = Q('.953'), Q('.96236956')
SIGNS = ((1, 1), (-1, -1), (-1, 1), (1, -1))


@lru_cache(maxsize=32768)
def integral_at(x, derivative=False):
    """I(x)=(x-log(1+x))/x² and its derivative, with removable zero."""
    assert x > -1
    if abs(x) <= Q(1, 8):
        # 1/(j+2) and (j+1)/(j+3) are bounded by one.
        if derivative:
            total = sum((-1)**(j+1)*(j+1)*x**j/(j+3) for j in range(12))
        else:
            total = sum((-x)**j/(j+2) for j in range(12))
        error = abs(x)**12/(1-abs(x))
        return I(down(total-error), up(total+error))
    val = (x-log(1+x))/x**2
    if derivative:
        val = (1/(1+x)-2*val)*(1/x)
    return val


def integral(x, derivative=False):
    a,b = integral_at(x.lo, derivative),integral_at(x.hi, derivative)
    return outward(I(a.lo,b.hi) if derivative else I(b.lo,a.hi))


@lru_cache(maxsize=65536)
def scalar_time(p,q,w):
    """First accessible root, including the limit if a share vanishes."""
    assert max(p,q)<1 and 0<=w<=1
    b=1-p-q
    delta=p-q
    disc=(1+delta)**2-4*w*delta
    assert disc>=0
    lo,hi=root(disc).lo,root(disc).hi
    if b+lo<=0:
        return None
    return outward(I(2/(b+hi),2/(b+lo)))


def time(p,q,w):
    """The root is increasing in either raw coordinate and monotone in w."""
    if max(p.hi,q.hi)>=1:
        return None
    left=scalar_time(p.lo,q.lo,w.lo if p.lo>=q.lo else w.hi)
    right=scalar_time(p.hi,q.hi,w.hi if p.hi>=q.hi else w.lo)
    if left is None or right is None:
        return None
    return I(left.lo,right.hi)


@lru_cache(maxsize=32768)
def atom_point(p,t):
    return t-t*t*integral_at(t*p)


def atom(p,t):
    """Bounds for t - t² I(tp), increasing in p and concave in t."""
    if (1+t*p).lo<=0:
        return None
    hi_t=max(t.lo,min(t.hi,1/(1-p.hi)))
    low=min(atom_point(p.lo,t.lo).lo,atom_point(p.lo,t.hi).lo)
    return outward(I(low,atom_point(p.hi,hi_t).hi))


def atom_gradient(p,t):
    return outward(-t*sq(t)*integral(outward(t*p),True))


def sum_weighted(F,G,w):
    low=min(w0*F.lo+(1-w0)*G.lo for w0 in (w.lo,w.hi))
    high=max(w0*F.hi+(1-w0)*G.hi for w0 in (w.lo,w.hi))
    return outward(I(low,high))


def state(box,signs):
    a,v,u,z=box
    # Use the rational identity for the share, including u=z=0 limits.
    w=outward(1/(1+sq(v)))
    n=sqrt(w)
    p=outward(signs[0]*a*n*u)
    q=outward(signs[1]*a*n*v*z)
    t=time(p,q,w)
    if t is None:
        return None
    K,L=outward(1-t*(1-p)),outward(1-t*(1-q))
    P,Q1=outward(p*K),outward(q*L)
    M,N=outward(w*sq(K)),outward((1-w)*sq(L))
    return p,q,w,t,K,L,P,Q1,M,N,n


def residual(P,Q1,M,N):
    if max(P.hi,Q1.hi)>=1:
        return None
    return outward(M*integral(-P)+N*integral(-Q1))


def compare(box,signs,need_gradient=True):
    a,v,u,z=box
    values=state(box,signs)
    if values is None:
        return None,None
    p,q,w,t,K,L,P,Q1,M,N,n=values
    h=residual(P,Q1,M,N)
    baseline=Q(1)/(1+a.hi)
    if h is not None and h.hi<baseline/2:
        return h.hi-baseline/2,None
    F,G=atom(p,t),atom(q,t)
    if F is None or G is None:
        return None,None
    first=sum_weighted(F,G,w)
    if h is not None and h.hi<first.lo:
        return h.hi-first.lo,None
    if (M+N).lo<=0:
        return None,None
    w2=I(M.lo/(M.lo+N.hi),M.hi/(M.hi+N.lo))
    T=time(P,Q1,w2)
    if T is None:
        return None,None
    H,J=atom(P,T),atom(Q1,T)
    if H is None or J is None:
        return None,None
    bound=(M*H+N*J-first).hi
    if bound<0 or not need_gradient:
        return bound,None
    # Envelope theorem twice and implicit differentiation of first time.
    C,D=outward(w/sq(1+t*p)),outward((1-w)/sq(1+t*q))
    curvature=C+D
    if curvature.lo<=0:
        return bound,None
    B1,B2=outward(M*atom_gradient(P,T)),outward(N*atom_gradient(Q1,T))
    C1,C2=outward(2*w*K*H+B1*p),outward(2*(1-w)*L*J+B2*q)
    gt=outward(C1*(p-1)+C2*(q-1))
    time_p,time_q=outward(sq(t)*C/curvature),outward(sq(t)*D/curvature)
    time_w=outward(sq(t)*(p-q)/((1+t*p)*(1+t*q)*curvature))
    gp=outward(C1*t+B1*K-w*atom_gradient(p,t)+gt*time_p)
    gq=outward(C2*t+B2*L-(1-w)*atom_gradient(q,t)+gt*time_q)
    gw=outward(sq(K)*H-sq(L)*J-F+G+gt*time_w)
    ga=outward((p*gp+q*gq)/a)
    gv=outward(w*(-p*v*gp+signs[1]*a*n*z*gq-2*v*w*gw))
    gu,gz=outward(signs[0]*a*n*gp),outward(signs[1]*a*n*v*gq)
    return bound,(ga,gv,gu,gz)


def replace(box,i,value):
    return box[:i]+(value,)+box[i+1:]


def cover(box,signs,depth=0):
    hi,gradient=compare(box,signs)
    if hi is not None and hi<0:
        return 1,0
    if gradient is not None:
        if signs==(1,-1) and box[2].lo>=Q('.9') and box[3].lo>=Q('.85'):
            extended=box[:2]+(I(box[2].lo,1),I(box[3].lo,1))
            if box[2].hi==box[3].hi==1:
                ext_hi,ext_gradient=hi,gradient
            else:
                ext_hi,ext_gradient=compare(extended,signs)
            if ext_hi is not None and ext_hi<0:
                return 1,0
            if ext_gradient is not None and min(g.lo for g in ext_gradient[2:])>0:
                return 0,1
        for i,(x,d) in enumerate(zip(box,gradient)):
            if x.lo<x.hi and (d.lo>0 or d.hi<0):
                if i>=2 or signs!=(1,-1):
                    return cover(replace(box,i,I(x.hi if d.lo>0 else x.lo)),signs,depth+1)
        scores=[magnitude(d)*(x.hi-x.lo) for x,d in zip(box,gradient)]
        center,_=compare(tuple(I(midpoint(x)) for x in box),signs,False)
        if center is not None and center+sum(scores)/2<0:
            return 1,0
    else:
        scores=[c*(x.hi-x.lo) for x,c in zip(box,(8,3,2,1))]
    i=max(range(len(scores)),key=scores.__getitem__)
    x=box[i]
    assert depth<75 and x.lo<x.hi, (signs,tuple((float(y.lo),float(y.hi)) for y in box),hi,depth)
    m=midpoint(x)
    left=cover(replace(box,i,I(x.lo,m)),signs,depth+1)
    right=cover(replace(box,i,I(m,x.hi)),signs,depth+1)
    return tuple(x+y for x,y in zip(left,right))


def continuation(box,signs,depth=0):
    values=state(box,signs)
    if values is not None:
        p,q,w,t,K,L,P,Q1,M,N,n=values
        h=residual(P,Q1,M,N)
        if ((M+N).hi*box[0].hi**2<=LOW**2 or
                h is not None and h.hi*box[0].hi**2<=Q('.815')):
            return 1
    scores=[c*(x.hi-x.lo) for x,c in zip(box,(8,3,2,1))]
    i=max(range(len(scores)),key=scores.__getitem__)
    x=box[i]
    assert depth<45 and x.lo<x.hi,(signs,box)
    m=midpoint(x)
    return continuation(replace(box,i,I(x.lo,m)),signs,depth+1)+continuation(replace(box,i,I(m,x.hi)),signs,depth+1)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('chart',type=int,choices=range(4),nargs='?')
    parser.add_argument('--continuation',action='store_true')
    args=parser.parse_args()
    box=(I(LOW,HIGH),I(0,1),I(0,1),I(0,1))
    indices=range(4) if args.chart is None else (args.chart,)
    for index in indices:
        sign=SIGNS[index]
        if not args.continuation:
            print(sign,'comparison',cover(box,sign),flush=True)
        print(sign,'continuation',continuation(box,sign),flush=True)
