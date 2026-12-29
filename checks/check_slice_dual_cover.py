"""Replay a rational split cover of exact Newton affine-slice comparisons.

Floating-point discovery is not needed for this check. Arb supplies outward
real intervals with binary rational endpoints and rigorous logarithms.
"""

import json
from pathlib import Path
from fractions import Fraction as Q

from flint import arb, ctx, fmpq

from check_separable import A as model_A, B as model_B, excess, log, root, up, w as scalar_w
from check_slice_immediate import comparisons, other_norm, trial
import check_slice_stationarity as previous

ctx.prec=82

def A(x):
    if isinstance(x,arb):return x
    if isinstance(x,Q):return arb(fmpq(x.numerator,x.denominator))
    return arb(x)


def hull(l,r):
    return A(l).union(A(r))


def vmax(x,y):
    return hull(max(x.lower(),y.lower()),max(x.upper(),y.upper()))


def vmin(x,y):
    return hull(min(x.lower(),y.lower()),min(x.upper(),y.upper()))


def clip0(x):
    return hull(max(A(0),x.lower()),max(A(0),x.upper()))


def omega_interval(x):
    """Monotone enclosure on each side of the minimum at zero."""
    l,r=x.lower(),x.upper()
    if not (l>-1):return None
    wl,wr=l-l.log1p(),r-r.log1p()
    if l>=0:return hull(wl,wr)
    if r<=0:return hull(wr,wl)
    return hull(0,max(wl.upper(),wr.upper()))


def drop(u,P,length,sgn):
    """Rigorous upper value on a scalar reciprocal piece."""
    U,P=u.upper(),P.upper()
    if U<=0:return A(0)
    h=U*P
    if length is None:
        return omega_interval(-h) if h<1 else None
    L=length.upper()
    if L<=0:return A(0)
    k=L/P
    # For negative slope the unconstrained local optimum is always finite.
    if (1-sgn*h)>0:
        hit=h/(1-sgn*h)
        if hit<=k or (sgn<0 and not k<1):
            return omega_interval(-sgn*h)
        if not (hit>k):
            what=omega_interval(-sgn*h)
            if what is not None:return what
    v=omega_interval(sgn*k)
    if v is None:return None
    return U*L-v


def backward(u,P,B,C,left,middle,right):
    """Exact three phase comparison with interval-enclosed phase data."""
    if u.upper()<=0:return A(0)
    value=A(0)
    prefix=A(0)
    for radius,next_radius,length,sgn in ((P,C,right,1),(C,B,middle,-1)):
        local=drop(u,radius,length,sgn)
        if local is None:return None
        value=max(value,(prefix+local).upper())
        change=length/(radius*next_radius)
        if u.upper()<=change.lower():return value
        v=omega_interval(sgn*length/radius)
        if v is None:
            # Use the actual endpoint ratio (same variable at both joins).
            v=omega_interval(next_radius/radius-1)
            if v is None:return None
        prefix=prefix+u*length-v
        u=u-change
    local=drop(u,B,None,1)
    return None if local is None else max(value,(prefix+local).upper())


def mass_bounds(a,A,s):
    # Companion can be one whole term of length A in the dual.
    la=a/(1+a)
    ha=s*a+(s-1/(1+A))*A*A/a
    if A<1:
        la=vmax(la,s*a+(s-1/(1-A))*A*A/a)
    if a<1:
        ha=vmin(ha,a/(1-a))
    return la,ha


def y_range(a,p,mu,m,ell,B,C,P,M):
    alpha=p-mu*a/(P*P)
    g=1/B-1
    h=g+ell/(B*C)
    if alpha<g and alpha>-1:
        return alpha/(1+alpha)
    if alpha>g and alpha<h:
        den=2-(1+alpha)*B
        if den>0:return 2*m-1+B/den
    if alpha>h and alpha<M:
        den=alpha-M+1/P
        if den>0:return a+P-1/den
    if alpha>M:
        den=M+1/P-alpha
        if den>0:return a-P+1/den
    if alpha<M and alpha>-1:
        # Even when the pieces overlap the scalar gradient lower bound
        # gives the following enclosure of the optimizing trial.
        u=alpha.upper()
        hi=a.upper()
        if u<=0:hi=A(0)
        elif u<1:hi=min(hi,(u/(1-u)).upper())
        u=alpha.lower()
        lo=(u/(1+u)).lower() if u<0 else A(0)
        return hull(lo,hi)
    return None


def comp_atom(a,s,mu,gamma,rb,fb,grad=True):
    """Companion support and optional envelope derivatives in a shape box."""
    r,f=hull(*rb),hull(*fb)
    ell=a*f
    m=a*(1-f)*r
    right=a*(1-f)*(1-r)
    B,C,P=1-m,1-m+ell,1-a+2*ell
    if not (B>0 and C>0 and P>0):return None,None
    X=2*ell/(B*C)
    M=1/P-1+X
    p=s*a
    z=p-M-mu*a/(P*P)
    val=-a-P.log()+(a-1+2*B)*X -p*a-gamma*a*(M-p)
    if z.upper()>0:
        vf=drop(z,P,None,1)
        if vf is None:return None,None
    else:vf=A(0)
    if z.lower()<0:
        vb=backward(-z,P,B,C,m,ell,right)
        if vb is None:return None,None
    else:vb=A(0)
    val=val+max(vf.upper(),vb.upper())
    if not grad:return val,None
    y=y_range(a,p,mu,m,ell,B,C,P,M)
    if y is None:return val,None
    end=m+ell
    theta=(2-gamma)*a
    J1=ell*(B+C)/(2*B*B*C*C)
    mid=m+B*ell/(B+C)
    if y<=m:
        mix=A(0)
    elif y>=end:
        mix=y-mid
    elif ell>0 and y>m and y<end:
        D=B+y-m
        if not D>0:return val,None
        mix=C*C*(D-B)**2/(D*ell*(B+C))
    else:
        mix=hull(max(A(0),(y-end).lower()),max(A(0),(y-m).upper()))
    Mpart=J1*(theta-2*mid-mix)
    J2=right*(P+C)/(2*P*P*C*C)
    mid2=a-P*right/(P+C)
    if y<=end:
        mix2=A(0)
    elif y>=a:
        mix2=y-mid2
    else:
        mix2=hull(max(A(0),(y-a).lower()),max(A(0),(y-end).upper()))
    Ppart=J2*(2*mid2+mix2-theta)+mu*a*(y-a)/(P*P*P)
    if y.upper()>a.lower():
        length=clip0(y-a)
        Ppart+=length**2/(2*P*P*(P+length))
    return val,(4*a*(1-f)*Mpart,4*a*(Ppart-r*Mpart))


def comp_cover(a,s,mu,gamma,target,budget=12000):
    stack=[((Q(0),Q(1)),(Q(0),Q(1)),0)]
    n=0
    while stack:
        r,f,d=stack.pop()
        n+=1
        if n>budget or d>=32:return False,n
        b,g=comp_atom(a,s,mu,gamma,r,f)
        if b is not None and b.upper()<target:continue
        if g is not None:
            if r[0]<r[1] and (g[0]>=0 or g[0]<=0):
                k=r[1] if g[0]>=0 else r[0]
                stack.append(((k,k),f,d+1));continue
            if f[0]<f[1] and (g[1]>=0 or g[1]<=0):
                k=f[1] if g[1]>=0 else f[0]
                stack.append((r,(k,k),d+1));continue
            h,_=comp_atom(a,s,mu,gamma,(sum(r)/2,)*2,(sum(f)/2,)*2,False)
            gr=abs(g[0]).upper()*A(r[1]-r[0]);gf=abs(g[1]).upper()*A(f[1]-f[0])
            if h is not None and (h.upper()+(gr+gf)/2).upper()<target:continue
            split_r=gr.upper()>gf.upper()
        else:split_r=r[1]-r[0]>f[1]-f[0]
        if r[0]<r[1] and (split_r or f[0]==f[1]):
            j=sum(r)/2
            stack.extend([((r[0],j),f,d+1),((j,r[1]),f,d+1)])
        else:
            j=sum(f)/2
            stack.extend([(r,(f[0],j),d+1),(r,(j,f[1]),d+1)])
    return True,n

def sqrtnonneg(x):
    return hull(max(A(0),x.lower()).sqrt(),max(A(0),x.upper()).sqrt())


def floors(a,M):
    e=(1+a)*M-a
    e=hull(max(A(0),e.lower()),max(A(0),e.upper()))
    return 2*(1+a)/(2+e+sqrtnonneg(e*(e+8)))


def roof(a,M):
    v=(M+1)*(a-1)
    return (v+3+sqrtnonneg((v+1)*(v+9)))/(2*(M+1))


def fbase(a,p,M,P,gamma):
    # Write (M+1)P without repeating both factors in the interval.
    v=(M+1)*(a-1)
    numerator=(v+3+sqrtnonneg((v+1)*(v+9)))/2
    return numerator-1-a-P.log()-p*a-gamma*a*(M-p)


def forward(a,p,M,mu,gamma):
    P=roof(a,M)
    if not P>0:return None
    z=P*(p-M)-mu*a/P
    F=fbase(a,p,M,P,gamma)
    if z.upper()<=0:return F
    val=omega_interval(-clip0(z))
    return None if val is None else F+val


def ret_value(a,p,M,mu,gamma,full):
    flo,hi=floors(a,M),roof(a,M)
    if not (flo>0 and hi>0):return None
    z=max(A(0),((M-p)*flo+mu*a/flo).upper(),((M-p)*hi+mu*a/hi).upper())
    if full:
        z=max(z,((p-M)*flo-mu*a/flo).upper(),((p-M)*hi-mu*a/hi).upper())
        # The forward effective gradient is concave in the endpoint.
        # For p>=M it is increasing; for p<M it is negative everywhere.
    v=omega_interval(-z)
    return None if v is None else fbase(a,p,M,hi,gamma)+v


def leading_cover(a,s,mu,gamma,M_bounds,L,limit=300):
    lo,hi=M_bounds
    if hi.upper()<lo.lower():return True,0
    p=s*a
    direct=a>=1 and mu>=0
    if direct:
        f0,f1=forward(a,p,lo,mu,gamma),forward(a,p,hi,mu,gamma)
        if f0 is None or f1 is None or not max(f0.upper(),f1.upper())<L:
            return False,0
    stack=[(Q(0),Q(1),0)]
    count=0
    while stack:
        l,r,d=stack.pop()
        count+=1
        mix=hull(l,r)
        M=lo+mix*(hi-lo)
        M=hull(max(M.lower(),lo.lower()),min(M.upper(),hi.upper()))
        v=ret_value(a,p,M,mu,gamma,not direct)
        if v is not None and v.upper()<L:continue
        if count>=limit or d>=16:return False,count
        j=(l+r)/2
        stack.extend([(l,j,d+1),(j,r,d+1)])
    return True,count

def verify_support(box,triple,budget=5000):
    l,p,t=[hull(*B) for B in box]
    if p.lower()>l.upper():return True
    q2=l*l-p*p
    if not q2>0:return False
    q=q2.sqrt()
    a=t*p;b=t*q;rate=1/t
    if not b<1:return False
    mu,gamma,L=(A(Q(x,10000)) for x in triple)
    assert mu>=0
    ok,_=leading_cover(a,rate,mu,gamma,mass_bounds(a,b,rate),L,budget)
    if not ok:return False
    return comp_cover(b,rate,mu,gamma,-L,budget)[0]


def verify_gate(lb,pb,tb):
    l0,l1=lb;p0,p1=pb;t0,t1=tb
    p=(p0+p1)/2
    s=trial(p,l1) if p<=Q('.91') else min(Q(3),Q('1.88')+24*(p-Q('.91')))
    E=comparisons(p0,p1,s,l1)
    if E is None:return False
    if E<=0:return True
    q0=root(max(0,l0*l0-p1*p1)).lo
    H=p0*p0/(1+s*p0)**2+q0*q0/(1+s*q0)**2
    if t1<=s:return (s-t1)**2*H>=E
    if t0>=s:
        def low(x):
            z=(t0-s)*x/(1+t0*x)
            return 2*sum(z**j/j for j in range(2,8))
        return low(p0)+low(q0)>=E
    return False


def split(box,i):
    x,y=box[i];mid=(x+y)/2
    return box[:i]+((x,mid),)+box[i+1:],box[:i]+((mid,y),)+box[i+1:]


TOP=Q('.956')
SECTORS=(('.75','.875','west'),('.875','.89','center-left'),
         ('.89','.905','center-right'),('.905','.956','east'))
DATA=Path(__file__).parent/'data'/'slice-dual-956'


def replay(node,box):
    tag=node[0]
    if tag==0:
        assert len(node)==1 and verify_gate(*box),box
        return 1,0
    if tag==1:
        assert len(node)==4 and all(type(x) is int for x in node[1:])
        assert verify_support(box,node[1:]),(box,node[1:])
        return 0,1
    assert tag==2 and len(node)==4 and node[1] in range(3),(node,box)
    axis=node[1]
    assert box[axis][0]<box[axis][1]
    left,right=split(box,axis)
    l=replay(node[2],left)
    r=replay(node[3],right)
    return tuple(x+y for x,y in zip(l,r))


def terminal_time(p,depth=0):
    t=(Q(4),Q(4))
    if verify_gate((TOP,TOP),p,t):return 1
    assert depth<16,p
    mid=sum(p)/2
    return terminal_time((p[0],mid),depth+1)+terminal_time((mid,p[1]),depth+1)


def outer():
    # The short-time parts of the earlier scalar comparison proof.
    q=other_norm(Q('.75'),TOP).hi
    assert q<Q('.60')
    assert model_A(Q('.75'),Q('.85')).hi<0 and model_B(Q('.75'),Q('.85')).hi<0
    assert model_A(q,Q('.7')).hi<0 and model_B(TOP,Q('.7')).hi<0
    assert (scalar_w(Q('1.4')*Q('.75'))-Q('1.4')*scalar_w(Q('.75'))).lo>Q('.06')
    assert model_B(q,Q(1)).hi<Q('.06')
    print('Terminal time gate boxes:',terminal_time((Q('.75'),TOP)),flush=True)


def inverse_omega_star(goal,iterations):
    lo,hi=Q(0),Q('.99')
    for _ in range(iterations):
        m=(lo+hi)/2
        if scalar_w(-m).hi<goal:
            lo=m
        else:
            hi=m
    return lo


def continuation():
    remainder=Q('.8475')
    previous.TOP,previous.RESIDUAL=TOP,remainder
    assert (scalar_w(-Q('.75'))*TOP**2/Q('.75')**2).hi<2*remainder
    assert TOP**2+scalar_w(-other_norm(Q('.75'),TOP).hi).hi<2*remainder
    print('Initial residual boxes:',previous.initial_remainder(Q('.75'),TOP),flush=True)

    half=remainder/2
    U=Q('1.2224')
    assert scalar_w(U).lo>half
    short,cut,comp=Q('.647'),Q('.663'),Q('1.045')
    short_speed=Q('.828')
    fast,limit=Q('.63'),Q('1.16')
    assert model_B(limit,short).hi<0 and model_B(U,fast).hi<0 and U*fast<1
    rest=root(U**2-limit**2).hi
    assert rest<short_speed
    assert model_A(rest,fast).hi<0 and model_B(rest,fast).hi<0
    assert U**2-cut**2<comp**2
    assert model_A(cut,short).hi<0 and model_B(cut,short).hi<0
    excess(short,cut,half/2,inverse_omega_star(half/2,22))
    for x in (short_speed,comp):
        assert short*x*x-scalar_w(-short*x).hi>half/2

    s,c=Q('.8125'),Q('.8644')
    assert s*U<1 and U**2<2*c**2 and s*c**2>scalar_w(-s*c).hi
    assert model_A(Q('.75'),s).hi<0 and model_B(Q('.75'),s).hi<0
    assert model_B(short_speed,s).hi<0 and c>short_speed
    high=(log(1+s*c)-s*c/(1+s*c)).lo
    pending=[(Q('.75'),U,0)]
    checked=0
    while pending:
        a,b,depth=pending.pop()
        q0=root(max(0,Q('.948')**2-b*b)).lo
        q1=root(U**2-a*a).hi
        inc=min(s*x*x-scalar_w(-s*x).hi for x in (min(q0,c),min(q1,c)))
        if q1>c:inc=min(inc,high)
        goal=up(half-inc)
        trial_b=inverse_omega_star(goal,18)
        covered=(goal>0 and scalar_w(-trial_b).hi<goal
                 and log(1+s*a).lo-(1-trial_b)*s*a/(1+s*a)>goal)
        if covered:
            checked+=1
        else:
            assert depth<16,(a,b,goal)
            mid=(a+b)/2
            pending.extend([(a,mid,depth+1),(mid,b,depth+1)])
    print('Low residual halving boxes:',checked,flush=True)


def verify_sector(a,b,sector):
    box=((TOP,TOP),(Q(a),Q(b)),(Q('.5'),Q(4)))
    result=json.loads((DATA/f'{sector}.json').read_text())
    assert tuple(tuple(map(Q,row)) for row in result['box'])==box
    print(sector, replay(result['tree'],box),flush=True)


if __name__=='__main__':
    import argparse

    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sector',choices=[s for _,_,s in SECTORS]+['limits'])
    selection=parser.parse_args().sector
    if selection in (None,'limits'):
        outer()
        continuation()
    for a,b,sector in SECTORS:
        if selection in (None,sector):
            verify_sector(a,b,sector)
    if selection is None:
        print('First comparison and persistence verified to 0.956.',flush=True)
