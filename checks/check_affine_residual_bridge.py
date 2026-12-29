"""Exact residual bridge from a larger initial decrement to the .956 tail."""
from check_separable import A, B, Q, log, root, up, w
from check_slice_immediate import other_norm

R,U=Q('.872'),Q('1.2445')
H=R/2
# Each row selects a long trial, short-speed cutoff, high-companion cutoff,
# positive contributor floor, largest speed for the short trial, and two
# short trials with their positive-contributor floor.
ROWS=(
    ('.956','1.10025','.85588','.7519','.779','.7759','1','.726','.7144','.5'),
    ('1.10025','1.17237','.82797','.8','.83','.7646','1','.632','.6509','.589'),
    ('1.17237','1.2445','.80254','.8466','.881','.7535','1.08','.6','.624','.596'),
)


def scalar_decrease(s,x):
    assert s*x<1
    return s*x*x-w(-s*x).hi


def first_trial(p0,p1,q0,q1):
    t=1/(1+max(p1,q1))
    return (min(scalar_decrease(t,p0),scalar_decrease(t,p1))
           +min(scalar_decrease(t,q0),scalar_decrease(t,q1)))


def excess(s,p,goal):
    if goal<=0:return True
    lo,hi=Q(0),Q('.99')
    for _ in range(18):
        m=(lo+hi)/2
        if w(-m).hi<goal:lo=m
        else:hi=m
    assert w(-lo).hi<goal
    return log(1+s*p).lo-(1-lo)*s*p/(1+s*p)>goal


def cover(L,U,lower,upper,s,short_floor=None,c=None,depth=0):
    q0=root(max(0,L*L-upper*upper)).lo
    q1=root(max(0,U*U-lower*lower)).hi
    if short_floor is not None:q0=max(q0,short_floor)
    if q0>q1 or first_trial(lower,upper,q0,q1)>H:return 1
    if c is None:
        inc=min(scalar_decrease(s,q0),scalar_decrease(s,q1))
    else:
        inc=min(scalar_decrease(s,min(q0,c)),scalar_decrease(s,min(q1,c)))
        if q1>c:
            inc=min(inc,(log(1+s*c)-s*c/(1+s*c)).lo)
    if excess(s,lower,up(H-inc)):return 1
    assert depth<18,(float(lower),float(upper),float(s),float(H-inc))
    mid=(lower+upper)/2
    return (cover(L,U,lower,mid,s,short_floor,c,depth+1)
            +cover(L,U,mid,upper,s,short_floor,c,depth+1))


def check():
    assert w(U).lo>H
    last=Q('.956')
    for row in ROWS:
        lower,upper,s,d,c,cut,P,t,j,v=map(Q,row)
        assert lower==last<upper
        last=upper
        assert s*upper<1 and Q(1,2)-2*s+s*s<0
        assert c>=d and upper**2<2*c*c and scalar_decrease(s,c)>0
        assert A(cut,s).hi<0 and B(d,s).hi<0
        long=cover(lower,upper,cut,upper,s,c=c)
        assert s<=2*t and t*upper<1 and Q(1,2)-2*t+t*t<0
        assert A(j,t).hi<0 and B(j,t).hi<0 and B(P,t).hi<0
        short=cover(lower,upper,j,min(P,upper),t,short_floor=d)
        if P<upper:
            q=root(upper**2-P**2).hi
            assert s<=2*v and v*upper<1 and Q(1,2)-2*v+v*v<0
            assert q<d and B(upper,v).hi<0 and A(q,v).hi<0 and B(q,v).hi<0
        print(f'Lambda band [{lower}, {upper}]: {long} long and {short} short boxes.',flush=True)
    assert last==U
    print('Residual .872 bridge checked for .956 < lambda <= 1.2445.')


def choose_remainder_trial(p,q):
    lo=Q(1)
    hi=min(Q(5),Q('.999')/q) if q else Q(5)
    for _ in range(32):
        s=(lo+hi)/2
        d=p*p*(s/(1+s*p)-1)+q*q*(s/(1-s*q)-1)
        if d<0:lo=s
        else:hi=s
    return Q(round(10**7*(lo+hi)/2),10**7)


def check_remainder(top,R):
    q=other_norm(Q('.75'),top).hi
    assert (w(-Q('.75'))*top**2/Q('.75')**2).hi<2*R
    assert (top**2+w(-q)).hi<2*R
    # The two cases leading to those bounds still halve the initial residual.
    assert A(Q('.75'),Q('.85')).hi<0 and B(Q('.75'),Q('.85')).hi<0
    assert A(q,Q('.7')).hi<0 and B(top,Q('.7')).hi<0
    pending=[(Q('.75'),top,0)]
    checked=0
    while pending:
        a,b,depth=pending.pop()
        p=(a+b)/2
        s=choose_remainder_trial(p,other_norm(p,top).hi)
        if (1<=s<=5 and s*other_norm(a,top).hi<1 and
            (1+s*a)**2>=s**3*(1-a)**2 and all(
                (A(x,s,1)+B(other_norm(x,top).hi,s,1)).hi<R for x in (a,b))):
            checked+=1
        else:
            assert depth<18,(float(a),float(b),float(s))
            pending.extend([(a,p,depth+1),(p,b,depth+1)])
    print(f'Remainder from {top} bounded by {R} in {checked} boxes.')


if __name__=='__main__':
    for top,remainder in (('.958','.872'),('.960','.897'),('.962','.924'),('.975','1.15')):
        check_remainder(Q(top),Q(remainder))
    check()
    assert Q('1.15')-w(Q('.956')).lo<R
    print('A .975 start enters the proven tail after at most two steps.')
