"""Exact derivative and isolation tests for the two-log threshold."""

from check_separable import Q, I, logI
from check_two_log_threshold import cover as sign_cover, sq, sqrt, outward, magnitude
from check_weighted_two_logs import HIGH, time

BOTTOM=Q('.96236950')
LEFT, RIGHT = Q('.392'), Q('.395')
PEAK_LEFT, PEAK_RIGHT = Q('.39362426'), Q('.39362432')


class Jet:
    """Value and first two derivatives along a single parameter."""

    def __init__(self,val,first=0,second=0):
        self.v=val if isinstance(val,I) else I(val)
        self.d=first if isinstance(first,I) else I(first)
        self.h=second if isinstance(second,I) else I(second)

    def __add__(self,other):
        f=other if isinstance(other,Jet) else Jet(other)
        return Jet(self.v+f.v,self.d+f.d,self.h+f.h)

    __radd__=__add__

    def __neg__(self):
        return Jet(-self.v,-self.d,-self.h)

    def __sub__(self,other):
        return self+-jet(other)

    def __rsub__(self,other):
        return jet(other)+-self

    def __mul__(self,other):
        f=jet(other)
        return Jet(outward(self.v*f.v),outward(self.d*f.v+self.v*f.d),
                   outward(self.h*f.v+2*self.d*f.d+self.v*f.h))

    __rmul__=__mul__

    def reciprocal(self):
        R=outward(1/self.v)
        R2=sq(R)
        return Jet(R,outward(-self.d*R2),outward(R2*(2*sq(self.d)*R-self.h)))

    def __truediv__(self,other):
        return self*jet(other).reciprocal()

    def __rtruediv__(self,other):
        return jet(other)*self.reciprocal()

    def square_root(self):
        R=sqrt(self.v)
        d=outward(self.d/(2*R))
        return Jet(R,d,outward((self.h-2*sq(d))/(2*R)))

    def log(self):
        d=outward(self.d/self.v)
        return Jet(logI(self.v),d,outward(self.h/self.v-sq(d)))


def jet(obj):
    return obj if isinstance(obj,Jet) else Jet(obj)


def solve_time(p,q,w):
    t=time(p.v,q.v,w.v)
    assert t is not None

    def equation(s):
        return w*s/(1+s*p)+(1-w)*s/(1+s*q)-1

    k=w.v/sq(1+t*p.v)+(1-w.v)/sq(1+t*q.v)
    d=outward(-equation(Jet(t)).d/k)
    h=outward(-equation(Jet(t,d)).h/k)
    return Jet(t,d,h)


def gap(a,v,derivative='angle'):
    a,v=Jet(a,int(derivative=='lambda')),Jet(v,int(derivative=='angle'))
    h=((1+v*v).square_root()).reciprocal()
    p,q=a*h,-v*a*h
    t=solve_time(p,q,1/(1+v*v))
    P,Q1=p*(1-t*(1-p)),q*(1-t*(1-q))
    T=solve_time(P,Q1,P*P/(P*P+Q1*Q1))

    def decrease(x,y,time):
        return sum((1+time*s).log()-(1-s)*time*s for s in (x,y))

    return decrease(P,Q1,T)-decrease(p,q,t)


def critical():
    band=I(BOTTOM,HIGH)
    for i in range(128):
        L=LEFT+(RIGHT-LEFT)*i/128
        R=LEFT+(RIGHT-LEFT)*(i+1)/128
        assert gap(band,I(L,R)).h.hi<-2
        assert gap(band,I(L,R),'lambda').d.lo>3
    assert gap(band,I(LEFT)).d.lo>0
    assert gap(band,I(RIGHT)).d.hi<0
    point=Q('.393624296556')
    lower=gap(I(Q('.9623695308')),I(point))
    upper=gap(I(Q('.9623695309')),I(point))
    # Strong concavity bounds the maximal improvement away from the chosen angle.
    assert lower.v.hi+magnitude(lower.d)**2/4<0
    assert upper.v.lo>Q('2.88e-10')
    fine_a=I(Q('.9623695308'),Q('.9623695309'))
    assert gap(fine_a,I(PEAK_LEFT)).d.lo>0
    assert gap(fine_a,I(PEAK_RIGHT)).d.hi<0
    print('Strict concavity and positive radial derivative verified in 128 boxes.')
    print('Unique critical zero in (0.9623695308, 0.9623695309), angle in (.39362426,.39362432).')
    print('The upper-endpoint witness has unscaled gap > 2.88e-10.')


def exterior():
    band=I(BOTTOM,HIGH)
    counts=[sign_cover(band,I(0,1),signs) for signs in ((1,1),(-1,-1),(-1,1))]
    counts.extend(sign_cover(band,v,(1,-1)) for v in (I(0,LEFT),I(RIGHT,1)))
    print('Equal-weight exterior boxes:',counts)


if __name__=='__main__':
    critical()
    exterior()
