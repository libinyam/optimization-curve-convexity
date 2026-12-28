"""Exact scalar profile evaluations and a witness on a three-form slice."""

from check_separable import Q, log


class Profile:
    """Reciprocal curvature with slopes -1,+1,-1 on its first segment."""

    def __init__(self, first, left, right):
        assert first>0 and left>=0 and right>=0 and left+right<=first
        self.first=first
        self.pieces=[]
        x,g,p,f=Q(0),Q(0),Q(1),Q(0)
        for d,sign in ((left,-1),(first-left-right,1),(right,-1)):
            if not d:
                continue
            self.pieces.append((x,x+d,g,p,f,sign))
            f,g,p=self.advance(f,g,p,d,sign)
            x+=d
        self.mass,self.end,self.value=g,p,f

    @staticmethod
    def advance(f,g,p,d,sign):
        z=sign*d/p
        return f+g*d+z-log(1+z),g+d/(p*(p+sign*d)),p+sign*d

    @staticmethod
    def inverse_piece(g,p,target,sign):
        d=target-g
        return d*p*p/(1-sign*p*d)

    def inverse(self,g):
        """Exact displacement from zero at a given derivative of the remainder."""
        assert -1<g<self.mass+1/self.end
        if g<=0:
            return g/(1+g)
        for u,v,start,p,_,sign in self.pieces:
            d=v-u
            if g<=start+d/(p*(p+sign*d)):
                return u+self.inverse_piece(start,p,g,sign)
        return self.first+self.inverse_piece(self.mass,self.end,g,1)

    def at(self,u):
        if u<=0:
            return self.advance(0,0,Q(1),u,-1)
        for lo,hi,g,p,f,sign in self.pieces:
            if u<=hi:
                return self.advance(f,g,p,u-lo,sign)
        return self.advance(self.value,self.mass,self.end,u-self.first,1)


def second_trial(profiles):
    a=[p.first for p in profiles]
    S=sum(x*x for x in a)
    rate=sum(x*p.mass for x,p in zip(a,profiles))/S
    h=[x/p.end**2 for x,p in zip(a,profiles)]
    bounds=[((rate*x-p.mass-1/p.end)/w,(rate*x+1)/w)
            for x,p,w in zip(a,profiles,h)]
    lo,hi=max(a for a,_ in bounds),min(b for _,b in bounds)
    assert lo<0<hi

    def position(mu):
        return [p.inverse(rate*x-mu*w)-x for x,p,w in zip(a,profiles,h)]

    for _ in range(60):
        mu=(lo+hi)/2
        b=position(mu)
        if sum(w*d for w,d in zip(h,b))>0:
            lo=mu
        else:
            hi=mu
    b=position((lo+hi)/2)
    # Enforce the mixed Hessian equation exactly even with a rational trial.
    j=max(range(len(h)),key=h.__getitem__)
    b[j]=-sum(w*d for k,(w,d) in enumerate(zip(h,b)) if k!=j)/h[j]
    assert not sum(w*d for w,d in zip(h,b))
    return a,b,rate,S


def check_inverse():
    p=Profile(Q(1),Q(1,4),Q(1,4))
    assert p.end==1 and p.mass==Q(16,15)
    for x in map(Q,("-1","0",".1",".25",".4",".75",".9","1","1.5")):
        _,g,_=p.at(x)
        assert p.inverse(g)==x
    print("Rational inverse checked on both tails and all three profile pieces.")


def check_three_logs():
    a0,a1,a2=map(Q,("1.3649909443816",".5372934451057",".0001"))
    profiles=(Profile(a0,0,0),Profile(a1,a1,0),Profile(a2,0,0))
    a,b,s,S=second_trial(profiles)
    signs=(1,-1,1)
    # The smooth logarithms agree with their respective profiles from
    # zero through a_i and a_i+b_i in this fixture.
    assert all(1+sign*(x+d)>0 for sign,x,d in zip(signs,a,b))
    assert a[0]+b[0]>a[0] and 0<a[1]+b[1]<a[1] and 0<a[2]+b[2]<a[2]
    assert any(a[i]*b[j]!=a[j]*b[i] for i in range(3) for j in range(i))
    assert sum((p.mass-s*x)*d for p,x,d in zip(profiles,a,b))<0
    gap=2*sum(p.value for p in profiles)-sum(
        p.at(x+d)[0] for x,d,p in zip(a,b,profiles))+s*(sum(x*d for x,d in zip(a,b))-S)
    assert Q("0.96236955")**2<s*s*S<Q("0.96236956")**2
    assert gap.lo>Q("0.000000079")
    print("Closed three-log slice: decrement in (0.96236955, 0.96236956), gap > 7.9e-8.")


if __name__=="__main__":
    check_inverse()
    check_three_logs()
