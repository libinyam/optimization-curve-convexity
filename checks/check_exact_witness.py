"""Exact checks for the nonseparable two-dimensional upper witness."""
from fractions import Fraction as Q
from math import comb
import sympy as s

def bernstein_checks():
    t,p=s.symbols("t p")

    def check(poly):
        # Map t >= 0 to u=t/(1+t) in [0,1], clearing (1-u)^n.
        # The degree-n Bernstein coefficients in u are the monomial
        # coefficients in t divided by n choose i.
        P=s.Poly(poly,t,p,domain=s.QQ)
        n,m=P.degree_list()
        table=[[P.nth(i,j)/comb(n,i) for j in range(m+1)] for i in range(n+1)]
        rows=[[sum(row[j]*s.Rational(comb(k,j),comb(m,j)) for j in range(k+1))
               for k in range(m+1)] for row in table]

        def halves(row):
            left,right=[],[]
            while row:
                left.append(row[0])
                right.append(row[-1])
                row=[(a+b)/2 for a,b in zip(row,row[1:])]
            return left,right[::-1]

        def boxes(rows,depth):
            if all(c>=0 for row in rows for c in row):
                return 1
            assert depth<6
            count=0
            for block in zip(*(halves(col) for col in zip(*rows))):
                for child in zip(*(halves(row) for row in zip(*block))):
                    count+=boxes(child,depth+1)
            return count
        return boxes(rows,0)

    for num,den in [(77,100),(1,1+3*t*t)]:
        F=(den*(1+3*p**2/2)-num*(1+p**3))*(1+2*t*t+256*t**3)
        F-=den*((3*t+18*t*t)*p+6*t*t*p*p)
        a,b,c,d=s.Poly(F,p).all_coeffs()
        counts=[check(F.subs(p,(1+9*p)/10)),check(b+a/10),
                check(4*(b+a/10)*d-c*c)]
        print("Bernstein leaf counts",num,den,counts)

def log_lower(q):
    # Odd atanh expansion with an absolute geometric tail bound.
    z=(q-1)/(q+1)
    assert abs(z)<1
    return 2*sum(z**(2*j+1)/(2*j+1) for j in range(50))-2*abs(z)**101/(101*(1-z*z))

class Box:
    """Closed interval with exact rational endpoints."""
    def __init__(self,x,y=None):
        self.lo=Q(x)
        self.hi=Q(y) if y is not None else self.lo
        assert self.lo<=self.hi

    def __add__(self,b):
        b=asbox(b)
        return Box(self.lo+b.lo,self.hi+b.hi)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,b):
        b=asbox(b)
        vals=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return Box(min(vals),max(vals))

    __rmul__=__mul__

    def __truediv__(self,b):
        b=asbox(b)
        assert b.lo>0
        return self*Box(1/b.hi,1/b.lo)

    def __rtruediv__(self,b):
        return asbox(b)/self

    def __pow__(self,n):
        assert self.lo>=0 and isinstance(n,int) and n>=0
        return Box(self.lo**n,self.hi**n)

def asbox(x):
    return x if isinstance(x,Box) else Box(x)

def witness():
    k,a=Q(1,1000),Q(11,5)
    c,d=Q("0.103863868"),Q("1.351445386")

    def data(x,y):
        t=k*x*y
        U=256*k**3*(x/a)**6
        V=256*k**3*(y*a)**6
        poly=t+t*t+(U+V)/30+c*x+d*y
        X,Y=c+(t+2*t*t-1+U/5)/x,d+(t+2*t*t-1+V/5)/y
        H,J,K=(1+2*t*t+U)/x**2,k*(1+4*t),(1+2*t*t+V)/y**2
        return poly,X,Y,H,J,K

    def direction(x,y):
        _,X,Y,H,J,K=data(x,y)
        det=H*K-J*J
        return (J*Y-K*X)/det,(J*X-H*Y)/det

    one=Q(1)
    P0,X,Y,*_=data(one,one)
    u,v=direction(one,one)
    lam2=-X*u-Y*v
    assert Q("0.9623498")**2<lam2<Q("0.96235")**2

    def derivative(t):
        x,y=one+t*u,one+t*v
        assert min(x,y)>0
        _,X,Y,*_=data(x,y)
        return u*X+v*Y

    step=Box("1.52124989","1.52124992")
    assert derivative(step.lo)<0<derivative(step.hi)
    x,y=one+step*u,one+step*v
    assert min(x.lo,y.lo)>0
    P1=data(x,y)[0]
    r,slope=direction(x,y)
    X=x+Q("2.840976")*r
    Y=y+Q("2.840976")*slope
    assert min(X.lo,Y.lo)>0
    P2=data(X,Y)[0]
    # 2f(x1)-f(x0)-f(candidate) is a lower bound for delta1-delta0.
    ratio=X*Y/(x*y)**2
    rounded=Q((ratio.lo*10**12)//1,10**12)
    margin=(2*P1-P0-P2).lo+log_lower(rounded)
    print("Lower bound on violation (display rounded)",float(margin))
    assert margin>Q(1,2_000_000)

if __name__=="__main__":
    bernstein_checks()
    witness()
