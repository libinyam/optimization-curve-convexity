"""Certificate for exact line search, run python3 with assertions enabled."""
from math import isqrt, sqrt, ceil, factorial
from fractions import Fraction as Q
from itertools import product
N, S = 5000, 10**10

def trial(a,z,A,r):
    # Trial upper bound for (2 A a b - A c z - r a)/(1+u a).
    return max((A*z-r*a)/(1-a),
               (sqrt((A*z+r*a*a)**2+4*A*A*a*a*(1-a*a))-a*(r+A*z))/(1-a*a))

def verify(i,j,k,r,l,s):
    # a=i/N, z=j/S, A=k/S, A'=l/S, B'=s/S, p=B'-A'z.
    p = s*S-l*j
    m = N*p+r*i*S*S
    assert m >= 0 and m-i*p >= N*k*j
    assert m*m >= (2*k*i*S)**2 + (N*k*j-i*p)**2

def certificate(start):
    Z = B = 0
    A = start*S//10
    for i in range(79*N//100,N//2,-1):
        a,z=i/N,Z/S
        y=ceil(trial(a,z,1,0)*S/N)+1
        while True:
            other=ceil(trial((i-1)/N,(Z+y)/S,1,0)*S/N)+1
            if other<=y:
                break
            y=other
        assert y>=0
        for ii,j in [(i,Z),(i-1,Z+y)]:
            verify(ii,j,S,0,0,N*y)
        l=round((trial(a,0,A/S,1)-trial(a,z,A/S,1))/z*S/N)*N if Z else 0
        K=A+l//N
        assert min(A,K)>0
        corners=list(product([i,i-1],[0,Z+y],[A,K]))
        s=max(0,1+ceil(max(S*trial(ii/N,j/S,k/S,1)+l*j/S for ii,j,k in corners)))
        for ii,j,k in corners:
            verify(ii,j,k,1,l,s)
        Z,A,B=Z+y,K,B+s
    return Q(Z,S),Q(A,S),Q(B,N*S)

def exp_low(t):
    assert t>=0
    return sum(t**i/factorial(i) for i in range(19))

def upper_norm(z):
    t=Q(1,4)+z*z
    return Q(1+isqrt(t.numerator*S*S//t.denominator),S)

def check(z,r):
    v=upper_norm(z)
    assert v<1 and (1-v)*exp_low(v+r)>1

def main():
    # omega(.65)-omega(.5)>.054, omega(.5)>.0945, omega(.79)>.207
    assert exp_low(Q(15,100)-Q(54,1000))>Q(11,10)
    assert exp_low(Q(1,2)-Q(945,10000))>Q(3,2)
    assert exp_low(Q(79,100)-Q(207,1000))>Q(179,100)
    lines=[(0,Q(54,1000))]
    for start in [7,10,14]:
        Z,A,B=certificate(start)
        print('Z, A, B:',Z,A,B)
        lines.append((A,-B))
    points=[0,Z]
    for i,(a,b) in enumerate(lines):
        for c,d in lines[:i]:
            x=(d-b)/(a-c)
            if 0<x<Z:
                points.append(x)
    for z in points:
        check(z,max(a*z+b for a,b in lines)+Q(189,1000))
    check(Z,Q(945,10000)+2*Q(207,1000))
    print("All rational comparisons passed.")
if __name__=='__main__':
    main()
