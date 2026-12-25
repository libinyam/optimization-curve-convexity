"""Integer checks for a multi-point exact-search proof. Run with assertions."""
from fractions import Fraction as Q
from math import ceil, isqrt, sqrt, log
from itertools import product
from check_exact_checkpoint import S, trial, exp_low

N=5000
# Restart slopes in thousandths at .60, .58, ..., .32.
RESTART=(900,690,540,430,340,260,210,160,120,95,74,53,33,15,0)

def verify(i,j,k,r,l,s):
    # a=i/N, z=j/S, A=k/S, A'=l/S, B'=s/S, p=B'-A'z.
    p=s*S-l*j
    h=N*p+r*i*S*S
    assert h>=0 and h-i*p>=N*k*j
    assert h*h>=(2*k*i*S)**2+(N*k*j-i*p)**2

def norm_up(a,x):
    t=a*a+x*x
    return Q(1+isqrt(t.numerator*S*S//t.denominator),S)

def above(a,x,value):
    v=norm_up(a,x)
    assert v<1 and (1-v)*exp_low(v+value)>1

def pivot(a,A,B,q):
    # Find a proposed x, then bound the affine and residual constraints at x.
    lo,hi=0.,.72
    for _ in range(45):
        x=(lo+hi)/2
        v=sqrt(float(a)**2+x*x)
        if float(A)*x-float(B)>2*float(q)+v+log(1-v):
            hi=x
        else:
            lo=x
    x=Q(round(S*lo),S)
    C=Q(((A*x-B)*S)//1-10,S)
    assert x>=0 and C<=A*x-B
    above(a,x,2*q-C)
    return x,C

def run(q0,q1,start):
    qs=[Q(q0,1000),Q(q1,1000)]
    B=[Q(0),Q(0)]
    Z=0
    A=start*S//100
    accumulated=0
    for i in range(4*N//5,32*N//100-1,-1):
        if i<=3*N//5 and i%(N//50)==0:
            assert Q(i,N)**2+Q(Z,S)**2<1
            if i==3*N//5:
                above(Q(3,5),Q(Z,S),Q(519,1000))
            m=RESTART[(3*N//5-i)//(N//50)]*S//1000
            assert 0<=m<=A
            for j,q in enumerate(qs):
                B[j]+=Q(accumulated,N*S)
                x,C=pivot(Q(i,N),Q(A,S),B[j],q)
                B[j]=Q(m,S)*x-C
            A=m
            accumulated=0
            if i==32*N//100:
                assert A==0
                for q,b in zip(qs,B):
                    assert exp_low(Q(32,100)-q-b)>Q(132,100)
                print(q0,q1,start,"Final lower bounds on D:",-B[0],-B[1])
                return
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
        s=1+ceil(max(S*trial(ii/N,j/S,k/S,1)+l*j/S for ii,j,k in corners))
        if i>3*N//5:
            s=max(0,s)
        for ii,j,k in corners:
            verify(ii,j,k,1,l,s)
        Z,A,accumulated=Z+y,K,accumulated+s
    raise AssertionError("Final restart missing")

def main():
    assert exp_low(Q(79,100)-Q(207,1000))>Q(179,100)
    assert exp_low(Q(3,5)-Q(129,1000))>Q(8,5)
    for interval in [(207,317,90),(317,340,115),(340,390,140)]:
        run(*interval)
    print("All multi-point comparisons passed.")

if __name__=='__main__':
    main()
