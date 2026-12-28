"""Symbolic checks for the mass, moment and scalar Fenchel elimination formulas."""

import sympy as sp

from check_separable import Q
from check_slice_profiles import Profile


def check():
    B,l,a,P,D,R,alpha,gamma,d,y=sp.symbols('B l a P D R alpha gamma d y',positive=True)
    C=B+l
    m=1-B
    u=sp.symbols('u',positive=True)
    def equal(left,right):
        assert sp.cancel(left-right)==0

    mass=1/P-1+2*l/(B*C)
    mass_from_pieces=(1/B-1)+(1/B-1/C)+(1/P-1/C)
    equal(mass,mass_from_pieces)
    equal(mass.subs({B:1,l:(a+P-1)/2})-a/(1+a), (1+a-P)**2/((1+a)*P*(1+a+P)))
    J=sp.integrate(u**-3,(u,B,C))
    mean=1-2*B**2/(2*B+l)
    equal(sp.integrate((u+2*m-1)*u**-3,(u,B,C)),J*mean)
    equal(sp.integrate((D-u)*u**-3,(u,B,D))/J,C**2*(D-B)**2/(D*l*(2*B+l)))

    # The rational surcharge integrates the first moment at prescribed mass.
    surcharge=(a-1)*(mass-mass.subs(B,1))+4*l*(1/C-1/(1+l))
    equal(-sp.diff(surcharge,B),4*J*(a-mean))
    equal(-sp.diff(mass,B),4*J)
    equal(-sp.diff(mean,B),4*B*C/(2*B+l)**2)
    mean_mass=2*B**3*C**3/(l*(2*B+l)**3)
    equal(sp.diff(mean,B)/sp.diff(mass,B),mean_mass)
    cap=mean_mass.subs(B,1)
    assert cap.subs(l,sp.Rational(1,2))==sp.Rational(108,125)
    equal(sp.diff(cap,l)/cap,-(l*l+2)/(l*(1+l)*(2+l)))

    # Unclipped three interior inverses and the right exterior.
    middle=B/(2-(1+alpha)*B)
    final=1/(alpha-mass+1/P)
    exterior=1/(mass+1/P-alpha)
    equal(2/B-1-1/middle,alpha)
    equal(mass-1/P+1/final,alpha)
    equal(mass+1/P-1/exterior,alpha)
    equal(sp.diff(a+P-final,B)/sp.diff(mass,B),-final**2)
    equal(sp.diff(a-P+exterior,B)/sp.diff(mass,B),-exterior**2)

    theta=(2-gamma)*a
    upper=theta-2*mean
    in_middle=upper-C**2*(D-B)**2/(D*l*(2*B+l))
    on_right=theta-y-mean
    candidates=(upper,in_middle.subs(D,middle),in_middle.subs(D,2*B+y-1),
                on_right.subs(y,a+P-final),on_right.subs(y,a-P+exterior),on_right)
    degrees=[sp.degree(sp.fraction(sp.cancel(expr))[0],B) for expr in candidates]
    assert degrees==[2,5,4,4,4,2]

    # One exact one-sided bound for the common endpoint-defect weight.
    h=sp.symbols('h',positive=True)
    end_moment=sp.integrate(u*((1-h+u)**-2-(1-u)**-2),(u,0,h/2))
    assert sp.simplify(sp.diff(end_moment+sp.log(1-h)+h/(1-h/2),h))==0
    assert sp.limit(end_moment,h,0,dir='+')==0
    print('Exact endpoint mass and weighted-moment identities verified.')
    print('First-mass surcharge identity and curvature verified.')
    print('Unclipped and clipped scalar Fenchel derivative degrees:',degrees)


def check_concentration():
    rate,mixed,A=Q(13,20),Q(3,25),Q(11,20)
    k=max(0,rate-mixed/(1+A)**2)
    r=k/(1-A*k)
    assert k<=1/(1+A) and A*(rate-mixed/(1-A)**2)>-1

    def dual(profile,y,first):
        a=profile.first
        return (2*profile.value-profile.at(y)[0]+rate*a*(y-2*a)
                -first*a*(profile.mass-rate*a)-mixed*a*(y-a)/profile.end**2)

    def maximum(profile,first):
        a=profile.first
        y=profile.inverse(a*(rate-mixed/profile.end**2))
        assert y<=r*a<=a
        return dual(profile,y,first)

    a,b=Q(33,100),Q(11,25)
    assert a*a+b*b==A*A
    for first in (Q(-2,5),Q(1,10)):
        if first>0:
            assert first<=(1-A)/3 and first**2/2<=mixed*(1-r)
        values=[maximum(Profile(a,Q('.08'),Q('.12')),first),
                maximum(Profile(b,Q('.07'),Q('.11')),first)]
        assert sum(values).hi<maximum(Profile(A,A,0),first).lo
    a,y=Q(6,5),Q(31,10)
    first=Q(1,10)
    assert y>max(a,(2-first)*a)
    assert dual(Profile(a,Q('.1'),Q('.2')),y,first).hi<dual(Profile(a,0,0),y,first).lo
    print('Strict returning-group and long-forward comparisons verified on rational fixtures.')


if __name__=='__main__':
    check()
    check_concentration()
