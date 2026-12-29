"""Symbolic checks of the dominant-forward mass reduction."""

import sympy as sp


def check():
    a,B,D,M,P=sp.symbols('a B D M P',positive=True)
    def equal(lhs,rhs):
        assert sp.cancel(lhs-rhs)==0

    # The upper endpoint attains the maximum curvature mass at that endpoint.
    edge=P.subs(P,2*B+D)
    mass=2/B-1-1/edge
    equal(((M+1)*P*(P-D)-3*P-D).subs({P:edge,M:mass}),0)
    term=sp.Poly((M+1)*P*(P-D)-3*P-D,P)
    equal(sp.discriminant(term),((M+1)*D+1)*((M+1)*D+9))

    R=1+a
    tent=1+1/P-4/(R+P)
    equal(((M-1)*P*(R+P)+3*P-R).subs(M,tent),0)
    e=sp.symbols('e',nonnegative=True)
    A=M-1
    C=A*R+3
    equal((C*C+4*A*R).subs(M,(e+a)/R),e*e+8*e)

    # Moment and normalized derivative identities along P=2B+D.
    mean=1-2*B**2/(B+edge)
    relation=sp.diff(mean,B)/sp.diff(mass,B)
    equal(relation,B**3*edge**2*(2*edge-B)/((edge+B)**3*(edge-B)))
    first=(mass+1)*edge-1-a-sp.log(edge)
    equal(sp.diff(first.subs(a,D+1),B)/sp.diff(mass,B),D+1-mean)
    p,u,v,mu=sp.symbols('p u v mu')
    H=sp.Function('H')(M)
    z=H*(p-M)-mu*a/H
    Dx=sp.diff(z,M,2).subs({sp.diff(H,M,2):v,sp.diff(H,M):u,H:P})
    equal(Dx,v*(p-M+mu*a/P**2)-2*u-2*mu*a*u**2/P**3)
    ell=sp.symbols('ell',positive=True)
    end=1-a+2*ell
    X=2*ell/(B*(B+ell))
    tent_charge= a-2*(1+a-end)/(1+a+end)
    cost_without_log=tent_charge+(a-1)*(X-2*ell/(1+ell))
    cost_without_log+=4*ell*(1/(B+ell)-1/(1+ell))
    equal(cost_without_log,-a+(a-1+2*B)*X)
    s,y,g,k=sp.symbols('s y gamma k')
    first_mass=a*(M-s*a)
    mixed=a*(y-a)/P**2
    equal(first_mass.subs({a:k*a,M:k*M},simultaneous=True),k*k*first_mass)
    equal(mixed.subs({a:k*a,y:k*y},simultaneous=True),k*k*mixed)
    for sign in (-1,1):
        v=sp.symbols('v')
        length=P*P*v/(1-sign*P*v)
        equal(length/(P*(P+sign*length)),v)
    print('Both endpoint equations, moment derivatives and forward dual derivatives verified.')
    print('The first-cost identity, mass and mixed scaling, and scalar phase inverses verified.')


if __name__=='__main__':
    check()
