"""Exact checks illustrating the obstruction to freely weighting profiles."""

from check_slice_profiles import Profile, Q, second_trial


def abstract_obstruction():
    import sympy as sp

    z=sp.Matrix([[1,1,1,1,1],[0,1,0,1,0],[0,0,2,-1,0],[0,0,0,0,1]])
    assert z.rank()==4
    relation=sp.Matrix([1,2,-1,-2,0])
    assert z*relation==sp.zeros(4,1)
    for t in (Q(-1,2),Q(1,2)):
        weights=[1+t*x for x in relation]
        assert min(weights)==0 and Q(1,2) in weights
    print("A four-dimensional conic compression can require a coefficient below one.")


def early_weighted_failure():
    first,second=map(Q,("1.36499651672",".53729379908"))
    profiles=(Profile(first,0,0),Profile(second,second,0))
    a,b,s,S=second_trial(profiles)
    assert a[0]+b[0]>a[0] and 0<a[1]+b[1]<a[1]
    assert a[0]*b[1]!=a[1]*b[0]
    L=Q(".9")
    assert max(s*x for x in a)<L
    coefficient=L**2/(s*s*S)
    assert 0<coefficient<1
    gap=2*sum(p.value for p in profiles)-sum(
        p.at(x+d)[0] for x,d,p in zip(a,b,profiles))+s*(sum(x*d for x,d in zip(a,b))-S)
    assert (gap*coefficient).lo>Q(".000001")
    assert sum((p.mass-s*x)*d for p,x,d in zip(profiles,a,b))<0
    print("Free-weight relaxation fails at decrement 0.9 although each speed is below 0.9.")


if __name__=="__main__":
    abstract_obstruction()
    early_weighted_failure()
