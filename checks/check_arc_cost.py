"""Symbolic identities for the sharp ray envelopes and reachability estimates."""

from sympy import Symbol, diff, log, simplify


def main():
    a,s,theta,u,b = (Symbol(name, positive=True) for name in ("a","s","theta","u","b"))
    control = (1-2*theta-s)/(1+(2*theta-1)*s)
    density = 1/(1+s*control)-1/(1+s)
    assert simplify(density-theta*2*s/(1-s*s)) == 0
    assert simplify(control/(1+s*control)-1/(1+s)+density/s) == 0
    assert simplify(diff(log((1+s)/(1-s))-2*s,s)-2*s*s/(1-s*s)) == 0

    upper = (a-s)/(1+a)+s*(1+s)/((1+a)*(1-s))
    lower = (a-s)/(1-a)+s*(1-s)/((1-a)*(1+s))
    assert simplify(upper-(a+2*s*s/(1-s))/(1+a)) == 0
    assert simplify(lower-(a-2*s*s/(1+s))/(1-a)) == 0
    assert simplify(diff(upper,s)-2*s*(2-s)/((1+a)*(1-s)**2)) == 0
    assert simplify(diff(lower,s)+2*s*(2+s)/((1-a)*(1+s)**2)) == 0
    for endpoint in (upper.subs(s,0),lower.subs(s,a)):
        assert simplify(endpoint-a/(1+a)) == 0
    for endpoint in (upper.subs(s,a),lower.subs(s,0)):
        assert simplify(endpoint-a/(1-a)) == 0

    assert simplify(2-(1+s)*(1+u)/(1+s*u)-(1-s)*(1-u)/(1+s*u)) == 0
    tau = s/(1+s)
    force = (1-u*tau)/(1+s*u)-diff(tau,s)
    assert simplify(force-(s+tau)*(1-u)/((1+s)*(1+s*u))) == 0
    stretch = (1+a)/(1-b*b)
    assert simplify(stretch.subs(b,a)-1/(1-a)) == 0
    print("Arc-cost moments, both affine lengths and transport identities agree.")


if __name__ == "__main__":
    main()
