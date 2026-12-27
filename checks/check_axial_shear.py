"""Symbolic weights and constant in the axial shear inequality."""

from sympy import Rational, Symbol, integrate, oo, simplify


def main():
    t, l, r, d, gap = (
        Symbol(name, positive=True) for name in ("t","l","r","d","gap")
    )
    weights = (
        integrate(l+gap-t, (t,l-d,l)),
        integrate(l+d+gap-t, (t,l,l+d)),
        integrate(t-(r-d-gap), (t,r-d,r)),
        integrate(t-(r-gap), (t,r,r+d)),
    )
    assert all(simplify(w-d*d/2-d*gap)==0 for w in weights)

    cutoff = Symbol("cutoff", positive=True)
    inside = integrate(1-d*d/(2*cutoff**2), (d,0,cutoff))
    tail = integrate(cutoff**2/(2*d*d), (d,cutoff,oo))
    assert simplify(inside+tail-4*cutoff/3)==0
    assert 8**3*Rational(3,8) == 192
    assert 2**3*192 == 1536
    assert 27*Rational(77,100)**2 > 16
    print("Four cost weights, the shear constant and the trace margin agree.")


if __name__ == "__main__":
    main()
