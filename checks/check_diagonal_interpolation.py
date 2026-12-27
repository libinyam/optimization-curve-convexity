"""Rational interpolation bounds for the diagonal of two Newton rays."""

from fractions import Fraction as Q
from functools import lru_cache
from check_coupled_rays import ceil_frac
from check_reachable_rays import sqrt_upper


def loss_lower(h, r):
    """Lower bound on the exact loss with relative curvature defect h."""
    return (h**3/12+h**4/8+11*h**5/80
            + r*h*h/((1-h)*(2-h))+h*r*r/(1+r))


def round_up(x, scale):
    return Q(ceil_frac(scale*x),scale)


def relative_defect_cap(eps, r):
    """An outward inverse of the positive, increasing rational lower model."""
    scale = 1024
    lo,hi = 0,scale-1
    assert loss_lower(Q(hi,scale),r) >= eps
    while hi-lo > 1:
        m = (lo+hi)//2
        if loss_lower(Q(m,scale),r) >= eps:
            hi = m
        else:
            lo = m
    return Q(hi,scale)


# Nodes in normalized forward reciprocal-curvature mass, with extra
# resolution near the right endpoint where the loss is least coercive.
NODES = tuple(1-(1-Q(j,16))**2 for j in range(17))


@lru_cache(maxsize=2048)
def stratified_pieces(R0, R1, eps):
    """Upper weighted pieces of the squared transport numerator."""
    assert 0 < R0 <= R1 and 0 < eps <= Q(".004")
    upper = tuple(relative_defect_cap(eps,R0*(1-u)) for u in NODES[1:])
    eta = upper[-1]
    twice_sigma = 2*sqrt_upper(eps*eta)/(1-eta)
    assert twice_sigma < 1
    tail = Q(0)
    pieces = []
    for l,h,d in reversed(list(zip(NODES,NODES[1:],upper))):
        tail += round_up((h-l)/(1-d)**2,10**10)
        # The reciprocal-curvature average is increasing in the node.
        # On the last interval the profile majorant is constant.
        cap = tail/(1-l) if h==1 else (tail-round_up((h-l)/(1-d)**2,10**10))/(1-h)
        cap = round_up(cap,10**10)
        # For fixed u, (1+s(u))^2 ds/du increases with R.
        P = lambda u: (1+R1)/(1+R1*(1-u))
        pieces.append((l,round_up(cap**2*(P(h)**3-P(l)**3)/3,10**10)))
    return tuple(pieces),twice_sigma


@lru_cache(maxsize=2048)
def stratified_constant(R0, R1, eps):
    """Squared transverse transport bound per unit loss on a length interval."""
    pieces,twice_sigma = stratified_pieces(R0,R1,eps)
    total = sum(weight for _,weight in pieces)
    return 8*total/((1+R0)*(1-twice_sigma))


def signed_stationarity_upper(R0,R1,gamma,eps):
    """Upper K=G-gamma*(A-A0), retaining the axial excess."""
    gamma = Q((10**6*gamma).__floor__(),10**6)
    if gamma<=0:
        return sqrt_upper(eps*stratified_constant(R0,R1,eps))
    pieces,twice_sigma = stratified_pieces(R0,R1,eps)
    scale = 2/((1+R0)*(1-twice_sigma))
    # These values bound W_A/W from below on their entire mass intervals.
    ratios = [(1+2/(R1*(1-u)))/(1+R1) for u,_ in pieces]
    central = sqrt_upper(scale*sum(weight for _,weight in pieces)/eps)
    return min(round_up(lam*eps+scale*sum(round_up(weight/(lam+gamma*r),10**10)
                                        for (_,weight),r in zip(pieces,ratios)),10**10)
               for lam in (3*central/4,7*central/8,central))


def check_identities():
    import sympy as sp

    h,r,x = sp.symbols("h r x", positive=True)
    A = 1-h
    left = sp.log(A+x)+A/(A+x)-1/(1-x)-sp.log(1-x)
    assert sp.cancel(sp.diff(left,x)-x*((A+x)**-2-(1-x)**-2)) == 0
    assert sp.simplify(left.subs(x,h/2)-left.subs(x,0)+sp.log(1-h)+h/(1-h/2)) == 0
    assert sp.cancel(1/(1-h)+1-2/(1-h/2)-h*h/((1-h)*(2-h))) == 0
    expected = h**3/12+h**4/8+11*h**5/80
    assert (sp.series(-sp.log(1-h)-h/(1-h/2),h,0,6).removeO()-expected).expand() == 0
    # The general tail integral equals omega(r/(1-h))-omega(r).
    tail = r/A-sp.log(1+r/A)-r+sp.log(1+r)
    assert sp.cancel(sp.diff(tail,r,2)-((A+r)**-2-(1+r)**-2)) == 0
    assert tail.subs(r,0) == 0 and sp.diff(tail,r).subs(r,0) == 0
    R,P = sp.symbols("R P", positive=True)
    M = (1+P+R)/2
    A = 1+1/P-2/M
    reverse = R/P-2+sp.log(P)+2/M
    assert sp.cancel(R*A-reverse-(R-2-sp.log(P)+2*P/M)) == 0
    print("Exact interior-defect envelope and positive rational lower terms verified.")


def check_constants():
    from check_chord_gap import chord_constant
    for R in map(Q,("2","3","4","5")):
        for eps in map(Q,(".0001",".0004",".0016")):
            new = stratified_constant(R,R,eps)
            old = chord_constant(R,eps)
            assert 0 < new < old
            print(f"R={R}, excess={eps}: stratified-to-old factor <= {round_up(new/old,1000)}")


if __name__ == "__main__":
    check_identities()
    check_constants()
