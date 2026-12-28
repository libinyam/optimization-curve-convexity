"""Exact one-entry tests for terminal gradient and shear constraints."""

from fractions import Fraction as Q

from check_exact_witness import Box


def quadratic_minimum(c, b, a, lo, hi):
    """Minimum of c*t^2 + b*t + a over a closed rational interval."""
    assert c >= 0 and lo <= hi
    if c == 0:
        return a + min(b*lo, b*hi)
    t = min(hi, max(lo, -Q(b)/(2*c)))
    return (c*t+b)*t+a


def norm_row(D0, D1, w0, w1):
    """Linear part of the common monic quadratic for a normalized row."""
    return w0*w1, D1*w0*w0+D0*w1*w1-D0*D1


def minmax_gram(rows, lo, hi):
    """Exact quadratic minimax and its unique minimizer for fixed rational data."""
    S, K = zip(*rows)
    candidates = {lo, hi, *(s for s in S if lo < s < hi)}
    for j, s in enumerate(S):
        for k in range(j):
            if s != S[k]:
                v = Q(K[j]-K[k])/(2*(s-S[k]))
                if lo < v < hi:
                    candidates.add(v)
    return min((t*t+max(k-2*s*t for s,k in rows), t) for t in candidates)


def tangent_quadratic(center, slope, radius4, determinant_cap, z):
    """Outward coefficients of a lower quadratic for the Schur residual."""
    c = 4*z**3
    return radius4,slope*c,center*c-3*z**4-radius4*determinant_cap


def separates(t, terms):
    """Check a nonnegative combination of outward lower quadratics."""
    c = sum(weight*row[0] for weight,row in terms)
    b = sum(weight*row[1] for weight,row in terms)
    a = sum(weight*row[2] for weight,row in terms)
    assert all(weight >= 0 for weight,_ in terms)
    if t.lo < 0 and quadratic_minimum(c,b.hi,a.lo,t.lo,min(t.hi,0)) <= 0:
        return False
    return t.hi < 0 or quadratic_minimum(c,b.lo,a.lo,max(t.lo,0),t.hi) > 0


def quartic_tangent(center, slope, radius4, determinant_cap, t):
    """Strictly exclude a whole t interval using one rational quartic tangent."""
    z = (center.lo+center.hi+(slope.lo+slope.hi)*(t.lo+t.hi)/2)/2
    return separates(t,((Q(1),tangent_quadratic(center,slope,radius4,determinant_cap,z)),))


def dual_mass_upper(M, mass_upper, available):
    """Outward cap on the terminal dual norm from the whole dual chord."""
    if not 0 < M.lo <= M.hi or available <= M.hi/(1+M.hi):
        return available
    # This lower bound on the required pairing increases on the tested band.
    def rejects(N):
        return M.lo+N-4*M.hi*N/(M.hi+(1+M.hi)*N)>mass_upper

    if not rejects(available):
        return available
    lo,hi = M.hi/(1+M.hi), available
    for _ in range(14):
        mid = (lo+hi)/2
        if rejects(mid):
            hi = mid
        else:
            lo = mid
    return hi


def check_minmax():
    rows = [norm_row(Q(1), Q(1), Q(1), Q(0)),
            norm_row(Q(1), Q(1), Q(3,4), Q(3,4))]
    assert minmax_gram(rows, Q(-1), Q(1)) == (Q(1,81),Q(1,9))
    # Boundary feasibility must still be intersected with positive
    # definiteness. This case has a zero only at t=1.
    singular = [norm_row(Q(1),Q(1),Q(1),Q(1))]
    assert minmax_gram(singular,Q(-1),Q(1)) == (0,1)
    flat = [norm_row(Q(1),Q(1),Q(0),Q(0))]
    assert minmax_gram(flat,Q(-1),Q(1)) == (-1,0)
    print("Exact quadratic minimax covers interior, zero-row and singular cases.")


def check_mixed_separator():
    # These constraints are separately feasible at t=0 and t=1/2.
    S,K = norm_row(Q(1),Q(1),Q(9999,10000),Q(0))
    assert K < 0
    dual = Q(1), Box(-2*S), Box(K)
    radius4 = Q(1,32)
    assert -(1-Q(1,2)**2)*radius4 < 0
    schur = tangent_quadratic(Box(Q(-1,2)),Box(1),radius4,Q(1),Q(-1,2))
    assert separates(Box(0,1),((Q(19,20),dual),(Q(1,20),schur)))
    print("A two-row rational quadratic separates a dual norm and a Schur constraint.")


if __name__ == "__main__":
    check_minmax()
    check_mixed_separator()
