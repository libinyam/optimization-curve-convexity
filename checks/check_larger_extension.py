"""Exact certification for a larger shifted-log extension and two witnesses."""

from fractions import Fraction as Q
from flint import fmpz_poly
from check_closed_extension import certify, ctx, extension_data, formulas, forms, nonnegative
from check_exact_witness import Box, log_lower

DEGREE_PARAMETER = 25


def subdivide(poly, axis):
    """Positive integer scalings of p on the two halves of one axis."""
    degree = int(poly.degrees()[axis])
    if not degree:
        return poly, poly
    other_degree = int(poly.degrees()[1 - axis])
    lines = [{} for _ in range(other_degree + 1)]
    for (i, j), coeff in poly.to_dict().items():
        power, other = (i, j) if axis == 0 else (j, i)
        lines[int(other)][int(power)] = int(coeff) * 2 ** (degree - int(power))
    halves = ({}, {})
    shift = fmpz_poly([1, 1])
    for other, coeffs in enumerate(lines):
        if not coeffs:
            continue
        line = fmpz_poly([coeffs.get(power, 0) for power in range(max(coeffs) + 1)])
        for target, restricted in zip(halves, (line, line(shift))):
            for power, coeff in enumerate(restricted.coeffs()):
                if coeff:
                    key = (power, other) if axis == 0 else (other, power)
                    target[key] = coeff
    return tuple(ctx.from_dict(terms) for terms in halves)


def extension():
    formulas(DEGREE_PARAMETER)
    assert extension_data(DEGREE_PARAMETER)[3] == Q(729, 7192)
    for mixed in (True, False):
        leaves = 0

        def test(poly, strict=False):
            def visit(piece, depth):
                nonlocal leaves
                try:
                    certify(piece, strict)
                except AssertionError:
                    assert depth < 10
                    for half in subdivide(piece, depth % 2):
                        visit(half, depth + 1)
                else:
                    leaves += 1

            visit(poly, 0)

        determinant, sextic = forms(mixed, DEGREE_PARAMETER)
        test(determinant, True)
        nonnegative(sextic, mixed, test)
        print("mixed region" if mixed else "inner square", leaves, "polynomial sign boxes", flush=True)


def check_case(params, range_lambda, step2, half=False):
    B, c, d = map(Q, params)
    k = B * extension_data(DEGREE_PARAMETER)[3]

    def data(x, y):
        r = x*y+k
        return c-y/r, d-x/r, y*y/r**2, -k/r**2, x*x/r**2

    def direction(x, y):
        g1, g2, H11, H12, H22 = data(x,y)
        det=H11*H22-H12*H12
        return (H12*g2-H22*g1)/det,(H12*g1-H11*g2)/det

    start=Q(1)
    p, v=direction(start,start)
    g1,g2,*_=data(start,start)
    lam2=-g1*p-g2*v
    lo,hi=map(Q,range_lambda)
    assert lo**2<lam2<hi**2
    assert c>0 and d>0 and B<=1

    def derivative(t):
        x,y=start+t*p,start+t*v
        g1,g2,*_=data(x,y)
        return g1*p+g2*v

    l, r = 0, 2*10**12
    assert derivative(Q(l,10**12))<0<derivative(Q(r,10**12))
    while r-l > 1:
        mpoint=(l+r)//2
        if derivative(Q(mpoint,10**12))<0:
            l=mpoint
        else:
            r=mpoint
    step=Box(Q(l,10**12),Q(r,10**12))
    assert derivative(step.lo)<0<derivative(step.hi)
    x,y=start+step*p,start+step*v
    assert x.lo>=1 and y.lo>=B
    if half:
        wx,wy=map(Box,step2)
    else:
        a,b=direction(x,y)
        wx,wy=x+Q(step2)*a,y+Q(step2)*b
    assert wx.lo>=1 and wy.lo>=B
    ratio=((start+k)*(wx*wy+k)/(x*y+k)**2).lo
    margin=(c*(2*x-wx-1)+d*(2*y-wy-1)).lo+log_lower(Q(int(ratio*10**12),10**12))
    assert margin > Q(28,10**7)
    print("first minimizer bracket",float(step.lo),float(step.hi))
    print("decrement interval",lo,hi,"strict gap > 2.8e-6")

if __name__ == "__main__":
    extension()
    check_case([".45996978", ".10667023", "1.33362206"],
               [".9565758", ".9565759"], "2.6615931")
    check_case([".46797412", ".12443805", "1.33676619"],
               [".9409695", ".9409696"], ["7.97221", ".742124"], True)
