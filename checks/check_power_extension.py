"""Rational closure and Newton witnesses for the two-power curvature profile."""

from fractions import Fraction as Q
from math import prod
from check_closed_extension import certify, extension_data, extension_forms, falling, nonnegative
from check_exact_witness import Box, log_lower
from check_larger_extension import subdivide


def profile_data(m, p, ratio):
    scale = Q(2*(m+3)*(m+p+3), p)
    slope = Q(2*(m+3)*(m+p+3), (m+2)*(m+p+2))
    tilt = ratio/(slope*(slope-1))
    curvature = scale*(Q(1, m+1)-Q(1, m+p+1))
    inner = {
        1: curvature/2,
        m+2: -scale/prod(range(m+1, m+4)),
        m+p+2: scale/prod(range(m+p+1, m+p+4)),
    }
    outer = {0:slope, -1:Q(-1)}
    for n in range(4):
        assert sum(c*falling(j+1,n) for j,c in inner.items()) == sum(
            c*falling(j+1,n) for j,c in outer.items())
    return tilt, slope, inner, outer


def extension(tilt, inner, outer):
    for mixed, expected in ((True,49),(False,39)):
        leaves = 0

        def test(poly, strict=False):
            def visit(piece, depth):
                nonlocal leaves
                try:
                    certify(piece, strict)
                except AssertionError:
                    assert depth < 14
                    for half in subdivide(piece, depth % 2):
                        visit(half, depth+1)
                else:
                    leaves += 1
            visit(poly, 0)

        determinant, sextic = extension_forms(tilt, inner, outer if mixed else inner)
        test(determinant, True)
        nonnegative(sextic, mixed, test)
        assert leaves == expected
        print("mixed region" if mixed else "inner square", leaves, "sign boxes", flush=True)


def check_witness(extension_data, parameters, times, decrement_bounds, comparator, half):
    tilt, slope, inner, outer = extension_data
    shift = tilt*slope/(1+tilt*slope*slope)
    B, c, d = map(Q, parameters)
    y_scale = (1-shift)/B
    assert min(B,c,d)>0
    x0, y0 = Q(1), shift+y_scale
    c, d = c/(1-shift), d/y_scale

    def profile(x, n):
        interval = x if isinstance(x,Box) else Box(x)
        assert interval.lo>0
        if interval.hi <= 1:
            return sum(c*falling(j+1,n)*x**(j+1-n) for j,c in inner.items())
        assert interval.lo >= 1
        return (slope*x-1,slope,Q(0))[n]

    def data(x, y):
        P, Px, Pxx = (profile(x,n) for n in range(3))
        S, Sy, Syy = (profile(y,n) for n in range(3))
        F = x*y+tilt*P*S
        Fx, Fy = y+tilt*Px*S, x+tilt*P*Sy
        Hxx = (Fx*Fx/F-tilt*Pxx*S)/F
        Hyy = (Fy*Fy/F-tilt*P*Syy)/F
        Hxy = (Fx*Fy/F-1-tilt*Px*Sy)/F
        return F, c-Fx/F, d-Fy/F, Hxx, Hxy, Hyy

    def direction(jet):
        _, g, h, J, K, L = jet
        det = J*L-K*K
        return (K*h-L*g)/det,(K*g-J*h)/det

    start = data(x0,y0)
    vx, vy = direction(start)
    decrement2 = -start[1]*vx-start[2]*vy
    lo, hi = map(Q,decrement_bounds)
    assert lo**2 < decrement2 < hi**2

    def derivative(t):
        _, g, h, *_ = data(x0+t*vx,y0+t*vy)
        return vx*g+vy*h

    s = Box(*times)
    assert derivative(s.lo)<0<derivative(s.hi)
    x1,y1 = x0+s*vx,y0+s*vy
    assert x1.lo>1 and 0<y1.lo<=y1.hi<1
    first = data(x1,y1)
    if half:
        X,Y = map(Q,comparator)
        x2,y2 = shift+(1-shift)*X,shift+y_scale*Y
        target = data(x2,y2)
    else:
        wx, wy = direction(first)
        x2,y2 = x1+Q(comparator)*wx,y1+Q(comparator)*wy
        target = data(x2,y2)
    ratio = (start[0]*target[0]/(first[0]**2)).lo
    ratio = Q((ratio*10**12)//1,10**12)
    margin = log_lower(ratio)+(c*(2*x1-x0-x2)+d*(2*y1-y0-y2)).lo
    assert margin > Q(".0000038")
    print("decrement",float(lo),float(hi),"gap > 3.8e-6",flush=True)


def main():
    parameters = profile_data(19,20,Q(".94"))
    tilt,slope,inner,outer = parameters
    eta = tilt/(1+tilt*slope*(slope-1))**2
    assert eta == Q(42025,413996) and Q(729,7192)<eta<Q(1,2)
    extension(tilt,inner,outer)
    check_witness(parameters, (".460322986",".106671159","1.333576992"),
                  ("1.45265403538","1.45265403540"),(".95656513",".95656515"),
                  "2.6611373",False)
    check_witness(parameters, (".520275847",".12441217","1.334244909"),
                  ("1.42118840190","1.42118840192"),(".94037191",".94037194"),
                  ("7.96670384",".74285831"),True)
    slope,tilt,_,_,_,inner,outer = extension_data(25)
    earlier = (tilt,slope,inner,outer)
    assert earlier == profile_data(25,1,Q(1))
    check_witness(earlier, (".521327536",".124411469","1.334229954"),
                  ("1.42116564355","1.42116564357"),(".94036870",".94036874"),
                  ("7.96670974",".742863"),True)


if __name__ == "__main__":
    main()
