"""A Dikin trial and a signed transverse-gradient comparison, using rational arithmetic."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from check_coupled_rays import (
    OK, boxes, ceil_frac, coefficients, data, log_hi, prune, split, tangent, z_bounds,
)


def corridor_outside(box, vlo_end, vhi_end):
    (a0,a1),(t0,t1),(p0,p1) = box
    Rlo,Rhi=t0/(1-t0),t1/(1-t1)
    u0,u1=2*p0/(1+p0*p0),2*p1/(1+p1*p1)
    Ulo=min(Rlo*u0,Rhi*u0)
    Uhi=max(Rlo*u1,Rhi*u1)
    w0=min(abs(p0),abs(p1)) if p0*p1>0 else Q(0)
    w1=max(abs(p0),abs(p1))
    Vlo=Rlo*(1-w1*w1)/(1+w1*w1)
    Vhi=min(Rhi*(1-w0*w0)/(1+w0*w0),vhi_end/(1-a1))
    margin=Vhi*((1-a1)**(-2)-1)
    return (Vlo>Vhi or Vhi<vlo_end*(1-a1)
            or Ulo>a1/(1-a1)+margin or Uhi<a0/(1+a0)-margin)


def trace_box(C):
    """Bernstein test using the planar cubic bound on the scalar part."""
    for r,u,b,c in C.reshape(-1,4):
        norm_squared = (u-c)**2+b*b
        residual = 100*r-77*abs(u+c)
        if (r < 0 or r*r < norm_squared or residual < 0
                or residual*residual < 23**2*norm_squared):
            return False
    return True


def cap_boxes(C, box, zs, lo, cap, second_length_cap, depth=0, *, use_trace=False,
              reachable=None):
    if (box[1][0]>cap(box[0][1]) or
        corridor_outside(box,Q(".5"),second_length_cap) or
        (trace_box(C) if use_trace else OK(C,"move",box)) or prune(box,zs,lo)
        or (reachable is not None and reachable(box))):
        return 1
    if depth>=52:
        raise AssertionError([[float(t) for t in interval] for interval in box])
    lengths=[float(v-u)*2**j for (u,v),j in zip(box,[2,0,0])]
    j=lengths.index(max(lengths))
    a,b=box[j]
    m=(a+b)/2
    return sum(cap_boxes(A,box[:j]+[I]+box[j+1:],zs,lo,cap,second_length_cap,
                         depth+1,use_trace=use_trace,reachable=reachable)
               for A,I in zip(split(C,j),[(a,m),(m,b)]))


def linked_start_boxes(C, box, lo, hi, depth=0, *, use_gap=False, coupling=None):
    """Compare on the joint initial states J >= 2*q."""
    a,(t0,t1),(_,w1) = box
    p, log_cost = tangent((t0+t1)/2)
    if use_gap and depth >= 18:
        p = Q(round(16384*(t0+t1)/2),16384)
        log_cost = log_hi(1/(1-p))
    cosine_max = 2*w1/(1+w1*w1)
    slope = max(value*cosine_max for value in a)-p
    t = t1 if slope >= 0 else t0
    upper_J = slope*t/(1-t)+log_cost-p
    hi = min(hi,upper_J/2)
    if hi < lo:
        return 1
    den = p.denominator*log_cost.denominator
    A = (C[...,0]*den + C[...,1]*p.numerator*log_cost.denominator
         - C[...,2]*log_cost.numerator*p.denominator)
    B = C[...,3]*den
    low_good = (A*lo.denominator+B*lo.numerator).min() >= 0
    if low_good and (A*hi.denominator+B*hi.numerator).min() >= 0:
        return 1
    if use_gap in ("targeted","targeted-signed") and depth>=16:
        from check_chord_gap import chord_gap
        cost = min(Q(x,-y) for x,y in zip(A.flat,B.flat) if y<0) if low_good else lo
        desired = (1+(10**7*(upper_J-2*cost)).__floor__())*Q(1,10**7)
        if 0 < desired <= Q(".004") and chord_gap(box,cost,hi,refined=True,
                                                   coupling=coupling,desired=desired,
                                                   signed=use_gap=="targeted-signed"):
            return 1
    elif use_gap and depth >= 16 and (low_good or coupling is not None):
        from check_chord_gap import chord_gap
        for lower in (lo,max(lo,hi-Q(".0008"))):
            gap = (chord_gap(box,lower,hi,refined=use_gap in ("refined","coupled"),
                              coupling=coupling) if lower <= hi else 0)
            if gap:
                cap = (upper_J-gap)/2
                hi = min(hi,cap if lower==lo and coupling is not None else max(lower,cap))
                if hi < lo:
                    return 1
        if low_good and (A*hi.denominator+B*hi.numerator).min() >= 0:
            return 1
    assert depth < 48, [[float(x) for x in row] for row in box]
    j = max(range(3),key=lambda j:(box[j][1]-box[j][0])*2**j)
    left,right = box[j]
    mid = (left+right)/2
    return sum(linked_start_boxes(A,box[:j]+[I]+box[j+1:],lo,hi,depth+1,use_gap=use_gap,
                                  coupling=coupling)
               for A,I in zip(split(C,j),[(left,mid),(mid,right)]))


def linked_terminal_boxes(rows, mu, beta, rho, lower, upper):
    """Orthogonal terminal polynomial on the feasible second-length interval."""
    coefficients0 = [(x+y)/2 for x,y in zip(*rows[:2])]
    c0,c1,_,c3,*_ = coefficients0

    def value(t):
        return mu*beta*rho*t-c0*(1-t)-c1*t-c3*t*t

    def check(a,b,depth=0):
        x,y = value(a),value(b)
        mid = (a+b)/2
        if min(x,y,2*value(mid)-(x+y)/2) > 0:
            return 1
        assert depth < 20, (float(a),float(b))
        return check(a,mid,depth+1)+check(mid,b,depth+1)

    return check(lower/(1+lower),upper/(1+upper))


def one(
    path, top, lo, hi, mu, v, *, bottom=Q(".844"), orthogonal=True,
    trial=None, cap=Q(1), second_length_cap=None, linked_floor=None, shift=Q(0),
    arc_reachability=False, spline_top=None, joint_motion=False, start_gap=False,
    final_gamma_add=Q(0)
):
    alpha, beta, rho, fee = map(Q, [".37", ".39", ".27", ".27843"])
    if trial is not None:
        alpha, beta, rho, fee = trial
    s2 = alpha**2 + beta**2
    z = s2 * 10**24
    r = Q(isqrt(z.numerator // z.denominator) + 1, 10**12)
    assert s2 <= r * r < 1 and 0 <= rho < 1 and beta > 0 and mu > 0
    assert log_hi(1 / (1 - r)) - r + log_hi(1 / (1 - rho)) - rho <= fee
    k = 2 - mu * v
    # This length cap refers to a failed first comparison with Y=X2.
    # The separate nonorthogonal cap refers to Y=x^star.
    assert second_length_cap is None or orthogonal and second_length_cap > 0
    if linked_floor is not None:
        from check_axial_bound import log_lo
        assert second_length_cap is not None and 0<linked_floor<1
        inverse = 1/(1-linked_floor)
        assert inverse-1-log_lo(inverse) < lo
        assert 27*Q(".77")**2 > 16
    reachable = None
    if arc_reachability:
        from check_reachable_rays import arc_outside, arc_switch, deficit_outside, joint_outside, stretch
        assert linked_floor is not None
        switch = arc_switch(hi,bottom)

        def reachable(box):
            return (arc_outside(box,switch,linked_floor,second_length_cap)
                    or (joint_motion and joint_outside(box,switch,linked_floor,second_length_cap))
                    or deficit_outside(box,zs,lo,hi,bottom))

    def radius_cap(a):
        if not orthogonal:
            return 1 - (1 - top) ** 2
        if second_length_cap is None:
            return cap
        from check_reverse_domain import midpoint_cap
        factor = stretch(a,switch) if arc_reachability else 1/(1-a)
        return min(cap,midpoint_cap(a),1-1/(factor*(1+second_length_cap)))

    def cell_end(i,h):
        return top if i == n-1 else h*(i+1)

    def closed(s, t, w, co, i, h, mode, m):
        t *= radius_cap(cell_end(i,h))
        A = data(s, t, w, co, i, h, mode, m)
        a = h * (i + s)
        d = (1 + w * w) ** 4
        Y = t * (1 - w * w) / (1 + w * w)
        # Add the contribution of the signed transverse gradient, then
        # enforce the start comparison at both endpoints of the q range.
        A[2] += 2 * mu * beta * a * Y * d
        A[5] += mu * beta * rho * Y * d
        if linked_floor is None:
            A.append(A[4] - mu*((fee-alpha*a)*Y+hi*(Y-v*(1-t)))*d)
            A[4] -= mu*((fee-alpha*a)*Y+lo*(Y-v*(1-t)))*d
        else:
            X = t*2*w/(1+w*w)
            A[4] += ((1-gamma)*a*X-mu*(fee-alpha*a)*Y)*d
            A[6] *= gamma
            A[7] *= gamma
            A.append(-((k-2*gamma)*(1-t)+mu*Y)*d)
        return A

    rows = [list(map(Q, line.split())) for line in path.read_text().splitlines()]
    n = len(rows) - 2
    assert n > 0 and all(len(row) == 7 for row in rows)
    rows[-1][-1] += final_gamma_add
    for row in rows:
        row[0] += shift
    assert 0 <= rows[0][-1] <= rows[-1][-1] <= 1
    assert all(x[-1] <= y[-1] for x, y in zip(rows, rows[1:]))
    h = (spline_top if spline_top is not None else top)/n
    final_s = top/h-(n-1)
    assert final_s >= 1
    zs = z_bounds(16000,Q(ceil_frac(16000*top),16000))
    g0,g1,g2 = (row[-1] for row in rows[-3:])
    gamma = ((1-final_s)**2*g0+(1+2*final_s-2*final_s**2)*g1+final_s**2*g2)/2
    assert gamma <= 1 and (final_s-1)*g0+(1-2*final_s)*g1+final_s*g2 >= 0
    # At the start J >= 2*lo.  Use a rational upper bound on omega(top).
    # log(1+top) = log(2)-log(2/(1+top)).
    # A one-sided bound for log(2) via the first 16 positive terms.
    log2lo = 2 * sum(Q(1, 3) ** (2 * j + 1) / (2 * j + 1) for j in range(16))
    initial = 2 * lo - top + log2lo - log_hi(2 / (1 + top))
    total = 0
    for i in range(n):
        end = cell_end(i,h)
        span = end/h-i

        def motion_eval(s,t,w,co,i,h,mode,m):
            return closed(s*span,t,w,co,i,h,mode,m)

        A = coefficients(rows[i:i+3],i,h,k,Q(0),motion_eval)
        box = [(h*i,end),(Q(0),radius_cap(end)),(Q(-1),Q(1))]
        if i == 0:
            if linked_floor is None:
                C = A[0:1, :, :, 5:6]
                sub = [(Q(0),Q(0)),box[1],box[2]]
                if orthogonal:
                    C = split(C,2)[0][:,:,-1:,:]
                    sub[2] = (Q(0),Q(0))
                total += boxes(C,"end",sub,zs,lo,bottom)
            else:
                total += linked_terminal_boxes(rows,mu,beta,rho,linked_floor,second_length_cap)
        if linked_floor is None:
            for j in [4,8]:
                total += boxes(A[:,:,:,[j,6,7]],"start",box,zs,initial,bottom)
        elif box[0][1] >= bottom:
            start_lo = max(bottom,box[0][0])
            s0 = start_lo/h-i

            def start_eval(s,t,w,co,i,h,mode,m):
                return closed(s0+s*(span-s0),t,w,co,i,h,mode,m)

            start = coefficients(rows[i:i+3],i,h,k,Q(0),start_eval)
            coupling = (((alpha,beta,rho,fee),linked_floor,second_length_cap)
                        if start_gap in ("coupled","targeted","targeted-signed") else None)
            total += linked_start_boxes(start[:,:,:,[4,6,7,8]],
                                        [(start_lo,box[0][1]),*box[1:]],lo,hi,use_gap=start_gap,
                                        coupling=coupling)
        if second_length_cap is None:
            total += boxes(A[:, :, :, :4], "move", box, zs, lo, bottom)
        else:
            total += cap_boxes(A[:,:,:,:4],box,zs,lo,radius_cap,second_length_cap,
                               use_trace=linked_floor is not None,reachable=reachable)
    return total


if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "ray_certificates"
    top = Q(".86")
    assert Q(".844") < top <= Q(".868")
    q = Q(".31")
    for i, (high, mu, v) in enumerate(
        [(".38", ".7", "1.1"), (".43", ".6", "1.25"), (".59", ".48", "1.4")]
    ):
        high, mu, v = map(Q, [high, mu, v])
        assert high > q
        path = folder / f"closed{i}.txt"
        print(
            path.stem,
            one(path, top, q, high, mu, v),
            "Bernstein boxes certified",
            flush=True,
        )
        q = high
    assert q == Q(".59")
