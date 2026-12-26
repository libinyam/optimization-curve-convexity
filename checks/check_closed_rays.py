"""A Dikin trial and a signed transverse-gradient comparison, using rational arithmetic."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from check_coupled_rays import data, coefficients, split, boxes, log_hi, z_bounds, OK, prune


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


def cap_boxes(C, box, zs, lo, cap, second_length_cap, depth=0):
    if (box[1][0]>cap(box[0][1]) or
        corridor_outside(box,Q(".5"),second_length_cap) or
        OK(C,"move",box) or prune(box,zs,lo)):
        return 1
    if depth>=52:
        raise AssertionError([[float(t) for t in interval] for interval in box])
    lengths=[float(v-u)*2**j for (u,v),j in zip(box,[2,0,0])]
    j=lengths.index(max(lengths))
    a,b=box[j]
    m=(a+b)/2
    return sum(cap_boxes(A,box[:j]+[I]+box[j+1:],zs,lo,cap,second_length_cap,depth+1)
               for A,I in zip(split(C,j),[(a,m),(m,b)]))


def one(
    path, top, lo, hi, mu, v, *, bottom=Q(".844"), orthogonal=True,
    trial=None, cap=Q(1), second_length_cap=None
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

    def radius_cap(a):
        if not orthogonal:
            return 1 - (1 - top) ** 2
        if second_length_cap is None:
            return cap
        from check_reverse_domain import midpoint_cap
        return min(cap, midpoint_cap(a), 1 - (1-a)/(1+second_length_cap))

    def closed(s, t, w, co, i, h, mode, m):
        t *= radius_cap(h * (i + 1))
        A = data(s, t, w, co, i, h, mode, m)
        a = h * (i + s)
        d = (1 + w * w) ** 4
        Y = t * (1 - w * w) / (1 + w * w)
        # Add the contribution of the signed transverse gradient, then
        # enforce the start comparison at both endpoints of the q range.
        A[2] += 2 * mu * beta * a * Y * d
        A[5] += mu * beta * rho * Y * d
        A.append(A[4] - mu * ((fee - alpha * a) * Y + hi * (Y - v * (1 - t))) * d)
        A[4] -= mu * ((fee - alpha * a) * Y + lo * (Y - v * (1 - t))) * d
        return A

    rows = [list(map(Q, line.split())) for line in path.read_text().splitlines()]
    n = len(rows) - 2
    assert n > 0 and all(len(row) == 7 for row in rows)
    assert 0 <= rows[0][-1] <= rows[-1][-1] <= 1
    assert all(x[-1] <= y[-1] for x, y in zip(rows, rows[1:]))
    h = top / n
    zs = z_bounds(16000, top)
    # At the start J >= 2*lo.  Use a rational upper bound on omega(top).
    # log(1+top) = log(2)-log(2/(1+top)).
    # A one-sided bound for log(2) via the first 16 positive terms.
    log2lo = 2 * sum(Q(1, 3) ** (2 * j + 1) / (2 * j + 1) for j in range(16))
    initial = 2 * lo - top + log2lo - log_hi(2 / (1 + top))
    total = 0
    for i in range(n):
        A = coefficients(rows[i : i + 3], i, h, k, Q(0), closed)
        box = [(h * i, h * (i + 1)), (Q(0), radius_cap(h * (i + 1))), (Q(-1), Q(1))]
        if i == 0:
            C = A[0:1, :, :, 5:6]
            sub = [(Q(0), Q(0)), box[1], box[2]]
            if orthogonal:
                C = split(C, 2)[0][:, :, -1:, :]
                sub[2] = (Q(0), Q(0))
            total += boxes(C, "end", sub, zs, lo, bottom)
        for j in [4, 8]:
            total += boxes(A[:, :, :, [j, 6, 7]], "start", box, zs, initial, bottom)
        if second_length_cap is None:
            total += boxes(A[:, :, :, :4], "move", box, zs, lo, bottom)
        else:
            total += cap_boxes(A[:, :, :, :4], box, zs, lo, radius_cap, second_length_cap)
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
