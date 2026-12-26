"""A Dikin trial and a signed transverse-gradient comparison, using rational arithmetic."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from check_coupled_rays import data, coefficients, split, boxes, log_hi, z_bounds


def one(
    path, top, lo, hi, mu, v, *, bottom=Q(".844"), orthogonal=True, trial=None, cap=Q(1)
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

    # With the true minimizer as comparator, t=R/(1+R) has a finite
    # domain restriction from the starting distance and arc length.
    tmax = cap if orthogonal else 1 - (1 - top) ** 2

    def closed(s, t, w, co, i, h, mode, m):
        t *= tmax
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
        box = [(h * i, h * (i + 1)), (Q(0), tmax), (Q(-1), Q(1))]
        if i == 0:
            C = A[0:1, :, :, 5:6]
            sub = [(Q(0), Q(0)), box[1], box[2]]
            if orthogonal:
                C = split(C, 2)[0][:, :, -1:, :]
                sub[2] = (Q(0), Q(0))
            total += boxes(C, "end", sub, zs, lo, bottom)
        for j in [4, 8]:
            total += boxes(A[:, :, :, [j, 6, 7]], "start", box, zs, initial, bottom)
        total += boxes(A[:, :, :, :4], "move", box, zs, lo, bottom)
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
