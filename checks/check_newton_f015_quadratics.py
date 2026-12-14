#!/usr/bin/env python3
"""Exact rational check of the quadratic jet data in newton-concave-length F015.

For M = L + 1 the proof builds points x_k, rank-one Hessians H_k = I + u_k u_k^T,
values v_k, and quadratics q_j. This script checks, in exact arithmetic, unique
activity of q_k at x_k, the Newton direction d_k = -e_k, vanishing of the line
derivative at t = 1, and the decrease formula 1 + k/M.
"""

from fractions import Fraction


def zeros(n):
    return [Fraction(0) for _ in range(n)]


def dot(u, v):
    return sum(ui * vi for ui, vi in zip(u, v))


def apply_h(u, v):
    return [vi + dot(u, v) * ui for ui, vi in zip(u, v)]


def quad(v_value, g, u, x, center):
    diff = [xi - ci for xi, ci in zip(x, center)]
    return v_value + dot(g, diff) + Fraction(1, 2) * dot(diff, apply_h(u, diff))


def build(m):
    points = []
    for k in range(m + 1):
        x = zeros(m)
        for r in range(k, m):
            x[r] = Fraction(1)
        points.append(x)
    directions = []
    for k in range(m):
        d = zeros(m)
        d[k] = Fraction(-1)
        directions.append(d)
    us = []
    gs = []
    for k in range(m):
        n_k = m - k
        u = zeros(m)
        u[k] = Fraction(2 * m)
        for r in range(k + 1, m):
            u[r] = Fraction(1, n_k)
        us.append(u)
        gs.append(apply_h(u, [Fraction(1) if i == k else Fraction(0) for i in range(m)]))
    us.append(zeros(m))
    gs.append(zeros(m))
    deltas = [Fraction(1) + Fraction(k, m) for k in range(m)]
    values = []
    running = Fraction(0)
    for delta in reversed(deltas):
        running += delta
        values.append(running)
    values.reverse()
    values.append(Fraction(0))
    return points, directions, us, gs, deltas, values


def check_dimension(m):
    points, directions, us, gs, deltas, values = build(m)
    assert values[-1] == 0
    for k in range(m):
        assert values[k] - values[k + 1] == deltas[k]
        assert deltas[k] < deltas[k + 1] if k + 1 < m else True

    for k in range(m + 1):
        active = quad(values[k], gs[k], us[k], points[k], points[k])
        assert active == values[k]
        for j in range(m + 1):
            if j == k:
                continue
            other = quad(values[j], gs[j], us[j], points[k], points[j])
            assert other < active

    for k in range(m):
        d = directions[k]
        assert apply_h(us[k], d) == [-gs[k][i] for i in range(m)]
        # Line derivative of q_{k+1} along d_k vanishes at the next point.
        assert dot(gs[k + 1], d) == 0
        assert dot(d, apply_h(us[k + 1], directions[k + 1] if k + 1 < m else zeros(m))) == 0
        if k + 1 < m:
            assert dot(d, directions[k + 1]) == 0
            assert apply_h(us[k + 1], d) == d


def main():
    for m in (2, 3, 4, 6, 8, 12):
        check_dimension(m)
    print("newton-concave-length F015 quadratic checks passed.")
    print("checked M in {2, 3, 4, 6, 8, 12}; unscaled Delta_k = 1 + k/M.")


if __name__ == "__main__":
    main()
