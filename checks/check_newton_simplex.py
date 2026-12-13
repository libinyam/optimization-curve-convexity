#!/usr/bin/env python3
"""Sample exact-line-search Newton on the 2D simplex barriers.

newton-concave-dimension F021 fixes
    f(x, y) = -24 y - log x - log y - log(1 - x - y).
F025 uses the same barrier with vertical tilt B, for every
    B > B_* = (15/4)(sqrt(3) - 1).
Both state that a start on the first-order graph (alpha + p y, y), with y > 0
small, produces an arbitrarily long strict increase of decreases. This script
samples short trajectories and checks the closed-form threshold data.
"""

from decimal import Decimal, getcontext

getcontext().prec = 50


def D(x):
    return Decimal(x)


def sqrt(x):
    return x.sqrt()


SQRT3 = sqrt(D(3))
V = sqrt((D(2) * SQRT3 - 3) / 3)
ALPHA = (1 - V) / 2
BETA = (1 + V) / 2
R = 2 + SQRT3
T0 = 1 + SQRT3
B_STAR = D(15) / 4 * (SQRT3 - 1)
# Certified p-interval for the B = 24 graph in the F021 proof.
P_F021_LO = D("-2.697359019864581742446437015731")
P_F021_HI = D("-2.697359019864581742446437012468")


def tilt_p(b):
    return -D(1) / 2 + (D(9) / 8 + (3 - 4 * b) / 24 * SQRT3) * V


def newton_data(x, y, b):
    s = 1 - x - y
    if min(x, y, s) <= 0:
        raise AssertionError("point left the simplex")
    g1 = -1 / x + 1 / s
    g2 = -b - 1 / y + 1 / s
    h11 = 1 / x**2 + 1 / s**2
    h22 = 1 / y**2 + 1 / s**2
    h12 = 1 / s**2
    det = h11 * h22 - h12 * h12
    d1 = -(h22 * g1 - h12 * g2) / det
    d2 = -(-h12 * g1 + h11 * g2) / det
    return d1, d2, s


def line_derivative(x, y, d1, d2, t, b):
    s = 1 - x - y
    xx = x + t * d1
    yy = y + t * d2
    ss = s - t * (d1 + d2)
    if min(xx, yy, ss) <= 0:
        raise AssertionError("line point left the simplex")
    return -b * d2 - d1 / xx - d2 / yy + (d1 + d2) / ss


def feasible_cap(x, y, d1, d2):
    s = 1 - x - y
    caps = []
    for value, direction in ((x, d1), (y, d2), (s, -(d1 + d2))):
        if direction < 0:
            caps.append(value / (-direction))
    if not caps:
        raise AssertionError("Newton ray does not meet the boundary")
    return min(caps)


def exact_step(x, y, b):
    d1, d2, _ = newton_data(x, y, b)
    assert line_derivative(x, y, d1, d2, D(0), b) < 0
    cap = feasible_cap(x, y, d1, d2)
    # Stay strictly inside the open segment where phi' tends to +infinity.
    right = cap * (1 - D("1e-18"))
    left = D(0)
    assert line_derivative(x, y, d1, d2, right, b) > 0
    for _ in range(180):
        mid = (left + right) / 2
        if line_derivative(x, y, d1, d2, mid, b) < 0:
            left = mid
        else:
            right = mid
    t = (left + right) / 2
    return x + t * d1, y + t * d2


def f_value(x, y, b):
    s = 1 - x - y
    return -b * y - x.ln() - y.ln() - s.ln()


def decreases(b, y0, steps):
    p = tilt_p(b)
    x = ALPHA + p * y0
    y = y0
    values = [f_value(x, y, b)]
    for _ in range(steps):
        x, y = exact_step(x, y, b)
        values.append(f_value(x, y, b))
    return [values[k] - values[k + 1] for k in range(steps)]


def smooth_cycle_checks():
    # At y = 0 the smooth extension of the Newton map swaps alpha and beta.
    for x, nxt in ((ALPHA, BETA), (BETA, ALPHA)):
        s = 1 - x
        k = x * x + s * s
        ell = -1 / k
        sigma1 = x + ell * x * x
        sigma3 = s + ell * s * s
        assert abs(sigma1 + sigma3) < D("1e-40")
        assert abs(x + T0 * sigma1 - nxt) < D("1e-30")
        psi = -sigma1 / (x + T0 * sigma1) - 1 / (1 + T0) - sigma3 / (s + T0 * sigma3)
        assert abs(psi) < D("1e-30")


def main():
    assert D(0) < V < 1
    assert ALPHA + BETA == 1
    assert abs(3 * V**4 + 6 * V**2 - 1) < D("1e-40")
    assert B_STAR > 0
    p24 = tilt_p(D(24))
    assert P_F021_LO < p24 < P_F021_HI
    smooth_cycle_checks()

    # F021, B = 24, well above the threshold.
    deltas = decreases(D(24), D("1e-7"), 6)
    for k in range(5):
        assert deltas[k] < deltas[k + 1]

    # F025, a tilt only slightly above B_*.
    above = B_STAR + D("1")
    deltas_above = decreases(above, D("1e-8"), 4)
    for k in range(3):
        assert deltas_above[k] < deltas_above[k + 1]

    # Below the threshold the same graph produces a strict decrease.
    below = B_STAR / 2
    deltas_below = decreases(below, D("1e-8"), 2)
    assert deltas_below[0] > deltas_below[1]

    print("newton-concave-dimension F021/F025 sampling checks passed.")
    print("B_* =", B_STAR)
    print("p(B=24) =", p24)
    print("F021 deltas =", deltas)
    print("above-threshold deltas =", deltas_above)
    print("below-threshold deltas =", deltas_below)


if __name__ == "__main__":
    main()
