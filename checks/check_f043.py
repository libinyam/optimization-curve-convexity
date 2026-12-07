#!/usr/bin/env python3
"""Independent high-precision check of the F043 log-sum-exp GD orbit."""
from decimal import Decimal, getcontext

getcontext().prec = 80

def E(x):
    return Decimal(x)

a = [(E(0), E(0)), (E(1), E(0)), (E(14) / 15, E(1) / 3)]
tau = E(12)
c = E(48) / 49
eta = E(637) / 320


def eval_at(x):
    b = [
        E(0),
        (E(1) / 2 - x[0]) / tau,
        (E(221) / 450 - (E(14) / 15) * x[0] - (E(1) / 3) * x[1]) / tau,
    ]
    Ex = [bi.exp() for bi in b]
    Z = sum(Ex)
    w = [Ei / Z for Ei in Ex]
    mu = (
        sum(w[i] * a[i][0] for i in range(3)),
        sum(w[i] * a[i][1] for i in range(3)),
    )
    fx = c * ((x[0] ** 2 + x[1] ** 2) / 2 + tau * Z.ln())
    grad = (c * (x[0] - mu[0]), c * (x[1] - mu[1]))
    return w, mu, fx, grad


def main():
    tiny = E("1e-70")
    assert abs((a[2][0] ** 2 + a[2][1] ** 2) / 2 - E(221) / 450) < tiny
    assert abs(c - 1 / (1 + E(1) / (4 * tau))) < tiny
    assert abs(eta * c - E(39) / 20) < tiny
    assert E("1.75") < eta < 2

    x = (E(28), E(11))
    xs = [x]
    fs = []
    for _ in range(2):
        w, mu, fx, grad = eval_at(x)
        fs.append(fx)
        x = (x[0] - eta * grad[0], x[1] - eta * grad[1])
        xs.append(x)
    _, _, fx2, _ = eval_at(xs[2])
    d0, d1 = fs[0] - fs[1], fs[1] - fx2
    assert E("-26.300861") <= xs[1][0] <= E("-26.300860")
    assert E("-10.402428") <= xs[1][1] <= E("-10.402427")
    assert E("26.777038") <= xs[2][0] <= E("26.777039")
    assert E("10.213853") <= xs[2][1] <= E("10.213854")
    assert d1 - d0 > E("5.47")
    w, mu, _, _ = eval_at((E(0), E(0)))
    sig12 = sum(w[i] * (a[i][0] - mu[0]) * (a[i][1] - mu[1]) for i in range(3))
    mixed = c * sig12 / tau
    assert E("0.002574") <= mixed <= E("0.002575")
    print("F043 orbit and margin checks passed.")
    print("delta0 =", d0)
    print("delta1 =", d1)
    print("delta1-delta0 =", d1 - d0)
    print("mixed partial at 0 =", mixed)


if __name__ == "__main__":
    main()
