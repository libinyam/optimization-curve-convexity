#!/usr/bin/env python3
"""Stress-check F020/F002: on f2 and F016, once lambda<=1/3, decreases are nonincreasing."""
from mpmath import mp, log, mpf

mp.dps = 50

def run(f, fp, fpp, x0, max_steps=80):
    x = mpf(x0)
    deltas = []
    lams = []
    for _ in range(max_steps):
        g, h = fp(x), fpp(x)
        if abs(g) < mpf('1e-40'):
            break
        d = -g/h
        lam = abs(g)/mp.sqrt(h)
        xn = x + d/(1+lam)
        assert 0 < xn < 1
        deltas.append(f(x)-f(xn))
        lams.append(lam)
        x = xn
    # Find first N with lam<=1/3
    N = None
    for i, lam in enumerate(lams):
        if lam <= mpf(1)/3:
            N = i
            break
    if N is None:
        return None, lams, deltas
    ok = all(deltas[k+1] <= deltas[k] + mpf('1e-40') for k in range(N, len(deltas)-1))
    return N, [float(l) for l in lams[N:N+5]], ok, float(deltas[N]), float(deltas[-1]) if deltas else None

def f2(x):
    return -log(x)-log(1-x)+2*x
def f2p(x):
    return -1/x + 1/(1-x) + 2
def f2pp(x):
    return 1/x**2 + 1/(1-x)**2

def f4(x):
    return -log(x)-log(1-x)+4*x
def f4p(x):
    return -1/x + 1/(1-x) + 4
def f4pp(x):
    return 1/x**2 + 1/(1-x)**2

for name, f, fp, fpp, x0s in [
    ("f2", f2, f2p, f2pp, ["0.99", "0.9", "0.1", "0.01", "1-1e-6"]),
    ("f4", f4, f4p, f4pp, ["0.8", "0.9", "0.2", "0.05"]),
]:
    for x0 in x0s:
        if x0.startswith("1-"):
            x0v = 1 - mpf(x0.split("-",1)[1])
        else:
            x0v = mpf(x0)
        N, sample, ok, *_ = run(f, fp, fpp, x0v)
        print(name, x0, "N", N, "ok", ok, "lam_sample", sample)
        assert ok is True

# Also check that before threshold, increases can happen (already known)
print("PASS F020 stress")
