#!/usr/bin/env python3
"""Numerical sanity check for F004/F007: f2 near 1 has increasing decreases."""
from mpmath import mp, log, mpf

mp.dps = 60

def f(x):
    return -log(x) - log(1-x) + 2*x

def fp(x):
    return -1/x + 1/(1-x) + 2

def fpp(x):
    return 1/x**2 + 1/(1-x)**2

def step(x):
    g, h = fp(x), fpp(x)
    d = -g/h
    lam = abs(g)/mp.sqrt(h)
    return x + d/(1+lam), lam

def check(L, eps):
    x = 1 - mpf(eps)
    deltas = []
    for k in range(L+1):
        xn, lam = step(x)
        assert 0 < xn < 1
        deltas.append(f(x)-f(xn))
        x = xn
    ok = all(deltas[i] < deltas[i+1] for i in range(L))
    return ok, [float(d) for d in deltas[:min(6,len(deltas))]], float(1-x)

print("L eps ok sample_deltas final_e")
for L in [1,2,5,10]:
    eps = mpf(2)**(-(L+7))
    ok, sample, fe = check(L, eps)
    print(L, float(eps), ok, sample, fe)
    assert ok
# Also slightly larger eps may still work
ok,_ ,_ = check(5, mpf('1e-4'))
print("L=5 eps=1e-4", ok)
print("PASS F004/F007 numerical")
