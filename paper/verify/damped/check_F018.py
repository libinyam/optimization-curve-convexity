#!/usr/bin/env python3
"""Independent audit of F018: narrow-strip domain, damped successor exits."""
from sympy import symbols, simplify, sqrt, Rational, Poly, ZZ

a = symbols('a', positive=True)
lam2 = a**2 * (2 + 5*a**2 + a**4) / (1 + 3*a**2)
lam = a * sqrt((2 + 5*a**2 + a**4) / (1 + 3*a**2))

# Recompute from gradient/Hessian
# d = (-a, -a(1+a^2)/(1+3a^2))
# lambda^2 = a^2 + a^2(1+a^2)^2/(1+3a^2)
lam2_direct = a**2 + a**2 * (1+a**2)**2 / (1+3*a**2)
print("lam2 identity:", simplify(lam2 - lam2_direct))

t = 1 / (1 + lam)
u_plus = a * (1 - t)  # = a*lam/(1+lam)
v_plus = a - a*(1+a**2)*t / (1+3*a**2)
gap = simplify(v_plus - u_plus)
gap_claimed = 2*a**3 / ((1+3*a**2)*(1+lam))
print("gap identity:", simplify(gap - gap_claimed))

# For a in (0,1/2]: lam^2 <= 53/64 < 1, so lam < 1
# Bound: (1+3a^2)(1+lam) < 7/4 * 2 = 7/2
# so gap > 2a^3 / (7/2) = 4a^3/7 > a^3/1000

def check_numeric(av):
    from mpmath import mp
    mp.dps = 80
    aa = mp.mpf(av)
    l2 = aa**2 * (2 + 5*aa**2 + aa**4) / (1 + 3*aa**2)
    la = mp.sqrt(l2)
    gapv = 2*aa**3 / ((1+3*aa**2)*(1+la))
    strip = aa**3 / 1000
    return float(la), float(gapv), float(strip), gapv > strip, la < 1

print("\na | lambda | gap | strip | gap>strip | lam<1")
for av in ["0.5", "0.25", "0.1", "0.01", "0.001", "1e-6"]:
    la, gapv, strip, ok, l1 = check_numeric(av)
    print(av, la, gapv, strip, ok, l1)
    assert ok and l1

# Algebraic: for a<=1/2, prove lam^2 <= 53/64 using rational
# lam2 = a^2(2+5a^2+a^4)/(1+3a^2) <= a^2(2+5a^2+a^4) since denom>=1
# at a=1/2: (1/4)*(2+5/4+1/16)= (1/4)*(32/16+20/16+1/16)=(53/64)
a_half = Rational(1,2)
val = simplify(lam2.subs(a, a_half))
print("lam2 at 1/2:", val, "<= 53/64?", val <= Rational(53,64))

# Prove gap > a^3/1000 for a in (0,1/2] by showing
# 2 / ((1+3a^2)(1+lam)) > 1/1000
# equivalent: (1+3a^2)(1+lam) < 2000
# They used < 7/2 which is much stronger.
# Verify max of (1+3a^2)(1+sqrt(lam2)) on (0,1/2]
from mpmath import mp, findroot
mp.dps = 50
def phi(x):
    x = mp.mpf(x)
    l2 = x**2 * (2 + 5*x**2 + x**4) / (1 + 3*x**2)
    return (1+3*x**2)*(1+mp.sqrt(l2))

# sample max
xs = [mp.mpf(i)/1000 for i in range(1,501)]
vals = [phi(x) for x in xs]
print("max phi on samples:", float(max(vals)), "at a=", float(xs[vals.index(max(vals))]))
print("7/2 =", 3.5)
assert max(vals) < mp.mpf('3.5')

# Self-concordance identity (1+3v^2)^3 - 9v^2 >= 0
v = symbols('v', real=True)
sc = simplify((1+3*v**2)**3 - 9*v**2)
print("SC poly:", sc, "nonneg?", Poly(sc.as_poly(v)).coeffs())
# expand: 1 + 9v^2 + 27v^4 + 27v^6 - 9v^2 = 1+27v^4+27v^6
print("SC simplified:", simplify(sc))

print("PASS F018")
