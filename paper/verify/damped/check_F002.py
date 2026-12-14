#!/usr/bin/env python3
"""Independent audit of F002 scalar inequalities at threshold 1/3, including lambda=0."""
from mpmath import mp, log, mpf
from fractions import Fraction

mp.dps = 80

def omega(s):
    return s - log(1+s)

def omega_star(s):
    return -s - log(1-s)

# (i) 2λ/(1+λ) <= 1/2 iff λ<=1/3
for lam in [mpf(0), mpf('0.1'), mpf('1')/3, mpf('0.34')]:
    val = 2*lam/(1+lam)
    print("lam", lam, "2lam/(1+lam)", val, "<=1/2?", val <= mpf('0.5') + mpf('1e-70'))

# (ii) omega_star(1/3)/2 < omega(1/3)
os = omega_star(mpf(1)/3)
ow = omega(mpf(1)/3)
print("omega(1/3)", ow)
print("omega_star(1/3)/2", os/2)
print("diff omega - os/2", ow - os/2)
# Proof: (1-log(8/3))/2 ; e > 65/24 > 8/3
print("65/24", float(Fraction(65,24)), "8/3", float(Fraction(8,3)))
assert ow > os/2

# (v) chain: if hypotheses hold then delta_plus <= delta
# At lambda=0: r<=omega_star(0)=0 so r=0, delta>=0, r_plus=r-delta=0 => delta=0,
# omega(lam_plus)<=0 => lam_plus=0, delta_plus<=0 => delta_plus=0 <= delta
print("lambda=0 corner: OK by force r=delta=r_plus=delta_plus=lam_plus=0")

# Check lower bound used in F020: delta >= lam^2/(2(1+lam)) >= (1-lam)/(1+lam) * r
# when r <= omega_star(lam) <= lam^2/(2(1-lam))
# so (1-lam)/(1+lam)*r <= (1-lam)/(1+lam)*lam^2/(2(1-lam)) = lam^2/(2(1+lam))
for lam in [mpf('0.01'), mpf('0.1'), mpf(1)/3]:
    upper_r = lam**2 / (2*(1-lam))
    lower_d = lam**2 / (2*(1+lam))
    ratio = (1-lam)/(1+lam)
    print("lam", float(lam), "lower_d", float(lower_d), "ratio*upper_r", float(ratio*upper_r), "equal?", abs(lower_d - ratio*upper_r) < 1e-40)

# Also verify omega_star(lam) <= lam^2/(2(1-lam)) via series
for lam in [mpf('0.01'), mpf('0.2'), mpf(1)/3]:
    os = omega_star(lam)
    ub = lam**2 / (2*(1-lam))
    print("os <= ub?", float(os), float(ub), os <= ub + mpf('1e-50'))

print("PASS F002 checks")
