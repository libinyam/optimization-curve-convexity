"""Audit of newton-tail F010 (tail convexity for lambda_N <= 1/4)."""
import mpmath as mp, sympy as sp, random, math, sys
sys.path.insert(0, __file__.rsplit('/',1)[0])
mp.mp.dps = 50
lam = sp.symbols('lambda'); xx = sp.symbols('x')
p = 4*lam**4 - 16*lam**3 + 17*lam**2 - 14*lam + 3
print("[exact] (3-2l)(1-l)^2(1-2l)-6l^2 - p =", sp.expand((3-2*lam)*(1-lam)**2*(1-2*lam) - 6*lam**2 - p))
print("[exact] p(1/4-x) =", sp.expand(p.subs(lam, sp.Rational(1,4)-xx)))
print("[exact] p(1/4) =", p.subs(lam, sp.Rational(1,4)), " p'(1/4) =", sp.diff(p, lam).subs(lam, sp.Rational(1,4)))
print("[exact] real roots of p:", [sp.N(rt, 12) for rt in sp.real_roots(sp.Poly(p, lam))])

om  = lambda t: t - mp.log(1+t)
oms = lambda s: -s - mp.log(1-s)
q   = lambda l: (l/(1-l))**2
R   = lambda l: oms(q(l))
# (a) dense high-precision grid on (0,1/4]
N = 20000
worst = min((om(l) - 2*R(l))/l**2 for l in (mp.mpf(k)/(4*N) for k in range(1, N+1)))
print(f"[grid N={N}] min over (0,1/4] of (omega(l)-2R(l))/l^2 = {mp.nstr(worst, 12)} (>0 required)")
# (b) rigorous interval sweep on [1e-3, 1/4] using monotonicity of omega and R
iv = mp.iv; iv.dps = 40
a = mp.mpf('1e-3'); ok = True; nint = 0; h = mp.mpf('1e-4')
while a < mp.mpf(1)/4:
    b = min(a + h, mp.mpf(1)/4)
    A = iv.mpf(a); Bb = iv.mpf(b)
    lower_om = A - iv.log(1 + A)                 # omega increasing
    qb = (Bb/(1-Bb))**2; upper_2R = 2*(-qb - iv.log(1 - qb))   # R increasing on [0,1/2)
    if not (mp.mpf(lower_om.a) > mp.mpf(upper_2R.b)): ok = False; print("interval fail at", a, b)
    a = b; nint += 1
print(f"[interval] 2R(l) < omega(l) certified on [1e-3,1/4] with {nint} subintervals: {ok};"
      " on [0,1e-3] the exact polynomial reduction applies")
# (c) invariance step
print("[invariance] R(1/4) =", mp.nstr(R(mp.mpf(1)/4), 15), " omega(1/4) =", mp.nstr(om(mp.mpf(1)/4), 15),
      " 1/72 =", mp.nstr(mp.mpf(1)/72, 10), " 1/40 =", 1/40)
# (d) how far does the scalar inequality 2R<=omega actually hold? (not needed, informative)
lstar = mp.findroot(lambda l: om(l) - 2*R(l), 0.3)
print("[info] 2R(l)=omega(l) first crossing at l =", mp.nstr(lstar, 12), "; largest l with R(l)<=omega(l) (invariance argument):",
      mp.nstr(mp.findroot(lambda l: om(l) - R(l), 0.33), 12))

# (e) the 2D separable example f(x,y)=x-log x+y-log y from (2,0.1)
def traj_sep(z, n):
    pts = [list(map(mp.mpf, z))]; ts = []
    for _ in range(n):
        x = pts[-1]; d = [xi - xi*xi for xi in x]
        lamk = mp.sqrt(sum((di/xi)**2 for di, xi in zip(d, x)))
        if lamk < mp.mpf('1e-30'): break
        g = lambda t: sum(di*(1 - 1/(xi + t*di)) for di, xi in zip(d, x))
        neg = [-xi/di for di, xi in zip(d, x) if di < 0]
        hi = min(neg)*(1 - mp.mpf('1e-40')) if neg else mp.mpf(4)
        while not neg and g(hi) <= 0: hi *= 2
        lo = mp.mpf(0)
        for _ in range(250):
            m = (lo + hi)/2
            if g(m) > 0: hi = m
            else: lo = m
        t = (lo + hi)/2; ts.append(t)
        pts.append([xi + t*di for xi, di in zip(x, d)])
    return pts, ts
F = lambda z: sum(zi - mp.log(zi) for zi in z)
lamf = lambda z: mp.sqrt(sum((1 - zi)**2 for zi in z))   # d_i/x_i = 1 - x_i
pts, ts = traj_sep((2, mp.mpf(1)/10), 12)
ds = [F(pts[k]) - F(pts[k+1]) for k in range(len(pts)-1)]
print("\n[2D example] f=x-log x+y-log y, z0=(2,0.1)")
for k in range(min(8, len(ds))):
    print(f"  k={k}: lambda_k={mp.nstr(lamf(pts[k]),10)}  t_k={mp.nstr(ts[k],10)}  delta_k={mp.nstr(ds[k],12)}")
fails = [k for k in range(len(ds)-1) if ds[k+1] > ds[k]]
N0 = next(k for k in range(len(pts)) if lamf(pts[k]) <= 0.25)
print("  indices k with delta_{k+1}>delta_k:", fails, "; first N with lambda_N<=1/4:", N0,
      "; tail monotone from N:", all(ds[k+1] <= ds[k] for k in range(N0, len(ds)-1)))

# (f) randomized stress test of the tail theorem on closed self-concordant functions
random.seed(7); viol = 0; tested = 0
from fB_lib import trajectory, decreases, decrement
for trial in range(400):
    B = mp.mpf(random.uniform(-10, 40))
    y = mp.mpf(10)**(-random.uniform(0, 8)); x = mp.mpf(random.uniform(0.01, 0.99))*(1-y)
    P, _ = trajectory(x, y, B, 40); Ds = decreases(P, B)
    lams = [decrement(*z, B) for z in P]
    for Nn in range(len(Ds)):
        if lams[Nn] <= 0.25:
            tested += 1
            if any(Ds[k+1] > Ds[k] for k in range(Nn, len(Ds)-1)): viol += 1
            break
for trial in range(400):
    dim = random.choice([2, 3, 4]); z = [mp.mpf(10)**random.uniform(-4, 2) for _ in range(dim)]
    P, _ = traj_sep(z, 40); Ds = [F(P[k]) - F(P[k+1]) for k in range(len(P)-1)]
    for Nn in range(len(Ds)):
        if lamf(P[Nn]) <= 0.25:
            tested += 1
            if any(Ds[k+1] > Ds[k] for k in range(Nn, len(Ds)-1)): viol += 1
            break
print(f"\n[stress] trajectories reaching lambda<=1/4: {tested}; tail-convexity violations: {viol}")
