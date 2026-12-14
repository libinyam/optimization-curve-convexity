"""Audit of newton-concave-dimension F021 (B=24) and F025 (all B > B_*)."""
import mpmath as mp, random, sys
sys.path.insert(0, __file__.rsplit('/',1)[0])
from fB_lib import *

mp.mp.dps = 80
C = cycle_constants()
al, be, r, lam, t0, Bs = C['alpha'], C['beta'], C['r'], C['lam'], C['t0'], C['Bstar']
print("B_* =", mp.nstr(Bs, 20))

# 0. closed-form Newton direction vs direct solve
random.seed(1)
err = 0
for _ in range(200):
    x = mp.mpf(random.random()); y = mp.mpf(random.random())*(1-x)
    B = mp.mpf(random.uniform(-5, 30))
    a = newton_dir(x, y, B); b = newton_dir_direct(x, y, B)
    err = max(err, abs(a[0]-b[0])/(1+abs(b[0])), abs(a[1]-b[1])/(1+abs(b[1])))
print("max rel err closed-form Newton direction vs direct solve:", mp.nstr(err, 5))

# 1. limiting two-cycle on y=0 (smooth extension): Psi(t0, alpha, 0) = 0 etc.
def Psi(t, x, y, B):
    s = 1-x-y; K = x*x+y*y+s*s; l = -(1+B*y*y)/K
    s1 = x + l*x*x; s2 = y + (l+B)*y*y; s3_ = s + l*s*s; rho = 1 + (l+B)*y
    return -B*s2 - s1/(x+t*s1) - rho/(1+t*rho) - s3_/(s+t*s3_)
def Tfun(x, y, B):
    return mp.findroot(lambda t: Psi(t, x, y, B), t0)
def XYD(x, y, B):
    T = Tfun(x, y, B); s = 1-x-y; K = x*x+y*y+s*s; l = -(1+B*y*y)/K
    s1 = x + l*x*x; s2 = y + (l+B)*y*y; rho = 1 + (l+B)*y
    X = x + T*s1; Y = y + T*s2
    Dl = B*(Y-y) + mp.log(X*(1-X-Y)/(x*s)) + mp.log(1+T*rho)
    return X, Y, Dl
for B in [mp.mpf(24), mp.mpf(5), Bs, mp.mpf(1), mp.mpf(0)]:
    Ta = Tfun(al, 0, B); Xa, Ya, Da = XYD(al, 0, B); Xb, Yb, Db = XYD(be, 0, B)
    Pt = mp.diff(lambda t: Psi(t, al, 0, B), t0)
    print(f"B={mp.nstr(B,8)}: T(alpha,0)-t0={mp.nstr(Ta-t0,3)}, X(alpha,0)-beta={mp.nstr(Xa-be,3)}, "
          f"X(beta,0)-alpha={mp.nstr(Xb-al,3)}, Delta-log r={mp.nstr(Da-mp.log(r),3)},{mp.nstr(Db-mp.log(r),3)}, "
          f"Psi_t-(9-5sqrt3)={mp.nstr(Pt-(9-5*mp.sqrt(3)),3)}")

# 2. first-order graph identities and A = r(B-B_*), by high-precision numerical differentiation
print("\nB | p(formula) | p(from X_y) | X_x-lam | Y_y-r | A(numeric) | r(B-B*) ")
for B in [mp.mpf(24), mp.mpf(10), mp.mpf(3), Bs, mp.mpf(2), mp.mpf(0), mp.mpf(-1)]:
    Xy = lambda x0: mp.diff(lambda yy: XYD(x0, yy, B)[0], 0)
    Xx = mp.diff(lambda xx: XYD(xx, 0, B)[0], al)
    Yy = mp.diff(lambda yy: XYD(al, yy, B)[1], 0)
    Xya, Xyb = Xy(al), Xy(be)
    p_num = (r*Xyb + lam*Xya)/(r**2 - lam**2)
    p_f = p_formula(B); q_f = -1 - p_f
    Dx_a = mp.diff(lambda xx: XYD(xx, 0, B)[2], al)
    Dy_a = mp.diff(lambda yy: XYD(al, yy, B)[2], 0)
    Dx_b = mp.diff(lambda xx: XYD(xx, 0, B)[2], be)
    Dy_b = mp.diff(lambda yy: XYD(be, yy, B)[2], 0)
    A_a = Dy_a + Dx_a*p_f; A_b = Dy_b + Dx_b*q_f
    # graph identities residuals
    g1 = Xya + lam*p_f - r*q_f; g2 = Xyb + lam*q_f - r*p_f
    print(mp.nstr(B,8), mp.nstr(p_f,15), mp.nstr(p_num,15), mp.nstr(Xx-lam,3), mp.nstr(Yy-r,3),
          mp.nstr(A_a,15), mp.nstr(A_b,15), mp.nstr(r*(B-Bs),15), " graph-resid", mp.nstr(g1,3), mp.nstr(g2,3))

# 3. long blocks from the graph start (alpha + p y0, y0)
print("\nLong blocks from z0=(alpha+p*y0, y0); y0 = 1e-4 * r^(-L)")
results = {}
for B in [mp.mpf(24), mp.mpf(10), mp.mpf(5), mp.mpf(3), mp.mpf('2.8')]:
    for L in [5, 10, 20]:
        y0 = mp.mpf('1e-4')*r**(-L)
        x0 = al + p_formula(B)*y0
        pts, ts = trajectory(x0, y0, B, L+1)
        ds = decreases(pts, B)
        diffs = [ds[k+1]-ds[k] for k in range(L)]
        ok = all(dd > 0 for dd in diffs)
        lams = [decrement(*pts[k], B) for k in range(L+1)]
        results[(float(B), L)] = ok
        print(f"B={mp.nstr(B,4):>4} L={L:2d}: strictly increasing delta_0..delta_L: {ok};"
              f" min diff={mp.nstr(min(diffs),4)}, delta_0={mp.nstr(ds[0],12)}, delta_L={mp.nstr(ds[L],12)},"
              f" y_L={mp.nstr(pts[L][1],3)}, lambda range=[{mp.nstr(min(lams),5)},{mp.nstr(max(lams),5)}]")
# also: what happens after the block (B=24, L=10): continue to tail
B = mp.mpf(24); L = 10; y0 = mp.mpf('1e-4')*r**(-L); x0 = al + p_formula(B)*y0
pts, ts = trajectory(x0, y0, B, 40); ds = decreases(pts, B)
print("\nB=24,L=10 continued 40 steps: longest block", block_length(ds),
      "; first k with lambda_k<=1/4:", next((k for k in range(41) if decrement(*pts[k], B) <= 0.25), None))
print("delta sequence:", [mp.nstr(d, 6) for d in ds[:20]])
