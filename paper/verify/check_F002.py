"""Audit of newton-concave F002: f(x)=sum_i (a_i x_i - log x_i) on (0,inf)^3,
a=(1600,1/25000,32), z0=(17/10000,3/4,23/500).  Interval-certified recomputation of
t_0,t_1,t_2 and delta_0,delta_1,delta_2, compared with the claimed brackets/enclosures."""
import mpmath as mp, sys
sys.path.insert(0, __file__.rsplit('/',1)[0])
from certified_lib import *
mp.mp.dps = 80; iv.dps = 80
a_ex = [mp.mpf(1600), mp.mpf(1)/25000, mp.mpf(32)]
a = [iv.mpf(1600), iv.mpf(1)/iv.mpf(25000), iv.mpf(32)]
z0 = (iv.mpf(17)/iv.mpf(10000), iv.mpf(3)/iv.mpf(4), iv.mpf(23)/iv.mpf(500))
def ndir(z): return tuple(z[i] - a[i]*z[i]*z[i] for i in range(3))
def dphi(z, d, t): return sum(d[i]*(a[i] - 1/(z[i] + t*d[i])) for i in range(3))
def fval(z): return sum(a[i]*z[i] - iv.log(z[i]) for i in range(3))
def pls(zm):
    d = [zm[i] - a_ex[i]*zm[i]**2 for i in range(3)]
    g = lambda t: sum(d[i]*(a_ex[i] - 1/(zm[i] + t*d[i])) for i in range(3))
    neg = [-zm[i]/d[i] for i in range(3) if d[i] < 0]
    if neg:
        hi_ = min(neg)*(1 - mp.mpf('1e-30'))
    else:
        hi_ = mp.mpf(1)
        while g(hi_) <= 0: hi_ *= 2
    lo_ = mp.mpf(0)
    for _ in range(400):
        m = (lo_ + hi_)/2
        if g(m) > 0: hi_ = m
        else: lo_ = m
    return (lo_ + hi_)/2
deltas, br, z3 = certified_run(z0, ndir, dphi, fval, 6, pls)
claimed_t = [(mp.mpf('0.399767631556'), mp.mpf('0.399767631557')), (mp.mpf('2.973192'), mp.mpf('2.973193')), (mp.mpf('2.50268'), mp.mpf('2.50270'))]
claimed_d = [(mp.mpf('1.11173337'), mp.mpf('1.11173338')), (mp.mpf('1.19718056'), mp.mpf('1.19718175')), (mp.mpf('1.28611926'), mp.mpf('1.28615442'))]
for k in range(3):
    tin = claimed_t[k][0] <= br[k][0] and br[k][1] <= claimed_t[k][1]
    din = claimed_d[k][0] <= lo(deltas[k]) and hi(deltas[k]) <= claimed_d[k][1]
    print(f"k={k}: t_k in [{mp.nstr(br[k][0],25)}, {mp.nstr(br[k][1],25)}] (inside claimed bracket: {tin});"
          f" delta_k in [{mp.nstr(lo(deltas[k]),20)}, {mp.nstr(hi(deltas[k]),20)}] (inside claimed enclosure: {din})")
print("certified delta_0<delta_1<delta_2:", hi(deltas[0]) < lo(deltas[1]) and hi(deltas[1]) < lo(deltas[2]))
print("later decreases delta_3..delta_5:", [mp.nstr(mid(d), 10) for d in deltas[3:]])
# affine-invariance remark: u_i = a_i x_i maps f to sum(u_i - log u_i) + const
u0 = [a_ex[i]*mp.mpf(v) for i, v in enumerate(['0.0017', '0.75', '0.046'])]
print("equivalent start for sum(u_i - log u_i):", [mp.nstr(u, 10) for u in u0])
