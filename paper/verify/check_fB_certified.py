"""Interval-certified blocks for f_B (B=24 and B=3) from the graph start, L=5,10,20."""
import mpmath as mp, sys
sys.path.insert(0, __file__.rsplit('/',1)[0])
from fB_lib import cycle_constants, p_formula, line_search
from certified_lib import *
mp.mp.dps = 120; iv.dps = 120

def run(Bnum, L):
    B = iv.mpf(Bnum)
    C = cycle_constants(); r = C['r']
    y0 = mp.mpf('1e-4')*r**(-L); x0 = C['alpha'] + p_formula(mp.mpf(Bnum))*y0
    # the start point itself: enclose the exact rational-free point by a tiny interval
    z0 = (iv.mpf([x0, x0]), iv.mpf([y0, y0]))
    def ndir(z):
        x, y = z; s = 1 - x - y; K = x*x + y*y + s*s; l = -(1 + B*y*y)/K
        return (x + l*x*x, y + (l + B)*y*y)
    def dphi(z, d, t):
        x, y = z; s = 1 - x - y; d1, d2 = d; d3 = -(d1 + d2)
        return -B*d2 - d1/(x + t*d1) - d2/(y + t*d2) - d3/(s + t*d3)
    def fval(z):
        x, y = z
        return -B*y - iv.log(x) - iv.log(y) - iv.log(1 - x - y)
    pls = lambda zm: line_search(zm[0], zm[1], mp.mpf(Bnum))[0]
    deltas, br, zL = certified_run(z0, ndir, dphi, fval, L, pls)
    sep = [lo(deltas[k+1]) - hi(deltas[k]) for k in range(L-1)]
    width = max(hi(d) - lo(d) for d in deltas)
    return all(s > 0 for s in sep), min(sep), width

for B in ['24', '3']:
    for L in [5, 10, 20]:
        # L steps give delta_0..delta_{L-1}; run L+1 steps to certify a block of length L
        ok2, ms2, w2 = run(B, L+1)
        print(f"B={B} block length L={L}: certified delta_0<...<delta_L : {ok2};  min certified gap={mp.nstr(ms2,4)}, max enclosure width={mp.nstr(w2,3)}")
