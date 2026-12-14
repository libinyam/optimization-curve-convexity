"""Exploratory (NOT a proof): longest consecutive concave block for f_B over many random
starts, for B below / at / above B_* = (15/4)(sqrt3-1) ~ 2.745. Double precision first,
then every reported block is re-checked at 50 digits with mpmath."""
import math, random, sys
import mpmath as mp
sys.path.insert(0, __file__.rsplit('/',1)[0])
from fB_lib import trajectory, decreases, block_length
random.seed(2026)
FAIL = [0]
NSTART, NSTEP = 3000, 60
def run_float(x, y, B):
    pts, _ = trajectory(x, y, B, NSTEP)
    ds = decreases(pts, B, log=math.log)
    # stop when decreases are below roundoff
    cut = next((k for k, d in enumerate(ds) if abs(d) < 1e-9), len(ds))
    return ds[:cut]
mp.mp.dps = 50
for B in [-2.0, 0.0, 1.0, 2.0, 2.5, 2.7, 2.745, 2.8, 3.0, 5.0, 24.0]:
    best = (0, None, None)
    for i in range(NSTART):
        if i % 2 == 0:   # near the face y=0 (where the long blocks live for B>B_*)
            y = 10**random.uniform(-12, -1); x = random.uniform(0.01, 0.99)*(1-y)
        else:            # uniform in the simplex
            u, v = random.random(), random.random()
            if u + v > 1: u, v = 1-u, 1-v
            x, y = u, v
            if min(x, y, 1-x-y) < 1e-6: continue
        try:
            ds = run_float(x, y, B)
        except Exception as e:
            FAIL[0] += 1
            continue
        Lb, n = block_length(ds)
        if Lb > best[0]: best = (Lb, n, (x, y))
    # high-precision recheck of the best start
    Lb, n, z = best
    if z is not None:
        pts, _ = trajectory(mp.mpf(z[0]), mp.mpf(z[1]), mp.mpf(B), NSTEP)
        ds = decreases(pts, mp.mpf(B))
        cut = next((k for k, d in enumerate(ds) if abs(d) < mp.mpf('1e-40')), len(ds))
        Lhp = block_length(ds[:cut])
    else:
        Lhp = None
    print(f"[exceptions so far {FAIL[0]}] B={B:7.3f}: longest block found (double) L={Lb} at n={n} from z0={z};  50-digit recheck: {Lhp}")
