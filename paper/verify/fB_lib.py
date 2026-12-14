"""Exact-line-search Newton on the simplex barrier
    f_B(x,y) = -B*y - log x - log y - log(1-x-y),   D = open unit simplex.
Works with mpmath mpf (high precision) or python floats.
"""
import mpmath as mp

def f(x, y, B, log=mp.log):
    return -B*y - log(x) - log(y) - log(1-x-y)

def newton_dir(x, y, B):
    s = 1 - x - y
    K = x*x + y*y + s*s
    l = -(1 + B*y*y)/K
    return x + l*x*x, y + (l + B)*y*y

def newton_dir_direct(x, y, B):
    # direct solve H d = -g  (sanity check of closed form)
    s = 1 - x - y
    g1 = -1/x + 1/s
    g2 = -B - 1/y + 1/s
    h11 = 1/x**2 + 1/s**2; h12 = 1/s**2; h22 = 1/y**2 + 1/s**2
    det = h11*h22 - h12*h12
    d1 = -( h22*g1 - h12*g2)/det
    d2 = -(-h12*g1 + h11*g2)/det
    return d1, d2

def decrement(x, y, B):
    d1, d2 = newton_dir(x, y, B)
    s = 1 - x - y
    q = d1*d1/x**2 + d2*d2/y**2 + (d1+d2)**2/s**2
    return q**0.5 if isinstance(q, float) else mp.sqrt(q)

def line_search(x, y, B, tol=None):
    """returns t* (unique zero of phi') by safeguarded Newton/bisection."""
    d1, d2 = newton_dir(x, y, B)
    s = 1 - x - y
    d3 = -(d1 + d2)
    comps = [(x, d1), (y, d2), (s, d3)]
    tmax = min([-c/dc for c, dc in comps if dc < 0])
    def dphi(t):
        return -B*d2 - sum(dc/(c + t*dc) for c, dc in comps)
    def ddphi(t):
        return sum((dc/(c + t*dc))**2 for c, dc in comps)
    lo, hi = 0*x, tmax
    t = tmax/2
    if tol is None:
        tol = 1e-15 if isinstance(x, float) else mp.mpf(10)**(-(mp.mp.dps - 8))
    for _ in range(2000):
        v = dphi(t)
        if v > 0: hi = t
        else: lo = t
        tn = t - v/ddphi(t)
        if not (lo < tn < hi):
            tn = (lo + hi)/2
        if abs(tn - t) <= tol*(1 + abs(t)):
            t = tn; break
        t = tn
    return t, (d1, d2), tmax

def step(x, y, B):
    t, (d1, d2), tmax = line_search(x, y, B)
    return x + t*d1, y + t*d2, t

def trajectory(x, y, B, n, stop=None):
    """stops early once the Newton decrement is below stop (default 1e-12 float / 1e-35 mp)."""
    if stop is None:
        stop = 1e-12 if isinstance(x, float) else mp.mpf('1e-35')
    pts = [(x, y)]; ts = []
    for _ in range(n):
        if decrement(x, y, B) < stop: break
        x, y, t = step(x, y, B)
        pts.append((x, y)); ts.append(t)
    return pts, ts

def decreases(pts, B, log=mp.log):
    return [f(*pts[k], B, log=log) - f(*pts[k+1], B, log=log) for k in range(len(pts)-1)]

def cycle_constants():
    s3 = mp.sqrt(3)
    v = mp.sqrt((2*s3 - 3)/3)
    return dict(v=v, alpha=(1-v)/2, beta=(1+v)/2, r=2+s3, lam=2-s3, t0=1+s3,
                Bstar=mp.mpf(15)/4*(s3-1))

def p_formula(B):
    c = cycle_constants(); s3 = mp.sqrt(3)
    return -mp.mpf(1)/2 + (mp.mpf(9)/8 + (3-4*B)/24*s3)*c['v']

def block_length(ds):
    """longest run of strict increases delta_n<...<delta_{n+L}; returns (L, n)."""
    best = (0, None); cur = 0
    for k in range(1, len(ds)):
        cur = cur + 1 if ds[k] > ds[k-1] else 0
        if cur > best[0]: best = (cur, k - cur)
    return best
