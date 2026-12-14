"""Rigorous (outward-rounded interval) exact-line-search Newton steps using mpmath.iv.
A step is certified by: (i) interval enclosure of z_k, (ii) a bracket [t-,t+] on which
phi'(t-) < 0 < phi'(t+) holds for EVERY point of the enclosure (phi' strictly increasing
because phi''>0), so the unique line minimizer lies in [t-,t+]; (iii) z_{k+1} in z_k + [t-,t+] d(z_k).
"""
import mpmath as mp
iv = mp.iv

def lo(a): return mp.mpf(a.a)
def hi(a): return mp.mpf(a.b)
def mid(a): return (mp.mpf(a.a) + mp.mpf(a.b))/2

def certified_run(z0, ndir, dphi_comps, fval, steps, point_line_search, h_rel=mp.mpf('1e-110')):
    """z0: tuple of iv intervals. ndir(z)->d (works on iv). dphi_comps(z,d,t) -> iv value of phi'(t).
    fval(z)-> iv f. point_line_search(zmid)-> float/mpf t*. Returns list of iv deltas, brackets."""
    z = z0; deltas = []; brackets = []
    for k in range(steps):
        d = ndir(z)
        zm = tuple(mid(c) for c in z)
        tstar = point_line_search(zm)
        h = max(h_rel*abs(tstar), mp.mpf(10)**(-(mp.mp.dps-8)))
        while True:
            tl, tu = iv.mpf(tstar - h), iv.mpf(tstar + h)
            gl, gu = dphi_comps(z, d, tl), dphi_comps(z, d, tu)
            if hi(gl) < 0 and lo(gu) > 0: break
            h *= 10
            if h > abs(tstar): raise RuntimeError("could not certify step %d" % k)
        T = iv.mpf([tstar - h, tstar + h])
        znew = tuple(z[i] + T*d[i] for i in range(len(z)))
        deltas.append(fval(z) - fval(znew)); brackets.append((tstar - h, tstar + h))
        z = znew
    return deltas, brackets, z
