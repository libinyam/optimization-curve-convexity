"""Exact check of the remaining F021/F025 identities not yet recorded as PASS.
Same decision procedure as check_fB_symbolic.py: cancel, Poly rem modulo m(v)=3v^4+6v^2-1.
Cancel building blocks separately before combining, to avoid the 200-300s cancel of
unreduced jet expressions.
"""
import sys, time
import sympy as sp

t_wall = time.time()
def log(*a):
    print(*a, flush=True)

t, x, y, B, v = sp.symbols('t x y B v')
s = 1 - x - y
K = x**2 + y**2 + s**2
ell = -(1 + B*y**2)/K
sig1 = x + ell*x**2
sig2 = y + (ell + B)*y**2
sig3 = s + ell*s**2
rho = 1 + (ell + B)*y
Psi = -B*sig2 - sig1/(x + t*sig1) - rho/(1 + t*rho) - sig3/(s + t*sig3)

m = sp.Poly(3*v**4 + 6*v**2 - 1, v, domain=sp.QQ)
s3 = (3*v**2 + 3)/2
al, be = (1 - v)/2, (1 + v)/2
r, lam, t0 = 2 + s3, 2 - s3, 1 + s3
Bstar = sp.Rational(15, 4)*(s3 - 1)
p = -sp.Rational(1, 2) + (sp.Rational(9, 8) + (3 - 4*B)/24*s3)*v
q = -1 - p

def cancel_sub(expr, sub):
    """Substitute then cancel; avoids expanding unreduced jets."""
    return sp.cancel(expr.subs(sub))

def poly_vB(e):
    e = sp.cancel(e)
    num, den = sp.fraction(sp.together(e))
    return (sp.Poly(sp.expand(num), v, domain=sp.QQ[B]),
            sp.Poly(sp.expand(den), v, domain=sp.QQ[B]))

results = []
def check(label, expr):
    t1 = time.time()
    num, den = poly_vB(expr)
    rn, rd = num.rem(m), den.rem(m)
    ok = rn.is_zero and not rd.is_zero
    results.append((label, ok, rn.as_expr(), rd.as_expr()))
    log(f"{'PASS' if ok else 'FAIL'}  {label}   "
        f"[num rem = {rn.as_expr()}, den rem = {rd.as_expr()}]  "
        f"({time.time()-t1:.2f}s)")
    return ok

Pt, Px, Py = sp.diff(Psi, t), sp.diff(Psi, x), sp.diff(Psi, y)

def jets(sub, tag):
    t1 = time.time()
    Pt_s = cancel_sub(Pt, sub)
    Px_s = cancel_sub(Px, sub)
    Py_s = cancel_sub(Py, sub)
    Tx = sp.cancel(-Px_s / Pt_s)
    Ty = sp.cancel(-Py_s / Pt_s)
    S1 = cancel_sub(sig1, sub)
    S2 = cancel_sub(sig2, sub)
    R0 = cancel_sub(rho, sub)
    dsig1_x = cancel_sub(sp.diff(sig1, x), sub)
    dsig1_y = cancel_sub(sp.diff(sig1, y), sub)
    dsig2_x = cancel_sub(sp.diff(sig2, x), sub)
    dsig2_y = cancel_sub(sp.diff(sig2, y), sub)
    drho_x = cancel_sub(sp.diff(rho, x), sub)
    drho_y = cancel_sub(sp.diff(rho, y), sub)
    X0 = sp.cancel(sub[x] + t0*S1)
    Xx = sp.cancel(1 + Tx*S1 + t0*dsig1_x)
    Xy = sp.cancel(Ty*S1 + t0*dsig1_y)
    Yx = sp.cancel(Tx*S2 + t0*dsig2_x)
    Yy = sp.cancel(1 + Ty*S2 + t0*dsig2_y)
    W0 = sp.cancel(1 - X0)
    s0 = 1 - sub[x]
    Dx = sp.cancel(B*Yx + Xx/X0 - (Xx + Yx)/W0 - 1/sub[x] + 1/s0
                   + (Tx*R0 + t0*drho_x)/(1 + t0*R0))
    Dy = sp.cancel(B*(Yy - 1) + Xy/X0 - (Xy + Yy)/W0 + 1/s0
                   + (Ty*R0 + t0*drho_y)/(1 + t0*R0))
    log(f"  jets({tag}) built in {time.time()-t1:.2f}s; "
        f"ops Xy={sp.count_ops(Xy)} Dx={sp.count_ops(Dx)} Dy={sp.count_ops(Dy)}")
    return dict(X0=X0, Xx=Xx, Xy=Xy, Yx=Yx, Yy=Yy, Dx=Dx, Dy=Dy, R0=R0, Tx=Tx, Ty=Ty)

sub_a = {t: t0, x: al, y: 0}
sub_b = {t: t0, x: be, y: 0}
log("Building jets at alpha...")
Ja = jets(sub_a, "alpha")
log("Building jets at beta...")
Jb = jets(sub_b, "beta")

# Remaining identities
check("graph identity X_y(beta,0) + lam*q = r*p",
      Jb['Xy'] + lam*q - r*p)
check("A(alpha) = Delta_y(alpha,0) + p*Delta_x(alpha,0) = r(B-B_*)",
      Ja['Dy'] + Ja['Dx']*p - r*(B - Bstar))
check("A(beta)  = Delta_y(beta,0) + q*Delta_x(beta,0) = r(B-B_*)",
      Jb['Dy'] + Jb['Dx']*q - r*(B - Bstar))
check("beta(1-beta) = alpha(1-alpha)", be*(1 - be) - al*(1 - al))
check("1 + t0 = r", 1 + t0 - r)

# Negative control must FAIL
bad = check("(negative control, expected FAIL) X_x(alpha,0) = 2+sqrt3",
            Ja['Xx'] - r)

n_fail = sum(1 for lab, ok, _, _ in results if not ok and not lab.startswith("(negative"))
log(f"\nSummary: {len(results)-1} remaining identities checked, {n_fail} failed; "
    f"negative control rejected: {not bad}")
log(f"total time {time.time()-t_wall:.1f}s")
sys.exit(0 if n_fail == 0 and not bad else 1)
