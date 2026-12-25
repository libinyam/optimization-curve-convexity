"""Exact symbolic verification

The independent research revision cancels each substituted building block
before combining, following check_fB_remaining.py. All tests are retained.

Exact symbolic verification (sympy) of the algebraic identities behind F021/F025:
closed-form Newton direction, the limiting 2-cycle on y=0, Psi_t=9-5sqrt3, X_x=2-sqrt3, Y_x=0,
Y_y=2+sqrt3, the first-order graph identities with the stated p(B), and A = r(B-B_*).

Exact arithmetic only.  Every quantity at the cycle points is a rational function of v and B, with
sqrt3 = (3v^2+3)/2.  An identity is checked by
  (1) putting the difference over a common denominator with sympy.cancel (never expanding the
      unreduced expression: sympy.expand on the unreduced jets is pathologically slow),
  (2) writing numerator and denominator as polynomials in v with coefficients in QQ[B],
  (3) reducing both modulo the minimal polynomial m(v) = 3v^4+6v^2-1 of v,
  (4) requiring the numerator remainder to be the zero polynomial and the denominator remainder
      not to be zero (so the evaluated expression is defined and equal to zero).
Since m is irreducible over QQ (checked below), QQ[v]/(m) is a field, so this is a decision
procedure, not a numerical test."""
import sys, time
import sympy as sp

t0_wall = time.time()
def log(*a):
    print(*a, flush=True)

t, x, y, B, v = sp.symbols('t x y B v')
s = 1 - x - y

# (0) closed-form Newton direction
g1 = -1/x + 1/s; g2 = -B - 1/y + 1/s
H = sp.Matrix([[1/x**2 + 1/s**2, 1/s**2], [1/s**2, 1/y**2 + 1/s**2]])
K = x**2 + y**2 + s**2; l = -(1 + B*y**2)/K
sig1 = x + l*x**2; sig2 = y + (l + B)*y**2; sig3 = s + l*s**2; rho = 1 + (l + B)*y
res = H*sp.Matrix([sig1, sig2]) + sp.Matrix([g1, g2])
log("Newton direction closed form exact (H sigma + grad == 0):", all(sp.cancel(e) == 0 for e in res),
    "; sigma1+sigma2+sigma3 == 0:", sp.cancel(sig1 + sig2 + sig3) == 0)

Psi = -B*sig2 - sig1/(x + t*sig1) - rho/(1 + t*rho) - sig3/(s + t*sig3)

m = sp.Poly(3*v**4 + 6*v**2 - 1, v, domain=sp.QQ)
log("m(v)=3v^4+6v^2-1 irreducible over QQ:", m.is_irreducible, "; m(v)=0:", sp.minimal_polynomial(sp.sqrt((2*sp.sqrt(3)-3)/3), v) == 3*v**4 + 6*v**2 - 1)

s3 = (3*v**2 + 3)/2
al, be, r, lam, t0 = (1 - v)/2, (1 + v)/2, 2 + s3, 2 - s3, 1 + s3
Bstar = sp.Rational(15, 4)*(s3 - 1)

def poly_vB(e):
    """e: rational expression; return (numerator, denominator) as Poly in v over QQ[B]."""
    e = sp.cancel(e)
    num, den = sp.fraction(sp.together(e))
    num = sp.expand(num); den = sp.expand(den)
    return sp.Poly(num, v, domain=sp.QQ[B]), sp.Poly(den, v, domain=sp.QQ[B])

results = []
def check(label, expr):
    t1 = time.time()
    num, den = poly_vB(expr)
    rn = num.rem(m); rd = den.rem(m)
    ok = rn.is_zero and not rd.is_zero
    results.append((label, ok))
    log(f"{'PASS' if ok else 'FAIL'}  {label}   [num remainder = {rn.as_expr()}, den remainder = {rd.as_expr()}]  ({time.time()-t1:.2f}s)")
    return ok

sub_a = {t: t0, x: al, y: 0}; sub_b = {t: t0, x: be, y: 0}
Pt, Px, Py = sp.diff(Psi, t), sp.diff(Psi, x), sp.diff(Psi, y)
check("Psi(t0,alpha,0) = 0", Psi.subs(sub_a))
check("Psi(t0,beta,0) = 0", Psi.subs(sub_b))
check("Psi_t(alpha,0) = 9-5sqrt3", Pt.subs(sub_a) - (9 - 5*s3))
check("Psi_t(beta,0) = 9-5sqrt3", Pt.subs(sub_b) - (9 - 5*s3))

def jets(sub):
    def at(expr):
        return sp.cancel(expr.subs(sub))

    Pt0 = at(Pt)
    Tx, Ty = sp.cancel(-at(Px)/Pt0), sp.cancel(-at(Py)/Pt0)
    S1, S2, R0 = at(sig1), at(sig2), at(rho)
    X0 = sp.cancel(sub[x] + t0*S1)
    Xx = sp.cancel(1 + Tx*S1 + t0*at(sp.diff(sig1, x)))
    Xy = sp.cancel(Ty*S1 + t0*at(sp.diff(sig1, y)))
    Yx = sp.cancel(Tx*S2 + t0*at(sp.diff(sig2, x)))
    Yy = sp.cancel(1 + Ty*S2 + t0*at(sp.diff(sig2, y)))
    W0, s0 = sp.cancel(1 - X0), 1 - sub[x]
    rx, ry = at(sp.diff(rho, x)), at(sp.diff(rho, y))
    Dx = sp.cancel(B*Yx + Xx/X0 - (Xx + Yx)/W0 - 1/sub[x] + 1/s0
                   + (Tx*R0 + t0*rx)/(1 + t0*R0))
    Dy = sp.cancel(B*(Yy - 1) + Xy/X0 - (Xy + Yy)/W0 + 1/s0
                   + (Ty*R0 + t0*ry)/(1 + t0*R0))
    return dict(X0=X0, Xx=Xx, Xy=Xy, Yx=Yx, Yy=Yy, Dx=Dx, Dy=Dy, R0=R0)

Ja, Jb = jets(sub_a), jets(sub_b)
check("X(alpha,0) = beta", Ja['X0'] - be)
check("X(beta,0) = alpha", Jb['X0'] - al)
check("rho(alpha,0) = 1", Ja['R0'] - 1)
check("rho(beta,0) = 1", Jb['R0'] - 1)
check("X_x(alpha,0) = 2-sqrt3", Ja['Xx'] - lam)
check("X_x(beta,0) = 2-sqrt3", Jb['Xx'] - lam)
check("Y_x(alpha,0) = 0", Ja['Yx'])
check("Y_x(beta,0) = 0", Jb['Yx'])
check("Y_y(alpha,0) = 2+sqrt3", Ja['Yy'] - r)
check("Y_y(beta,0) = 2+sqrt3", Jb['Yy'] - r)

p = -sp.Rational(1, 2) + (sp.Rational(9, 8) + (3 - 4*B)/24*s3)*v
q = -1 - p
log("p(B) used:", p)
check("graph identity X_y(alpha,0) + lam*p = r*q", Ja['Xy'] + lam*p - r*q)
check("graph identity X_y(beta,0) + lam*q = r*p", Jb['Xy'] + lam*q - r*p)
check("A(alpha) = Delta_y(alpha,0) + p*Delta_x(alpha,0) = r(B-B_*)", Ja['Dy'] + Ja['Dx']*p - r*(B - Bstar))
check("A(beta)  = Delta_y(beta,0) + q*Delta_x(beta,0) = r(B-B_*)", Jb['Dy'] + Jb['Dx']*q - r*(B - Bstar))

# limiting decrease Delta(alpha,0) = log( X(1-X) / (x s) ) + log(1+t0) = log r
check("beta(1-beta) = alpha(1-alpha)  (so the log ratio is 0)", be*(1 - be) - al*(1 - al))
check("1 + t0 = r", 1 + t0 - r)

# sanity: the checker must reject a false identity
bad = check("(negative control, expected FAIL) X_x(alpha,0) = 2+sqrt3", Ja['Xx'] - r)

n_fail = sum(1 for lab, ok in results if not ok and not lab.startswith("(negative"))
log(f"\nSummary: {len(results)-1} identities checked, {n_fail} failed; negative control rejected: {not bad}")
log(f"total time {time.time()-t0_wall:.1f}s")
sys.exit(0 if n_fail == 0 and not bad else 1)
