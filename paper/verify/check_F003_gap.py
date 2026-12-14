"""Audit of newton-concave-dimension F003 (1-D Hessian interpolation lemma).
Claim: phi(x)=int_0^x (x-t) g(t) dt, g = f * rho_delta, is compactly supported.
For x beyond supp g:  phi(x) = x*int_0^inf g - int_0^inf t g(t) dt.  Since g is even,
int_0^inf g = (1/2) int g = 0, but  int_0^inf t g = (1/2) int |t| g(t) dt, and the mollification
does NOT preserve int |t| f = 0.  We compute the resulting constant numerically."""
import mpmath as mp
mp.mp.dps = 30
A, eps, d = mp.mpf(1), mp.mpf('0.5'), mp.mpf(1)
K = A + eps
a = min(d/4, eps*d/(4*K))*mp.mpf('0.9')
b = a*K*(d-a)/(eps*d - K*a)
c = (eps*(b-a) - A*a)/(d-b)
print("a,b,c =", mp.nstr(a,8), mp.nstr(b,8), mp.nstr(c,8))
print("int f / 2           =", mp.nstr(A*a - eps*(b-a) + c*(d-b), 5))
print("int_0^inf t f       =", mp.nstr((A*a**2 - eps*(b**2-a**2) + c*(d**2-b**2))/2, 5))
delta = a/4
bump = lambda u: mp.exp(-1/(1-(u/delta)**2)) if abs(u) < delta else mp.mpf(0)
Cn = 1/mp.quad(bump, [-delta, 0, delta])
rho = lambda u: Cn*bump(u)
# int |t| (f*rho)(t) dt - int |t| f(t) dt  =  A * int_{|s|<delta} (E|s+U| - |s|) ds   (f=A on |s|<a)
E_abs = lambda s: mp.quad(lambda u: abs(s+u)*rho(u), [-delta, -s, delta] if abs(s) < delta else [-delta, delta])
corr = A*mp.quad(lambda s: E_abs(s) - abs(s), [-delta, 0, delta])
print("int |t| g - int |t| f =", mp.nstr(corr, 8), " (nonzero)")
print("=> phi(x) = -(1/2)*that =", mp.nstr(-corr/2, 8), "for every |x| >= d+delta: phi is constant, NOT zero, outside the support of g")
print("   (phi' is compactly supported; phi'' = g is unaffected.)")
