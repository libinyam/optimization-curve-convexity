# Verified proof

<!-- original fact F013 id be3a4ffd3a8c7ac2 -->

<!-- hyprover:body -->
Since \(f\) is convex and 1-smooth, \(g=f'\) is continuous, nondecreasing, and 1-Lipschitz. The function \(F\) is convex, \(F(0)=0\), and \(F'(y)=\gamma(y)=g(x_*+y)\). All decreases are nonnegative, and they are strictly positive at the indices used below because the assumed gradient values are nonzero.

First consider the recurrence. In the exact version,
\[
t_k=-s_k-h\gamma(-s_k)=(ha-1)s_k=ps_k,
\]
and
\[
s_{k+1}=t_k-h\gamma(t_k)=(1-hb)t_k=-qt_k.
\]
In the asymptotic version the same identities hold with \(a,b\) replaced by \(a+\varepsilon_k,b+\zeta_k\). Thus in either version
\[
t_k/s_k\to ha-1=p,\qquad s_{k+1}/s_k\to pq=R.
\]
The assumptions \(0<h<2\) and \(0<a,b\le1\), together with \(ha,hb>1\), give \(0<p,q<1\) and \(0<R<1\).

The constants \(A,B\) are strictly positive. Indeed, using \(a=(p+1)/h\) and \(b=(q+1)/h\),
\[
hA=1+p-p^2-qp^2\ge1+p-2p^2=(1-p)(1+2p)>0,
\]
because \(q<1\), and similarly
\[
hB/p^2=1+q-q^2-pq^2\ge1+q-2q^2=(1-q)(1+2q)>0.
\]

By definition of the decreases,
\[
\delta_{2k}=F(-s_k)-F(t_k),\qquad
\delta_{2k+1}=F(t_k)-F(-s_{k+1}).
\]
In the exact version these identities immediately give
\[
\delta_{2k}=\tfrac12(a-bp^2)s_k^2=\tfrac A2s_k^2,
\]
\[
\delta_{2k+1}=\tfrac12(bp^2-aq^2p^2)s_k^2=\tfrac B2s_k^2.
\]
In the asymptotic version, substitute the assumed expansions for \(F\) and the limits for \(t_k/s_k\) and \(s_{k+1}/s_k\). Since \(s_k,t_k\to0\) and all four errors tend to zero, the same formulas hold with \(A,B\) replaced by \(A+o(1),B+o(1)\). This proves the asserted asymptotic decrease formulas in both versions.

Because \(s_k\to0\), the signs of the sufficiently late comparisons are determined by these limits. At an even index,
\[
\delta_{2k}<\delta_{2k+1}
\quad\Longleftrightarrow\quad A<B
\]
in the exact version, and the same strict inequality determines the eventual behavior in the asymptotic version. At an odd index,
\[
\delta_{2k+1}<\delta_{2k+2}
\quad\Longleftrightarrow\quad B<R^2A
\]
in the exact version, and again the strict inequality determines the eventual behavior in the asymptotic version, since
\[
\frac{\delta_{2k+2}}{\delta_{2k+1}}
=\frac{(A+o(1))R^2s_k^2}{B+o(1)}\longrightarrow\frac{R^2A}{B}
\]
when the denominators are eventually positive; positivity follows from \(A,B>0\). The two strict inequalities \(A<B\) and \(B<R^2A\) cannot both hold because \(R^2<1\). This proves cases 1--3 and the assertion that only one parity can carry late violations.

If \(A=B\), then \(B>R^2A\), so odd violations are eventually absent and even violations are equality cases in the limiting comparison. If \(B=R^2A\), then \(A>B\), so even violations are eventually absent and odd violations are equality cases. In the exact version equality of the exact decrease formulas gives no strict violation on the equality parity. In the asymptotic version the sign is determined by the higher-order errors, which the hypotheses do not specify; consequently the equality parity may contribute finitely or infinitely many violations. This proves case 4. In cases 1 and 2 the relevant strict comparison gives infinitely many violations on one parity, while the opposite parity is eventually absent. In case 3 and in the exact equality cases there are no violations eventually. In every case the two strict comparisons on adjacent parities cannot both hold eventually, so consecutive violations occur only finitely often.

It remains to verify the example. The base gradient \(g_0\) is continuous, nondecreasing, and 1-Lipschitz; these are the standard properties of the verified C001 construction. Set \(r=pq=65/96\). The base orbit satisfies
\[
y_{2k}=-s_k,\qquad y_{2k+1}=t_k,\qquad s_k=r^k,\qquad t_k=ps_k,
\]
and the base function satisfies the exact orbit-point identities with \(a=1,b=8/9\). These are precisely the identities in the verified C001 fact.

On each modified interval \([t_{k+1},t_k]\), the redefinition agrees with \(by\) at both endpoints because \(\phi_k(0)=0\) and \(\phi_k(1)=1\). Both functions \(\phi_k\) are continuous and nondecreasing on \([0,1]\). For the odd choice,
\[
\phi_k'(u)=1+\tfrac14(-6u^2+6u-1),
\]
whose minimum is \(3/4\) and maximum is \(9/8\); the even choice has derivative \(1\). The slope of the modified gradient on such an interval is \(b\phi_k'(u)\). It is nonnegative and at most \(b(9/8)=1\).
The unmodified pieces have slopes \(1\) on the negative side and \(8/9\) on the positive side near zero. Hence the modified \(g\) is continuous, nondecreasing, and 1-Lipschitz across all piece boundaries. Integrating it therefore gives a convex 1-smooth function.

The orbit is unchanged because \(g(-s_k)\) and \(g(t_k)\) are unchanged. Moreover,
\[
\int_0^1\phi_k(u)\,du=\tfrac12
\]
for both choices: this is immediate for \(\phi_k(u)=u\), and for the odd choice the added polynomial \(u(1-u)(2u-1)\) has integral zero. Consequently, on every modified interval,
\[
\int_{t_{k+1}}^{t_k}g(y)\,dy
=bt_k^2(1-r)\int_0^1[r+(1-r)\phi_k(u)]\,du
=\frac b2(t_k^2-t_{k+1}^2).
\]
Telescoping from zero gives \(F(t_k)=bt_k^2/2\) for every \(k\); the negative-side identity is unmodified. Thus the exact orbit-point hypotheses hold.

Finally, for fixed \(u\in(0,1)\), the point \(y_k=t_k[r+(1-r)u]\) lies in the \(k\)-th modified interval and
\[
g(y_k)/y_k=b\frac{r+(1-r)\phi_k(u)}{r+(1-r)u}.
\]
For \(u=1/4\), the even value uses \(\phi_k(u)=1/4\), whereas the odd value uses
\[
\phi_k(u)=\frac14+\frac14\cdot\frac34\cdot\left(-\frac12\right)=\frac{29}{128}.
\]
These are distinct, so the ratio has different limits along the two parities and \(g'_+(0)\) does not exist. For the stated parameters one computes \(A=7/32\), \(B=2975/9216\), and \(A<B\). The exact classification therefore gives infinitely many even-index violations and no odd-index violations eventually. This completes the proof.

<!-- hyprover:end-body -->
