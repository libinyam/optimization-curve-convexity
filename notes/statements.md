# Fact statements extracted from the research knowledge base

These are the recorded statements. Proofs live in `proofs/`. F001 and F019 are revoked and must not be used as premises. The published exact fractions in the F023 proof file are wrong; see `notes/F023-fraction-correction.md`.

## F001 · Finite one-dimensional GD-orbit interpolation by monotone 1-Lipschitz gradients [revoked]

Let M be an integer with M>=1, let eta>0, and let x_0,...,x_M be real numbers. For 1<=i<=M put h_i=(x_{i-1}-x_i)/eta. There exists a continuous nondecreasing 1-Lipschitz function g:R->R such that g(x_i)=h_i for every 1<=i<=M (equivalently, such that x_i=x_{i-1}-eta*g(x_{i-1}) for every 1<=i<=M) if and only if both of the following conditions hold: (i) whenever x_i=x_j for indices i,j in {1,...,M}, one has h_i=h_j; and (ii) for every pair of distinct values z<w in {x_1,...,x_M}, if h(z) and h(w) denote their common values from (i), then 0 <= (h(w)-h(z))/(w-z) <= 1. Moreover, when these conditions hold, the piecewise-linear function obtained by linearly interpolating h on the convex hull of {x_1,...,x_M} and extending it constantly to the left and right is such a g, and f(t)=integral_0^t g(s) ds is a convex 1-smooth function whose gradient is g and whose gradient-descent orbit from x_0 with step eta is x_0,...,x_M.

## F002 · Explicit convex 1-smooth GD example with infinitely many isolated convexity violations [verified]

There exists a convex 1-smooth function f:R→R, an initial point x0, and a step size η∈(7/4,2) such that the gradient-descent decreases δ_n=f(x_n)-f(x_{n+1}) satisfy δ_{2k}<δ_{2k+1} for every integer k≥0. Explicitly, take f(t)=t^2/2 for t≤0, f(t)=(4/9)t^2 for 0≤t≤1, and f(t)=(8/9)t-4/9 for t≥1; take x0=-1 and η=31/16. The intended proof gives x_{2k}=-(65/96)^k, x_{2k+1}=(15/16)(65/96)^k, δ_{2k}=(7/64)(65/96)^{2k}, and δ_{2k+1}=(2975/18432)(65/96)^{2k}, whence δ_{2k}/δ_{2k+1}=2016/2975<1 while δ_{2k+1}>δ_{2k+2}. This would settle the first open question with infinitely many violations, but not the consecutive-block question.

## F003 · Correct finite one-dimensional GD-orbit interpolation theorem [verified]

Let M be an integer with M>=1, let eta>0, and let x_0,...,x_M be real numbers. For 0<=n<=M-1 put h_n=(x_n-x_{n+1})/eta. There exists a continuous nondecreasing 1-Lipschitz function g:R->R such that g(x_n)=h_n for every 0<=n<=M-1 (equivalently, such that x_{n+1}=x_n-eta*g(x_n) for every 0<=n<=M-1) if and only if both of the following conditions hold: (i) whenever x_n=x_m for indices n,m in {0,...,M-1}, one has h_n=h_m; and (ii) for every pair of distinct values z<w in {x_0,...,x_{M-1}}, if h(z) and h(w) denote their common values from (i), then 0 <= (h(w)-h(z))/(w-z) <= 1. Moreover, when these conditions hold, the piecewise-linear function obtained by linearly interpolating h on the convex hull of {x_0,...,x_{M-1}} and extending it constantly to the left and right is such a g, and f(t)=integral_0^t g(s) ds is a convex 1-smooth function whose gradient is g and whose gradient-descent orbit from x_0 with step eta is x_0,...,x_M.

## F004 · One-dimensional C2 convex 1-smooth GD has only finitely many violations [verified]

Let \(f:\mathbb R\to\mathbb R\) be \(C^2\), convex, and 1-smooth, and assume that \(f\) has a minimizer. Fix \(0<\eta<2\) and \(x_0\in\mathbb R\), and define \(x_{n+1}=x_n-\eta f'(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Then \((x_n)\) converges to a minimizer of \(f\), and there exists \(N\) such that \(\delta_n\ge\delta_{n+1}\) for every \(n\ge N\). Consequently, strict violations \(\delta_n<\delta_{n+1}\) can occur only finitely often.

## F005 · Exact classification of the continuous single-breakpoint GD subclass [verified]

Fix \(0<b\le 1\), \(7/4<\eta<2\), and \(x_0=-s<0\). Let
\[
f_b(t)=\begin{cases}t^2/2,&t\le b,\\ bt-b^2/2,&t>b.\end{cases}
\]
This is the unique \(C^1\) convex 1-smooth extension whose gradient is \(t\) for \(t\le b\) and \(b\) for \(t>b\). (The linear formula \(t-b+b^2/2\) displayed in TASK.md has derivative 1 and is a different, non-\(C^1\) function when \(b<1\).)

Put \(r=\eta-1\in(3/4,1)\), \(A=(1-r^2)/2\), \(q=\sqrt{4r-3}\), and
\[
s_\pm=\frac{b\bigl(r(r+3)\pm(r+1)q\bigr)}{1+r^2}.
\]
For the gradient-descent orbit \(x_{n+1}=x_n-\eta\nabla f_b(x_n)\) and decreases \(\delta_n=f_b(x_n)-f_b(x_{n+1})\), the following hold.

1. There is at most one strict convexity violation \(\delta_n<\delta_{n+1}\), and it can occur only at \(n=0\).
2. More precisely, there is exactly one violation, at \(n=0\), if and only if \(s_-<s<s_+\). If \(s\notin(s_-,s_+)\), then \(\delta_{n+1}\le\delta_n\) for every \(n\ge0\).
3. The branch pattern is as follows. Always \(x_1=rs\). If \(rs\le b\), then \(x_{n+1}=-rx_n\) for every \(n\ge0\). If \(rs>b\), define
\[
N=1+\left\lceil\frac{rs-b}{\eta b}\right\rceil .
\]
Then \(N\ge2\), \(x_j=rs-(j-1)\eta b>b\) for \(1\le j<N\), and \(y:=x_N\in(-rb,b]\). For \(n\ge N\), \(x_{n+1}=-rx_n\). If a violation occurs, necessarily \(N=2\).

## F006 · Explicit C2 mollification preserves finite strict GD violations [verified]

Let \(f:\mathbb R\to\mathbb R\) be convex and 1-smooth, write \(g=f'\), and let \(\phi\in C_c^1(\mathbb R)\) be nonnegative, even, supported in \([-1,1]\), and normalized by \(\int_{\mathbb R}\phi=1\). For \(\varepsilon>0\), put \(\phi_\varepsilon(x)=\varepsilon^{-1}\phi(x/\varepsilon)\), \(f_\varepsilon=f*\phi_\varepsilon\), and \(g_\varepsilon=g*\phi_\varepsilon\). Then \(f_\varepsilon\) is \(C^2\), convex, and 1-smooth. If \(M_1=\int |z|\phi(z)\,dz\) and \(M_2=\int z^2\phi(z)\,dz\), then
\[
|g_\varepsilon(x)-g(x)|\le M_1\varepsilon,
\qquad
|f_\varepsilon(x)-f(x)|\le |g(x)|M_1\varepsilon+\tfrac12M_2\varepsilon^2.
\]
For fixed \(0<\eta<2\), let \(x_{n+1}=x_n-\eta g(x_n)\) and \(y_{n+1}=y_n-\eta g_\varepsilon(y_n)\) with \(y_0=x_0\). Then \(|y_n-x_n|\le n\eta M_1\varepsilon\). If \(|g(x_n)|\le G\) for \(0\le n\le N\), define
\[
E_N=GM_1\varepsilon+\tfrac12M_2\varepsilon^2
+(G+M_1\varepsilon)N\eta M_1\varepsilon
+\tfrac12N^2\eta^2M_1^2\varepsilon^2.
\]
Then \(|f_\varepsilon(y_n)-f(x_n)|\le E_N\) for \(0\le n\le N\). Hence, if \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\), then \(|\delta_n^\varepsilon-\delta_n|\le2E_N\) for \(0\le n\le N-1\), and \(|\delta_{n+1}^\varepsilon-\delta_n^\varepsilon-(\delta_{n+1}-\delta_n)|\le4E_N\) for \(0\le n\le N-2\). Thus every strict violation with margin \(\delta_{n+1}-\delta_n>4E_N\) is preserved.

For an explicit application, let \(\phi(t)=\frac{15}{16}(1-t^2)^2\) for \(|t|\le1\) and \(\phi(t)=0\) otherwise. Then \(M_1=5/16\) and \(M_2=1/7\). Let
\[
f_*(t)=\begin{cases}t^2/2,&t\le0,\\(4/9)t^2,&0\le t\le1,\\(8/9)t-4/9,&t\ge1,\end{cases}
\qquad \eta=31/16,\quad x_0=-1.
\]
Its gradient is continuous at 0 and 1, nondecreasing, and 1-Lipschitz, so \(f_*\) is convex and 1-smooth; it is not \(C^2\) at 0 or 1. For the unsmoothed orbit, direct substitution gives
\[
(x_0,x_1,x_2,x_3,x_4)=(-1,15/16,-65/96,325/512,-4225/9216),
\]
\[
\delta_0=7/64,\quad \delta_1=2975/18432,\quad
\delta_2=(7/64)(65/96)^2,\quad
\delta_3=(2975/18432)(65/96)^2.
\]
Thus \(\delta_1-\delta_0=959/18432\) and \(\delta_3-\delta_2=4051775/169869312\). For \(\varepsilon=10^{-3}\), \(N=4\), and \(G=1\), the displayed bound gives \(E_4=157015671/57344000000\), so
\[
4E_4=157015671/14336000000<4051775/169869312.
\]
Therefore \(f_\varepsilon=f_* * \phi_\varepsilon\) is a \(C^2\), convex, 1-smooth function for which the same \(x_0\) and \(\eta\) still satisfy \(\delta_0^\varepsilon<\delta_1^\varepsilon\) and \(\delta_2^\varepsilon<\delta_3^\varepsilon\). The same argument works for every \(0<\varepsilon\le10^{-3}\).

## F007 · One-dimensional affine and one-sided differentiable tails: finite prefixes and parity classification [verified]

Let f:R→R be convex and 1-smooth, let 0<h<2, and define x_{n+1}=x_n-h f'(x_n) and δ_n=f(x_n)-f(x_{n+1}). Assume x_n→x_* and f'(x_*)=0, and put y_n=x_n-x_* and g(y)=f'(x_*+y). A convexity violation at n means δ_n<δ_{n+1}.

(i) Single affine tail. If an interval I contains y_n for every n≥N and g is affine on I with slope c∈[0,1], then
δ_{n+1}=(1-hc)^2 δ_n for every n≥N.
Consequently there is no convexity violation at any n≥N.

(ii) Exact two-sided affine tail. Suppose that for every y in a neighborhood of 0,
g(y)=ay for y≤0 and g(y)=by for y≥0,
where 0≤a,b≤1. If x_N=x_*, the tail is constant. If ha≤1 or hb≤1, then after at most one further step the orbit is confined to one affine side, so (i) applies. In the remaining case ha>1 and hb>1, put
p=ha-1, q=hb-1, R=pq, A=a-bp^2, B=p^2(b-aq^2).
Thus 0<p,q,R<1 and A,B>0. If y_N=-s<0, then for every k≥0,
y_{N+2k}=-sR^k, y_{N+2k+1}=spR^k,
δ_{N+2k}=(s^2/2)A R^{2k}, δ_{N+2k+1}=(s^2/2)B R^{2k}.
Hence the violation at N+2k is equivalent to A<B, while the violation at N+2k+1 is equivalent to B<R^2A. These two inequalities cannot both hold. Therefore the tail has either no violations or violations at every index of exactly one parity, and never two consecutive violations. If y_N>0, the same conclusion holds after reflecting y and interchanging a,b.

(iii) One-sided differentiability. Suppose only that the finite one-sided derivatives a=g'_-(0) and b=g'_+(0) exist. If a=b, or if ha≤1 or hb≤1, then there is N such that no violation occurs at n≥N. If ha>1 and hb>1, then no two consecutive violations occur for all sufficiently large n. Thus, under the one-sided differentiability hypothesis, every consecutive concave block lies in a bounded initial prefix. In the exact affine situation of (ii), the parity criteria above give the complete eventual pattern; at equality in a limiting criterion, higher-order terms may decide that parity, but consecutive violations still cannot occur infinitely often.

## F008 · One-dimensional secant identities and impossibility of consecutive convexity violations [verified]

Let \(f:\mathbb R\to\mathbb R\) be convex and 1-smooth, put \(g=f'\), and let \(7/4<\eta<2\). For the gradient-descent orbit
\[
x_{n+1}=x_n-\eta g(x_n),\qquad \delta_n=f(x_n)-f(x_{n+1}),
\]
the following hold.

1. Whenever \(g(x_n)g(x_{n+1})\ne0\), define the oriented secant slopes
\[
\sigma_n=\frac{f(x_n)-f(x_{n+1})}{x_n-x_{n+1}}.
\]
Then \(\delta_n=\eta g(x_n)\sigma_n\), and hence
\[
\delta_{n+1}-\delta_n
=\eta\bigl(g(x_{n+1})\sigma_{n+1}-g(x_n)\sigma_n\bigr).
\]
2. If \(g(x_n)g(x_{n+1})\ge0\), then \(\delta_{n+1}\le\delta_n\). Consequently, every strict violation \(\delta_n<\delta_{n+1}\) requires \(g(x_n)g(x_{n+1})<0\).
3. Suppose \(g(x_n)=a>0\) and \(g(x_{n+1})=-b<0\). Then \(x_{n+1}<x_{n+2}<x_n\). With
\[
P_n=\int_{x_{n+2}}^{x_n}g(t)\,dt,\qquad
N_n=-\int_{x_{n+1}}^{x_{n+2}}g(t)\,dt,
\]
one has the exact identities \(\delta_n=P_n-N_n\) and \(\delta_{n+1}=N_n\). Thus a strict violation is equivalent to \(0<N_n<P_n<2N_n\).
4. There is no index \(n\ge0\) for which \(\delta_n<\delta_{n+1}<\delta_{n+2}\). In particular, in one dimension every convexity violation is isolated in the sense that no two violations are consecutive.

## F009 · One-dimensional GD decreases satisfy a two-step monotonicity inequality [verified]

Let f:R->R be convex and 1-smooth, put g=f', and let 1<eta<2. For the gradient-descent orbit x_{n+1}=x_n-eta*g(x_n), define delta_n=f(x_n)-f(x_{n+1}). Then delta_{n+2}<=delta_n for every integer n>=0. Consequently, in one dimension there are no indices n with delta_n<delta_{n+1}<delta_{n+2}; in particular, for eta in (7/4,2) a convex 1-smooth function on R cannot have a consecutive concave block of length two in its discrete optimization curve.

## F010 · No consecutive concave blocks for one-dimensional convex 1-smooth GD [verified]

Let f:R→R be convex and 1-smooth, let x0∈R, and let 0<η<2. Define x_{n+1}=x_n−ηf′(x_n) and δ_n=f(x_n)−f(x_{n+1}) for n≥0. Then there is no n≥0 such that δ_n<δ_{n+1}<δ_{n+2}. Equivalently, the discrete optimization curve has no strictly concave block of length at least two in one dimension. In particular, for 7/4<η<2, every strict convexity violation is isolated. This theorem does not address higher-dimensional functions.

## F011 · Geometric smoothing thresholds at C001 crossings and C-infinity finite-pattern variants [verified]

Let
\[
f_*(t)=\begin{cases}
t^2/2,&t\le0,\\
(4/9)t^2,&0\le t\le1,\\
(8/9)t-4/9,&t\ge1,
\end{cases}
\qquad \eta=31/16,\qquad \rho=65/96,\qquad m_0=959/18432.
\]
Let \(g_*=f_*'\), and let
\[
\phi(t)=\begin{cases}(15/16)(1-t^2)^2,&|t|\le1,\\0,&|t|>1.\end{cases}
\]
For \(\varepsilon>0\), put \(f_\varepsilon=f_* * \phi_\varepsilon\), where \(\phi_\varepsilon(t)=\varepsilon^{-1}\phi(t/\varepsilon)\), and let \(y_{n+1}=y_n-\eta f_\varepsilon'(y_n)\), \(y_0=-1\). Write \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\).

For every integer \(k\ge0\), if
\[
0<\varepsilon\le \varepsilon_k:=\frac{m_0\rho^k}{41}
=\frac{959}{755712}\left(\frac{65}{96}\right)^k,
\]
then
\[
\delta_{2j}^\varepsilon<\delta_{2j+1}^\varepsilon
\qquad(0\le j\le k).
\]
Thus the explicit \(C^2\) mollification preserves any prescribed finite initial collection of the C001 violations, and the sufficient smoothing thresholds tend to zero geometrically at the infinitely many crossings.

There is also a \(C^\infty\) variant. Let \(\psi\in C_c^\infty(\mathbb R)\) be nonnegative, even, supported in \([-1,1]\), and normalized by \(\int\psi=1\). Then \(f_\varepsilon=f_* * \psi_\varepsilon\) is \(C^\infty\), convex, and 1-smooth. For the same GD orbit and decreases, if
\[
0<\varepsilon\le \frac{m_0\rho^k}{140},
\]
then \(\delta_{2j}^\varepsilon<\delta_{2j+1}^\varepsilon\) for every \(0\le j\le k\). In particular, \(\varepsilon\le1781/7077888\) preserves the violations at indices \(0\) and \(2\). These thresholds are sufficient bounds, not asserted necessary conditions.

## F012 · No consecutive concave block for separable C001-type sums [verified]

Let \(\eta\in(7/4,2)\). For \(\alpha\in[0,1/2]\), define the C001-type function
\[
f_\alpha(t)=
\begin{cases}
t^2/2,&t\le 0,\\
\alpha t^2,&0\le t\le 1,\\
2\alpha t-\alpha,&t\ge 1.
\end{cases}
\]
For any finite \(d\ge1\), any \(\alpha_1,\ldots,\alpha_d\in[0,1/2]\), and any initial point \(x_0=(x_{0,1},\ldots,x_{0,d})\in\mathbb R^d\), let
\[
F(x)=\sum_{i=1}^d f_{\alpha_i}(x_i),\qquad x_{n+1}=x_n-\eta\nabla F(x_n),
\]
and put \(\Delta_n=F(x_n)-F(x_{n+1})\). Then
\[
\Delta_{n+2}\le \Delta_n\qquad\text{for every }n\ge0.
\]
Consequently, no indices \(n\ge0\) can satisfy \(\Delta_n<\Delta_{n+1}<\Delta_{n+2}\). Thus finite separable sums of C001-type coordinates cannot produce a consecutive concave block of length two.

## F013 · Orbit-point quadratic affinity: finite prefixes and exact parity without tail differentiability [verified]

Let \(f:\mathbb R\to\mathbb R\) be convex and 1-smooth, put \(g=f'\), and let \(0<h<2\). For the gradient-descent orbit
\[
x_{n+1}=x_n-hg(x_n),\qquad \delta_n=f(x_n)-f(x_{n+1}),
\]
assume \(x_n\to x_*\) and \(g(x_*)=0\). Write \(y_n=x_n-x_*\), \(F(y)=f(x_*+y)-f(x_*)\), and \(\gamma(y)=g(x_*+y)\). A violation at \(n\) means \(\delta_n<\delta_{n+1}\).

Suppose that, after shifting the index if necessary, for every \(k\ge0\),
\[
y_{2k}=-s_k<0,\qquad y_{2k+1}=t_k>0,\qquad s_k,t_k\to0.
\]
The following two levels of hypothesis are considered. In the exact version, suppose there are \(a,b\in(0,1]\) with \(ha,hb>1\) such that, for every \(k\ge0\),
\[
\gamma(-s_k)=-as_k,\quad \gamma(t_k)=bt_k,\quad
F(-s_k)=\tfrac a2s_k^2,\quad F(t_k)=\tfrac b2t_k^2.
\]
In the asymptotic version, suppose instead that there are \(a,b\in(0,1]\) with \(ha,hb>1\) and errors \(\varepsilon_k,\zeta_k,\alpha_k,\beta_k\to0\) such that
\[
\gamma(-s_k)=-(a+\varepsilon_k)s_k,\quad \gamma(t_k)=(b+\zeta_k)t_k,
\]
\[
F(-s_k)=\tfrac12(a+\alpha_k)s_k^2,\quad
F(t_k)=\tfrac12(b+\beta_k)t_k^2.
\]
These hypotheses constrain only the visited orbit points and the values of \(F\) there; they do not require \(g\) to be affine, or even differentiable, on either side of \(0\).

Put
\[
p=ha-1,\quad q=hb-1,\quad R=pq,\quad
A=a-bp^2,\quad B=p^2(b-aq^2).
\]
Then \(0<p,q,R<1\) and \(A,B>0\). In both versions,
\[
\frac{t_k}{s_k}\longrightarrow p,\qquad
\frac{s_{k+1}}{s_k}\longrightarrow R,
\]
and
\[
\delta_{2k}=\tfrac12(A+o(1))s_k^2,\qquad
\delta_{2k+1}=\tfrac12(B+o(1))s_k^2.
\]
Consequently:

1. If \(A<B\), then all sufficiently large violations occur at even indices, and there are infinitely many of them.
2. If \(A>B\) and \(B<R^2A\), then all sufficiently large violations occur at odd indices, and there are infinitely many of them.
3. If \(A>B\) and \(B>R^2A\), then there are no violations for all sufficiently large indices.
4. In the remaining equality cases \(A=B\) or \(B=R^2A\), no violation occurs on the opposite parity for all sufficiently large indices. The parity at equality is decided by higher-order terms; in the exact version both equality cases give no violations eventually.

In particular, in cases 1 and 2 infinitely many isolated violations remain, but consecutive violations occur only finitely often. In case 3 and in the exact equality cases all violations lie in a bounded initial prefix. In the asymptotic equality cases, violations on the opposite parity are eventually absent and consecutive violations occur only finitely often; the equality parity may contribute finitely or infinitely many violations depending on higher-order terms.

The exact orbit-point hypothesis is strictly weaker than affinity on a neighborhood. Indeed, let
\[
r=\frac{65}{96},\qquad p=\frac{15}{16},\qquad
s_k=r^k,\qquad t_k=ps_k,\qquad a=1,\qquad b=\frac89,\qquad h=\frac{31}{16}.
\]
Start with the gradient \(g_0\) of the verified C001 example, namely \(g_0(y)=y\) for \(y\le0\), \(g_0(y)=(8/9)y\) for \(0\le y\le1\), and \(g_0(y)=8/9\) for \(y\ge1\). For \(k\ge0\), on the interval \(t_{k+1}\le y\le t_k\), put
\[
u=\frac{y-t_{k+1}}{t_k-t_{k+1}},\qquad
\phi_k(u)=
\begin{cases}
u,&k\text{ even},\\
u+\tfrac14u(1-u)(2u-1),&k\text{ odd},
\end{cases}
\]
and redefine
\[
g(y)=b\bigl[t_{k+1}+(t_k-t_{k+1})\phi_k(u)\bigr].
\]
Leave \(g=g_0\) outside these intervals. Then \(g\) is continuous, nondecreasing, and 1-Lipschitz, so \(f(y)=\int_0^y g(v)\,dv\) is convex and 1-smooth. The values of \(g\) at all \(s_k,t_k\), and the values of \(F\) there, are unchanged from the affine formulas above, so the exact classification applies. Nevertheless \(g'_+(0)\) does not exist: for any fixed \(u\in(0,1)\) with \(u\ne1/2\), the ratios along the two parities of intervals are
\[
\frac{g(t_k[r+(1-r)u])}{t_k[r+(1-r)u]}
=b\,\frac{r+(1-r)\phi_k(u)}{r+(1-r)u},
\]
which have different even and odd limits. Thus this example has infinitely many even-index violations and no odd-index violations eventually, although its gradient is not right-differentiable at the minimizer.

## F014 · Exact branch and violation-parity classification for a two-breakpoint 1D GD subclass [verified]

Fix \(0<a\le1\), \(b>0\), \(7/4<\eta<2\), and \(x_0=-s<0\). Define
\[
f_{a,b}(t)=
\begin{cases}
t^2/2,&t\le0,\\
at^2/2,&0\le t\le b,\\
abt-ab^2/2,&t\ge b.
\end{cases}
\]
Its gradient \(g(t)=t\) for \(t\le0\), \(g(t)=at\) for \(0\le t\le b\), and \(g(t)=ab\) for \(t\ge b\) is continuous, nondecreasing, and 1-Lipschitz. Thus \(f_{a,b}\) is convex and 1-smooth. Let
\[
x_{n+1}=x_n-\eta g(x_n),\qquad \delta_n=f_{a,b}(x_n)-f_{a,b}(x_{n+1}).
Put \(r=\eta-1\), \(p=ab\), and \(c=\eta p\). Always \(x_1=rs\). If \(x_1\le b\), set \(m=1\) and \(y=x_1\). If \(x_1>b\), set
\[
m=1+\left\lceil\frac{x_1-b}{c}\right\rceil,\qquad y=x_m.
\]
Then \(m\ge2\), \(x_j=rs-(j-1)c>b\) for \(1\le j<m\), and
\[
y\in(b-c,b].
\]
For every \(n\ge m\), the orbit stays in \((-\infty,b]\) and has the following exact tail behavior.

(i) If \(\eta a\le1\), then \(y\ge0\), the orbit is eventually confined to \([0,b]\), and there is no violation at any \(n\ge m\).

(ii) If \(\eta a>1\), put
\[
q=\eta a-1,\qquad R=rq,\qquad
T_1=\frac{1+R^2}{2r^2},\qquad T_2=\frac{2q^2}{1+R^2}.
\]
Then \(0<q,r,R<1\) and \(0<T_2<T_1\). If \(y=0\), the orbit is constant. If \(y>0\), the tail has no violations when \(T_2\le a\le T_1\); it has a violation at every index \(m+2k\) and at no other tail index when \(a<T_2\); and it has a violation at every index \(m+1+2k\) and at no other tail index when \(a>T_1\). If \(y<0\), the same statements hold with the two parities interchanged. Here \(k\ge0\).

Before this tail there is at most one violation. More precisely, if \(m=1\), only index \(0\) can violate; if \(m=2\), only indices \(0\) and \(1\) can violate, and they cannot both violate; if \(m\ge3\), index \(0\) cannot violate and the only possible pre-tail violation is at \(m-1\).

Consequently, the total set of strict violations is either empty, a singleton, or infinite. In the infinite case, all but at most one violation indices have the same parity.

The allowance of one opposite-parity exception is sharp. For
\[
a=\frac9{10},\quad b=1,\quad \eta=\frac{19}{10},\quad x_0=-\frac{20}{9},
\]
one has \(m=2\), \(y=29/100>0\), and \(a>T_1\). The violation set is exactly
\[
\{0\}\cup\{3+2k:k\ge0\}.
\]

## F015 · Explicit two-dimensional convex 1-smooth GD example with a consecutive concave block [verified]

Let C be the triangle with vertices (1,-3), (2,-3), and (1,0), and define f:R^2->R by f(x)=(1/2)dist(x,C)^2. Let eta=99/50, x_0=(0,0), x_{n+1}=x_n-eta*grad f(x_n), and delta_n=f(x_n)-f(x_{n+1}). Then f is convex and 1-smooth, and delta_0=3391/50000, delta_1=173157719/1250000000, delta_2=4813918254271/31250000000000. In particular delta_0<delta_1<delta_2, so the discrete optimization curve has a strictly concave block of length two in dimension 2 with eta in (7/4,2).

## F016 · Multivariate C2 mollification preserves finite strict GD margins [verified]

Let \(n\ge1\), let \(f:\mathbb R^n\to\mathbb R\) be convex, and let \(g=\nabla f\) be \(1\)-Lipschitz. Let \(\phi\in C_c^1(\mathbb R^n)\) be nonnegative and satisfy \(\int_{\mathbb R^n}\phi(z)\,dz=1\). For \(\varepsilon>0\), define
\[
\phi_\varepsilon(z)=\varepsilon^{-n}\phi(z/\varepsilon),\qquad
(f*\phi_\varepsilon)(x)=\int_{\mathbb R^n}f(x-z)\phi_\varepsilon(z)\,dz,
\qquad f_\varepsilon=f*\phi_\varepsilon,\qquad g_\varepsilon=\nabla f_\varepsilon.
\]
Put
\[
M_1=\int_{\mathbb R^n}\|z\|\phi(z)\,dz,\qquad
M_2=\int_{\mathbb R^n}\|z\|^2\phi(z)\,dz.
\]
Then \(f_\varepsilon\) is \(C^2\), convex, and \(1\)-smooth, \(g_\varepsilon=g*\phi_\varepsilon\), and, for every \(x\in\mathbb R^n\),
\[
\|g_\varepsilon(x)-g(x)\|\le M_1\varepsilon,
\qquad
|f_\varepsilon(x)-f(x)|\le \|g(x)\|M_1\varepsilon+\tfrac12M_2\varepsilon^2.
\]
Fix \(0<\eta\le2\), and let
\[
x_{n+1}=x_n-\eta g(x_n),\qquad y_{n+1}=y_n-\eta g_\varepsilon(y_n),\qquad y_0=x_0.
\]
Then
\[
\|y_n-x_n\|\le n\eta M_1\varepsilon\qquad(n\ge0).
\]
Let \(N\ge1\), and choose \(G\ge0\) such that \(\|g(x_n)\|\le G\) for \(0\le n\le N\). Define
\[
d_N=N\eta M_1\varepsilon,
\qquad
E_N=GM_1\varepsilon+\tfrac12M_2\varepsilon^2
+(G+M_1\varepsilon)d_N+\tfrac12d_N^2.
\]
Then \(|f_\varepsilon(y_n)-f(x_n)|\le E_N\) for \(0\le n\le N\). Consequently, if
\[
\delta_n=f(x_n)-f(x_{n+1}),\qquad
\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1}),
\]
then
\[
|\delta_n^\varepsilon-\delta_n|\le2E_N\quad(0\le n\le N-1),
\]
and
\[
|(\delta_{n+1}^\varepsilon-\delta_n^\varepsilon)-(\delta_{n+1}-\delta_n)|\le4E_N
\quad(0\le n\le N-2).
\]
Thus every strict violation whose margin satisfies \(\delta_{n+1}-\delta_n>4E_N\) is preserved by smoothing. Neither a minimizer nor a global gradient bound is assumed.

## F017 · Explicit C2 mollification of the coupled F015 example preserves its consecutive block [verified]

Let \(C=\operatorname{conv}\{(1,-3),(2,-3),(1,0)\}\), let
\[
f(x)=\frac12\operatorname{dist}(x,C)^2,\qquad \eta=\frac{99}{50},\qquad x_0=(0,0),
\]
and let \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and
\(\delta_n=f(x_n)-f(x_{n+1})\). Define the radial kernel on \(\mathbb R^2\) by
\[
\phi(z)=
\begin{cases}
\dfrac3\pi(1-\|z\|^2)^2,&\|z\|\le1,\\
0,&\|z\|>1.
\end{cases}
\]
Then \(\phi\in C_c^1(\mathbb R^2)\), \(\phi\ge0\), and
\(\int_{\mathbb R^2}\phi(z)\,dz=1\). Its first two radial moments are
\[
M_1=\int_{\mathbb R^2}\|z\|\phi(z)\,dz=\frac{16}{35},
\qquad
M_2=\int_{\mathbb R^2}\|z\|^2\phi(z)\,dz=\frac14.
\]
Set \(\varepsilon=10^{-3}\), \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\),
and \(f_\varepsilon=f*\phi_\varepsilon\). Then \(f_\varepsilon\) is \(C^2\), convex,
and \(1\)-smooth. If
\[
y_0=x_0,\qquad y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n),\qquad
\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1}),
\]
then
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon.
\]
More explicitly, F016 applies with \(N=3\) and \(G=1\), giving
\[
d_3=\frac{297}{109375},\qquad
E_3=\frac{19462950329}{6125000000000},\qquad
4E_3=\frac{19462950329}{1531250000000}<\frac{13}{1000}.
\]
Since F015 gives
\[
\delta_1-\delta_0=\frac{88382719}{1250000000},\qquad
\delta_2-\delta_1=\frac{484975279271}{31250000000000},
\]
and
\[
\frac{13}{1000}<\delta_1-\delta_0,
\qquad
\frac{13}{1000}<\frac3{200}<\delta_2-\delta_1,
\]
both strict margins are larger than \(4E_3\), so F016 preserves both inequalities.

## F018 · Explicit C2 mollification of the two-dimensional consecutive-block example [verified]

Let \(C=\operatorname{conv}\{(1,-3),(2,-3),(1,0)\}\), let
\[
f(x)=\frac12\operatorname{dist}(x,C)^2,\qquad x\in\mathbb R^2,
\]
and define the radial kernel
\[
\phi(z)=
\begin{cases}
\dfrac{3}{\pi}(1-\|z\|^2)^2,&\|z\|\le1,\\[4pt]
0,&\|z\|>1.
\end{cases}
\]
For \(\varepsilon=10^{-3}\), put
\[
\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon),
\qquad f_\varepsilon=f*\phi_\varepsilon.
\]
Let \(g=\nabla f\), \(g_\varepsilon=\nabla f_\varepsilon\), and let
\[
x_{n+1}=x_n-\frac{99}{50}g(x_n),\qquad
y_{n+1}=y_n-\frac{99}{50}g_\varepsilon(y_n),\qquad
x_0=y_0=(0,0).
\]
Writing
\[
\delta_n=f(x_n)-f(x_{n+1}),\qquad
\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1}),
\]
the function \(f_\varepsilon\) is \(C^2\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon.
\]

## F019 · C-infinity mollification of the two-dimensional consecutive-block example [revoked]

Let \(C=\operatorname{conv}\{(1,-3),(2,-3),(1,0)\}\), let \(f(x)=\tfrac12\operatorname{dist}(x,C)^2\), let \(\eta=99/50\), and let \(x_0=(0,0)\). Let \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Define
\[
A=2\pi\int_0^1 r\exp\!\left(-\frac1{1-r^2}\right)\,dr,
\qquad
\phi(z)=\begin{cases}
A^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1.
\end{cases}
\]
Then \(\phi\in C_c^\infty(\mathbb R^2)\), \(\phi\ge0\), \(\phi\) is radial, \(\int\phi=1\), and its support is the closed unit disk. Its moments satisfy \(M_1=\int\|z\|\phi(z)\,dz\le1\) and \(M_2=\int\|z\|^2\phi(z)\,dz\le1\).

Set \(\varepsilon=1/2000\), \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\), and \(f_\varepsilon=f*\phi_\varepsilon\). Then \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth. If \(y_0=x_0\), \(y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n)\), and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\), then
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon.
\]
More explicitly, F016 with \(N=2\) and \(G=1\) gives \(d_2\le99/50000\) and
\[
E_2\le\frac{775961}{312500000},\qquad
4E_2\le\frac{775961}{78125000}
<\frac{484975279271}{31250000000000},
\]
and the same upper bound is also below \(88382719/1250000000\).

## F020 · Explicit C-infinity mollification of the 2D consecutive-block example [verified]

Let C=conv{(1,-3),(2,-3),(1,0)}, f(x)=(1/2)dist(x,C)^2, eta=99/50, and x_0=(0,0). Define A=pi*integral_0^1 exp(-1/t) dt and phi(z)=A^(-1)*exp(-1/(1-||z||^2)) for ||z||<1, with phi(z)=0 for ||z||>=1. Set epsilon=1/2000, phi_epsilon(z)=epsilon^(-2)*phi(z/epsilon), and f_epsilon=f*phi_epsilon. Then phi is a nonnegative C_c^infinity probability density on R^2, its moments M_1=integral ||z|| phi(z) dz and M_2=integral ||z||^2 phi(z) dz satisfy M_1<=1 and M_2<=1, and f_epsilon is C^infinity, convex, and 1-smooth. For the same eta and x_0, let y_0=x_0, y_{n+1}=y_n-eta*grad f_epsilon(y_n), and delta_n^epsilon=f_epsilon(y_n)-f_epsilon(y_{n+1}). The verified finite-orbit mollification estimate with N=3 and G=1 gives d_3<=297/100000 and E_3<=69520409/20000000000, hence 4E_3<=69520409/5000000000=0.0139040818. This is strictly smaller than delta_2-delta_1=484975279271/31250000000000 and therefore also smaller than delta_1-delta_0=88382719/1250000000, where delta_n=f(x_n)-f(x_{n+1}) for the unsmoothed GD orbit. Consequently delta_0^epsilon<delta_1^epsilon<delta_2^epsilon.

## F021 · Explicit C2 smoothing of the F015 two-dimensional consecutive block with N=2 [verified]

Let \(C=\operatorname{conv}\{(1,-3),(2,-3),(1,0)\}\), let \(f(x)=\tfrac12\operatorname{dist}(x,C)^2\), let \(\eta=99/50\), and let \(x_0=(0,0)\), \(x_{n+1}=x_n-\eta\nabla f(x_n)\), \(\delta_n=f(x_n)-f(x_{n+1})\). Define \(\phi:\mathbb R^2\to\mathbb R\) by
\[
\phi(z)=\begin{cases}\dfrac3\pi(1-\|z\|^2)^2,&\|z\|\le1,\\0,&\|z\|>1.\end{cases}
\]
For \(\varepsilon=10^{-3}\), put \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\) and \(f_\varepsilon=f*\phi_\varepsilon\). Then \(\phi\) is a nonnegative \(C_c^1\) probability density with \(M_1=16/35\) and \(M_2=1/4\), and \(f_\varepsilon\) is \(C^2\), convex, and \(1\)-smooth. If \(y_0=x_0\), \(y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n)\), and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\), then
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon.
\]
More explicitly, \(G=1\) bounds \(\|\nabla f(x_n)\|\) for \(0\le n\le3\). With \(N=2\),
\[
d_2=\frac{198}{109375},\qquad E_2=\frac{13903870649}{6125000000000},\qquad 4E_2=\frac{13903870649}{1531250000000}.
\]
The two F015 margins satisfy
\[
\delta_1-\delta_0-4E_2=\frac{47182480063}{765625000000}>0,\qquad
\delta_2-\delta_1-4E_2=\frac{9859918035279}{1531250000000000}>0.
\]
Applying F016 separately to the overlapping windows \((x_0,x_1,x_2)\) and \((x_1,x_2,x_3)\), each with \(N=2\), proves both strict perturbed inequalities.

## F022 · Coordinate-padding embeddings of the F015 and F020 consecutive-block examples in every dimension [verified]

Let d>=2 be an integer, let C=conv{(1,-3),(2,-3),(1,0)} in R^2, and define f:R^2->R by f(x)=(1/2)dist(x,C)^2. Put eta=99/50. Let A=pi*integral_0^1 exp(-1/t) dt, and define the radial kernel phi:R^2->R by phi(z)=A^(-1)*exp(-1/(1-||z||^2)) when ||z||<1 and phi(z)=0 when ||z||>=1. Set epsilon=1/2000, phi_epsilon(z)=epsilon^(-2)*phi(z/epsilon), and f_epsilon=f*phi_epsilon. For x=(x_1,...,x_d) in R^d define F_d(x)=f(x_1,x_2) and F_{d,epsilon}(x)=f_epsilon(x_1,x_2). Let X_0=(0,0,0,...,0) and Y_0=X_0, and iterate X_{n+1}=X_n-eta*grad F_d(X_n), Y_{n+1}=Y_n-eta*grad F_{d,epsilon}(Y_n). Write Delta_n=F_d(X_n)-F_d(X_{n+1}) and Delta_n^epsilon=F_{d,epsilon}(Y_n)-F_{d,epsilon}(Y_{n+1}). Then F_d is convex and 1-smooth, F_{d,epsilon} is C^infinity, convex, and 1-smooth, the first two coordinates of X_n (respectively Y_n) are the corresponding two-dimensional GD orbit of f (respectively f_epsilon) from (0,0), and all remaining coordinates are zero for every n. Consequently Delta_0<Delta_1<Delta_2 and Delta_0^epsilon<Delta_1^epsilon<Delta_2^epsilon.

## F023 · F015 unsmoothed orbit has exactly two initial consecutive violations [verified]

Let C=conv{(1,-3),(2,-3),(1,0)}, f(x)=(1/2)dist(x,C)^2, eta=99/50, x_0=(0,0), x_{n+1}=x_n-eta grad f(x_n), and delta_n=f(x_n)-f(x_{n+1}). Then delta_0<delta_1<delta_2 but delta_3<delta_2. More explicitly, delta_3=86281612501961639/781250000000000000 and delta_2-delta_3=34066343854813361/781250000000000000>0. Thus the maximal initial run of strict increases has exactly two transitions, at indices 0 and 1; equivalently, its strict run consists of the three decreases delta_0,delta_1,delta_2 and does not extend to delta_3.

## F024 · Exact full-interpolation datum for a coupled length-three GD concave block [verified]

There exist points \(x_i\in\mathbb R^2\), gradients \(g_i\in\mathbb R^2\), and real numbers \(f_i\), \(0\le i\le4\), and a convex \(1\)-smooth function \(F:\mathbb R^2\to\mathbb R\) interpolating them, with \(\eta=99/50\) and \(x_{i+1}=x_i-\eta g_i\) for \(0\le i\le3\). Explicitly,
\[
\begin{array}{c|c|c|c}
i&x_i&g_i&f_i\\ \hline
0&(0,0)&(-1,0)&1/2\\
1&(99/50,0)&(441/500,147/500)&21609/50000\\
2&(5841/25000,-14553/25000)&(-19159/25000,0)&367067281/1250000000\\
3&(2188791/1250000,-14553/25000)&(6266169/12500000,2088723/12500000)&4362763770729/31250000000000\\
4&(474044769/625000000,-570608577/625000000)&(-7/20,0)&-1/50
\end{array}
\]
If \(X_0=x_0\) and \(X_{n+1}=X_n-\eta\nabla F(X_n)\), and \(\delta_n=F(X_n)-F(X_{n+1})\), then
\[
\delta_0=\frac{3391}{50000},\quad
\delta_1=\frac{173157719}{1250000000},\quad
\delta_2=\frac{4813918254271}{31250000000000},\quad
\delta_3=\frac{4987763770729}{31250000000000}.
\]
Consequently \(\delta_0<\delta_1<\delta_2<\delta_3\), so the discrete optimization curve has a consecutive concave block of length three in dimension two with \(\eta\in(7/4,2)\). The datum is nonseparable: no function of the form \(u(x_1)+v(x_2)\) can interpolate it, because \(x_0\) and \(x_1\) have the same second coordinate but different second gradient components.

## F025 · Explicit squared-distance-to-triangle GD example with three consecutive violations [verified]

Let K=conv{(0,0),(1,0),(3,2)} in R^2 and define f(x)=(1/2)dist(x,K)^2. Then f is convex and 1-smooth. For gradient descent with step size eta=2 and x_0=(5,0), the decreases delta_n=f(x_n)-f(x_{n+1}) satisfy
delta_0=2/13, delta_1=74/169, delta_2=1438/2197, delta_3=22006/28561.
Consequently delta_0<delta_1<delta_2<delta_3, so this squared-distance-to-a-convex-polygon function has three consecutive convexity violations.

## F026 · Explicit coupled 2D convex 1-smooth GD example with a length-three concave block [verified]

Let T=conv{(-7/2,-5/2),(0,3),(-7/2,-1/2)}, let f(x)=(1/2)dist(x,T)^2, let eta=101/51, and let x_0=(3/2,2). Define x_{n+1}=x_n-eta*grad f(x_n) and delta_n=f(x_n)-f(x_{n+1}). Then f is a coupled, non-separable, convex, 1-smooth function on R^2, eta lies in (7/4,2), and delta_0<delta_1<delta_2<delta_3. More explicitly, delta_0=5039829/33408400, delta_1=497912294831/1846524028500, delta_2=1273666278989867/3779988563341875, and delta_3=858130797726962694131/2507096314579315303125. Thus the discrete optimization curve has a consecutive concave block of length three.

## F027 · Coupled triangle-distance example with six strictly increasing GD decreases [verified]

Let C=conv{(-3,-3),(-3,-2),(-2,1)}, let f:R^2->R be f(x)=(1/2)dist(x,C)^2, let eta=199/100, let x_0=(0,0), and define x_{n+1}=x_n-eta grad f(x_n) and delta_n=f(x_n)-f(x_{n+1}). Then f is convex and 1-smooth, and delta_0<delta_1<delta_2<delta_3<delta_4<delta_5. Thus this non-separable two-dimensional example has six strictly increasing successive decreases, equivalently five consecutive strict convexity violations.

## F028 · Explicit coupled triangle-distance example with a length-three consecutive concave block [verified]

Let A=(1,-4), B=(2,-3), and C=(3,0), let T=conv{A,B,C}, and define f:R^2->R by f(x)=(1/2)dist(x,T)^2. Set eta=199/100, x_0=(-1,2), x_{n+1}=x_n-eta*grad f(x_n), and delta_n=f(x_n)-f(x_{n+1}). Then f is convex, 1-smooth, and nonseparable, eta lies in (7/4,2), and delta_0<delta_1<delta_2<delta_3. Thus a coupled nonseparable convex 1-smooth function in dimension two has a consecutive concave block of length at least three.

## F029 · Different coupled triangle distance example with a length-three GD concave block [verified]

Let \(T=\operatorname{conv}\{(0,0),(2,3),(2,4)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,T)^2\), let \(\eta=99/50\), and let \(x_0=(69/10,-47/10)\). Define \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Then \(f\) is convex and \(1\)-smooth, and
\[
\delta_0=\frac{198031}{100000},\qquad
\delta_1=\frac{1447051487}{507812500},\qquad
\delta_2=\frac{2334648335753419}{660156250000000},\qquad
\delta_3=\frac{6553285370505876519}{1650390625000000000}.
\]
In particular \(\delta_0<\delta_1<\delta_2<\delta_3\), so the discrete optimization curve has a strictly concave block of length three. The construction is genuinely coupled rather than a one-dimensional embedding: on the nonempty open set \(U=\{(u,v):2u-v<0,\ 0<u+2v<10\}\), one has \(f(u,v)=(2u-v)^2/10\), whose Hessian is \(\frac15\begin{pmatrix}4&-2\\-2&1\end{pmatrix}\), so \(f\) is not separable in the displayed coordinates; moreover \(\nabla f(x_0)\) and \(\nabla f(x_1)\) are nonparallel, so \(f\) cannot be of the form \(g(a\cdot x+b)\).

## F030 · Normal-cone partition and exact finite-region certificates for polytope-distance GD [verified]

Let K be a nonempty compact convex polytope in R^d, let P_K be Euclidean projection onto K, and let f(x)=(1/2)dist(x,K)^2. For each face F of K, including K itself, define
N_F={v in R^d: <v,z-p><=0 for all z in K and all p in F},
C_F=relint(F)+N_F.
Then the sets C_F partition R^d. Let A_F be the orthogonal projection matrix onto span(F-F), choose p_F in aff(F), and define the affine map P_F(x)=p_F+A_F(x-p_F). For x in C_F one has P_K(x)=P_F(x), grad f(x)=x-P_F(x), f(x)=(1/2)||x-P_F(x)||^2, and the GD map with any step size eta>0 is the affine map
T_eta(x)=(1-eta)x+eta P_F(x).
In particular f is convex and 1-smooth, and its GD map is piecewise affine on the finite normal-cone partition.

Fix eta>0, N>=1, and faces F_0,...,F_{N-1}. Define X_0(z)=z and
X_{n+1}(z)=(1-eta)X_n(z)+eta P_{F_n}(X_n(z)), 0<=n<N-1.
Then z generates an orbit whose projection at time n lies in relint(F_n) for every 0<=n<N if and only if
X_n(z) in C_{F_n} for every 0<=n<N.
Each X_n is affine in z for fixed eta, so these are exact finite polyhedral orbit conditions. Put
Q_n(z)=(1/2)||X_n(z)-P_{F_n}(X_n(z))||^2, D_n(z)=Q_n(z)-Q_{n+1}(z).
Under the displayed membership conditions, Q_n(z)=f(x_n) and D_n(z)=delta_n. Thus, for N=5, the additional strict inequalities D_0<D_1, D_1<D_2, D_2<D_3 are an exact certificate for three consecutive violations.

More explicitly, if K={x:Ax<=b} is full-dimensional and I_F is the set of inequalities active on F, then
N_F={A_{I_F}^T lambda: lambda>=0},
relint(F)={p:A_{I_F}p=b_{I_F}, A_{I_F^c}p<b_{I_F^c}}.
Consequently each membership X_n(z) in C_{F_n} is a finite conjunction of linear equalities, strict linear inequalities, and nonnegative linear inequalities in z for fixed eta, while each D_n is quadratic in z.

## F031 · Length-five consecutive concave block for the same explicit coupled triangle-distance function [verified]

Let A=(1,-4), B=(2,-3), and C=(3,0), let T=conv{A,B,C}, and define f:R^2->R by f(x)=(1/2)dist(x,T)^2. Set eta=199/100, x_0=(-1,2), x_{n+1}=x_n-eta*grad f(x_n), and delta_n=f(x_n)-f(x_{n+1}). Then f is convex, 1-smooth, and nonseparable, eta lies in (7/4,2), and delta_0<delta_1<delta_2<delta_3<delta_4<delta_5. Thus this coupled nonseparable convex 1-smooth function has a consecutive concave block of length at least five.

## F032 · C-infinity mollification of the distinct F029 coupled length-three example [verified]

Let \(T=\operatorname{conv}\{(0,0),(2,3),(2,4)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,T)^2\), let \(\eta=99/50\), and let \(x_0=(69/10,-47/10)\). Define
\[
\phi(z)=
\begin{cases}
K^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\qquad
K=\pi\int_0^1 e^{-1/t}\,dt,
\]
and, for \(\varepsilon=1/2000\), define \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\) and \(f_\varepsilon=f*\phi_\varepsilon\). Let \(g=\nabla f\), \(g_\varepsilon=\nabla f_\varepsilon\), and define
\[
x_{n+1}=x_n-\eta g(x_n),\qquad
y_{n+1}=y_n-\eta g_\varepsilon(y_n),\qquad y_0=x_0.
\]
Write \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon.
\]
Thus the same distinct coupled triangle construction as F029 has a \(C^\infty\) convex \(1\)-smooth realization of a length-three consecutive concave block.

## F033 · C2 mollification preserves the F027 five-step coupled concave block [verified]

Let \(C=\operatorname{conv}\{(-3,-3),(-3,-2),(-2,1)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,C)^2\), let \(\eta=199/100\), and let \(x_0=(0,0)\). Define \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Let
\[
\phi(z)=\begin{cases}\dfrac3\pi(1-\|z\|^2)^2,&\|z\|\le1,\\0,&\|z\|>1,\end{cases}
\qquad \phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon),
\qquad f_\varepsilon=f*\phi_\varepsilon,
\]
with \(\varepsilon=1/50000\). Let \(y_0=x_0\), \(y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n)\), and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(\phi\) is a nonnegative \(C_c^1\) probability density with \(M_1=\int\|z\|\phi(z)\,dz=16/35\) and \(M_2=\int\|z\|^2\phi(z)\,dz=1/4\). The function \(f_\varepsilon\) is \(C^2\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon<\delta_4^\varepsilon<\delta_5^\varepsilon.
\]
Thus the distinct coupled F027 triangle construction has a \(C^2\) convex \(1\)-smooth realization of a consecutive concave block of length five.

## F034 · Conditional C2 mollification of the C004 length-three interpolation datum [verified]

Let \(\eta=99/50\), and define
\[
\begin{aligned}
x_0&=(0,0),&x_1&=(99/50,0),\\
x_2&=(3395237/12500000,-10799037/25000000),&
x_3&=(16726923/10000000,85667/390625),\\
x_4&=(6355033/12500000,-22859129/100000000),&
x_5&=(30114791/20000000,9956201/100000000).
\end{aligned}
\]
For \(0\le i\le4\), put \(g_i=(x_i-x_{i+1})/\eta\), and put
\[
(f_0,f_1,f_2,f_3,f_4)
=\left(0,-\frac{3991473}{50000000},-\frac{16549103}{100000000},
-\frac{12933977}{50000000},-\frac{4518259}{12500000}\right).
\]
Assume provisionally that these full data are interpolable: there exists a convex \(f:\mathbb R^2\to\mathbb R\) with \(1\)-Lipschitz gradient such that \(f(x_i)=f_i\) and \(\nabla f(x_i)=g_i\) for \(0\le i\le4\). Define
\[
\phi(z)=\begin{cases}\dfrac3\pi(1-\|z\|^2)^2,&\|z\|\le1,\\0,&\|z\|>1,\end{cases}
\qquad \phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon),
\qquad f_\varepsilon=f*\phi_\varepsilon,
\]
with \(\varepsilon=1/4000\). Let
\[
x_{n+1}=x_n-\eta\nabla f(x_n),\qquad
y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n),\qquad y_0=x_0,
\]
and write \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(f_\varepsilon\) is \(C^2\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon.
\]
More explicitly,
\[
\max_{0\le i\le4}\|g_i\|=1,\qquad
d_4=\frac{99}{109375},\qquad
E_4=\frac{99955048121}{98000000000000},\qquad
4E_4=\frac{99955048121}{24500000000000}.
\]
The three unsmoothed margins are
\[
\delta_1-\delta_0=\frac{583211}{100000000},\quad
\delta_2-\delta_1=\frac{376347}{50000000},\quad
\delta_3-\delta_2=\frac{959267}{100000000},
\]
and their respective differences from \(4E_4\) are
\[
\frac{42931646879}{24500000000000},\qquad
\frac{84454981879}{24500000000000},\qquad
\frac{135065366879}{24500000000000},
\]
all strictly positive. This theorem is conditional on the stated interpolation hypothesis; it does not assert that C004's data are interpolable.

## F035 · C-infinity mollification of the coupled length-five GD example [verified]

Let \(T=\operatorname{conv}\{(1,-4),(2,-3),(3,0)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,T)^2\), let \(\eta=199/100\), and let \(x_0=(-1,2)\). Define
\[
\phi(z)=
\begin{cases}
K^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\qquad
K=\pi\int_0^1 e^{-1/t}\,dt.
\]
For \(\varepsilon=1/300000\), put \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\) and \(f_\varepsilon=f*\phi_\varepsilon\). Let \(g=\nabla f\), \(g_\varepsilon=\nabla f_\varepsilon\), and define
\[
x_{n+1}=x_n-\eta g(x_n),\qquad y_{n+1}=y_n-\eta g_\varepsilon(y_n),\qquad y_0=x_0.
\]
Write \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon<\delta_4^\varepsilon<\delta_5^\varepsilon.
\]
Thus the coupled length-five construction has a \(C^\infty\) convex \(1\)-smooth realization with the same step size and initial point.

## F036 · C-infinity mollification of the F027 length-five coupled GD block [verified]

Let \(C=\operatorname{conv}\{(-3,-3),(-3,-2),(-2,1)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,C)^2\), let \(\eta=199/100\), and let \(x_0=(0,0)\). Define
\[
\phi(z)=\begin{cases}
K^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\qquad K=\pi\int_0^1 e^{-1/t}\,dt,
\]
and, for \(\varepsilon=1/50000\), put \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\) and \(f_\varepsilon=f*\phi_\varepsilon\). Let \(g=\nabla f\), \(g_\varepsilon=\nabla f_\varepsilon\), and define
\[
x_{n+1}=x_n-\eta g(x_n),\qquad y_{n+1}=y_n-\eta g_\varepsilon(y_n),\qquad y_0=x_0.
\]
Write \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(f_\varepsilon\) is \(C^\infty\), convex, \(1\)-smooth, and nonseparable in the displayed coordinates, \(\eta\in(7/4,2)\), and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon<\delta_4^\varepsilon<\delta_5^\varepsilon
\]
at the same initial point \(x_0\) and step size \(\eta\). Thus the mollified coupled two-dimensional function has a consecutive concave block of length six, equivalently five consecutive strict violations.

## F037 · C-infinity mollification preserves the F027 five-step coupled concave block [verified]

Let \(C=\operatorname{conv}\{(-3,-3),(-3,-2),(-2,1)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,C)^2\), let \(\eta=199/100\), and let \(x_0=(0,0)\). Define \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Put
\[
K=\pi\int_0^1 e^{-1/t}\,dt,\qquad
\phi(z)=\begin{cases}
K^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\]
and set \(\varepsilon=1/50000\), \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\), and \(f_\varepsilon=f*\phi_\varepsilon\). Let \(y_0=x_0\), \(y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n)\), and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(\phi\) is a nonnegative \(C_c^\infty\) probability density on \(\mathbb R^2\), its moments \(M_1=\int\|z\|\phi(z)\,dz\) and \(M_2=\int\|z\|^2\phi(z)\,dz\) satisfy \(M_1\le1\) and \(M_2\le1\), and \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth. The same \(\eta\) and \(x_0\) give
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<
\delta_3^\varepsilon<\delta_4^\varepsilon<\delta_5^\varepsilon.
\]
More explicitly, \(G=5/2\) bounds \(\|\nabla f(x_n)\|\) for \(0\le n\le6\). The F016 estimate with \(N=6\) gives \(d_6\le597/2500000\), \(E_6\le8087918609/12500000000000\), and \(4E_6\le8087918609/3125000000000<3/1000\), whereas all five F027 margins \(\delta_{n+1}-\delta_n\), \(0\le n\le4\), exceed \(3/1000\). Thus the distinct coupled F027 triangle construction has a \(C^\infty\) convex \(1\)-smooth realization of five consecutive strict convexity violations.

## F038 · Coupled quadrilateral-distance example with a length-three GD concave block [verified]

Let \(K=\operatorname{conv}\{A,B,C,D\}\subset\mathbb R^2\), where
\[
A=(0,-5),\qquad B=(2,-2),\qquad C=(4,2),\qquad D=(2,-1),
\]
let \(f(x)=\tfrac12\operatorname{dist}(x,K)^2\), let \(\eta=99/50\), and let \(x_0=(7,-10)\). Define \(x_{n+1}=x_n-\eta\nabla f(x_n)\) and \(\delta_n=f(x_n)-f(x_{n+1})\). Then \(K\) is a strictly convex quadrilateral, \(f\) is convex and \(1\)-smooth, and
\[
\delta_0=\frac{58239}{25000},\quad
\delta_1=\frac{405296003}{126953125},\quad
\delta_2=\frac{641606895609211}{165039062500000},\quad
\delta_3=\frac{1732422542866023111}{412597656250000000}.
\]
Consequently \(\delta_0<\delta_1<\delta_2<\delta_3\), so the discrete optimization curve has a consecutive concave block of length three with \(\eta\in(7/4,2)\). The function is genuinely coupled: it is neither separable nor a one-dimensional function of a linear coordinate. It is also not of the form \(\tfrac12\operatorname{dist}(x,T)^2\) for a triangle \(T\), because its zero set is the four-vertex set \(K\).

## F039 · Smooth convex log-sum-exp family with explicit Hessian and 1-smoothness criterion [verified]

Let \(d\ge1\), let \(a_1,\ldots,a_m\in\mathbb R^d\) be finitely many sites, and let \(\tau>0\) and \(c>0\). Define
\[
f(x)=c\left[\frac{\|x\|^2}{2}+\tau\log\sum_{i=1}^m\exp\!\left(\frac{\|a_i\|^2/2-\langle a_i,x\rangle}{\tau}\right)\right].
\]
Then \(f\) is \(C^\infty\) and convex. If
\[
b_i(x)=\frac{\|a_i\|^2/2-\langle a_i,x\rangle}{\tau},\qquad
w_i(x)=\frac{e^{b_i(x)}}{\sum_{j=1}^m e^{b_j(x)}},\qquad
\mu(x)=\sum_{i=1}^m w_i(x)a_i,
\]
and
\[
\Sigma(x)=\sum_{i=1}^m w_i(x)(a_i-\mu(x))(a_i-\mu(x))^{\mathsf T},
\]
then
\[
\nabla f(x)=c(x-\mu(x)),\qquad
\nabla^2 f(x)=c\left(I+\frac{\Sigma(x)}{\tau}\right).
\]
Consequently, if \(D=\max_{i,j}\|a_i-a_j\|\) and
\[
c\le\frac1{1+D^2/(4\tau)},
\]
then \(f\) is \(1\)-smooth.

## F040 · C004 exact rational interpolation datum for a coupled length-three GD block [verified]

Let \(\eta=99/50\), and let \(x_i\in\mathbb R^2\), \(g_i\in\mathbb R^2\), and \(f_i\in\mathbb R\) for \(0\le i\le4\) be
\[
\begin{array}{c|c|c|c}
i&x_i&g_i&f_i\\ \hline
0&(0,0)&(-1,0)&0\\
1&(99/50,0)&(21354763/24750000,1199893/5500000)&-3991473/50000000\\
2&(3395237/12500000,-10799037/25000000)&(-70053667/99000000,-651269/1980000)&-16549103/100000000\\
3&(16726923/10000000,85667/390625)&(58214483/99000000,44789881/198000000)&-12933977/50000000\\
4&(6355033/12500000,-22859129/100000000)&(-99733691/198000000,-3281533/19800000)&-4518259/12500000
\end{array}
\]
Then \(x_{i+1}=x_i-\eta g_i\) for \(0\le i\le3\). There exists a finite-valued convex function \(F:\mathbb R^2\to\mathbb R\) whose gradient exists everywhere and is \(1\)-Lipschitz, such that \(F(x_i)=f_i\) and \(\nabla F(x_i)=g_i\) for every \(0\le i\le4\). Thus \(F\) is convex and \(1\)-smooth (indeed \(C^1\)); no \(C^2\) regularity is asserted.

If \(X_0=x_0\), \(X_{n+1}=X_n-\eta\nabla F(X_n)\), and \(\delta_n=F(X_n)-F(X_{n+1})\), then \(X_i=x_i\) for \(0\le i\le4\), and
\[
\delta_0=\frac{3991473}{50000000},\qquad
\delta_1=\frac{8566157}{100000000},\qquad
\delta_2=\frac{9318851}{100000000},\qquad
\delta_3=\frac{5139059}{50000000}.
\]
The three successive margins are
\[
\delta_1-\delta_0=\frac{583211}{100000000}>0,\qquad
\delta_2-\delta_1=\frac{376347}{50000000}>0,\qquad
\delta_3-\delta_2=\frac{959267}{100000000}>0.
\]
Consequently \(\delta_0<\delta_1<\delta_2<\delta_3\), so the discrete optimization curve has a consecutive concave block of length three in dimension two with \(\eta\in(7/4,2)\). The datum is nonseparable: no function of the form \(u(x_1)+v(x_2)\) can interpolate it, because \(x_0\) and \(x_1\) have the same second coordinate but their second gradient components are \(0\) and \(1199893/5500000\), respectively.

## F041 · C-infinity mollification of the coupled quadrilateral-distance length-three example [verified]

Let \(K=\operatorname{conv}\{(0,-5),(2,-2),(4,2),(2,-1)\}\subset\mathbb R^2\), let \(f(x)=\tfrac12\operatorname{dist}(x,K)^2\), let \(\eta=99/50\), and let \(x_0=(7,-10)\). Define
\[
\phi(z)=
\begin{cases}
K_0^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\qquad
K_0=\pi\int_0^1 e^{-1/t}\,dt,
\]
and, for \(\varepsilon=1/2000\), define \(\phi_\varepsilon(z)=\varepsilon^{-2}\phi(z/\varepsilon)\) and \(f_\varepsilon=f*\phi_\varepsilon\). Let \(g=\nabla f\), \(g_\varepsilon=\nabla f_\varepsilon\), and define
\[
x_{n+1}=x_n-\eta g(x_n),\qquad
y_{n+1}=y_n-\eta g_\varepsilon(y_n),\qquad y_0=x_0.
\]
Write \(\delta_n=f(x_n)-f(x_{n+1})\) and \(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<\delta_3^\varepsilon.
\]
Thus the explicit quadrilateral-distance construction has a \(C^\infty\) convex \(1\)-smooth realization of a length-three consecutive concave block.

## F042 · Conditional C-infinity smoothing of the exact C005 tetrahedron-distance orbit [verified]

Let
\[
v_0=(1,-4,0),\quad v_1=(1,0,0),\quad v_2=(-1,-4,-2),\quad v_3=(3,4,1),
\]
let \(T=\operatorname{conv}\{v_0,v_1,v_2,v_3\}\), let \(P_T\) be the Euclidean projection onto \(T\), and let \(f(x)=\tfrac12\operatorname{dist}(x,T)^2\). Put \(\eta=199/100\). Define
\[
\begin{aligned}
p_0&=v_3,\\
p_1&=v_0+\frac{509}{575}(v_3-v_0),\\
p_2&=v_2+\frac{8490323}{10235000}(v_3-v_2),\\
p_3&=v_1+\frac{3718482227}{7164500000}(v_3-v_1),\\
p_4&=v_2+\frac{45037120249339}{63764050000000}(v_3-v_2),\\
p_5&=v_1+\frac{12473392859730041}{44634835000000000}(v_3-v_1),\\
p_6&=v_2+\frac{237546655728861810537}{397250031500000000000}(v_3-v_2).
\end{aligned}
\]
Let \(x_0=(6,5,-5)\) and define \(x_{n+1}=x_n-\eta(x_n-p_n)\) for \(0\le n\le6\). Assume the finite projection-table hypothesis
\[
P_T(x_n)=p_n\qquad(0\le n\le6).
\]
This assumption is part of the theorem; the theorem does not assert that the table is valid. Define
\[
x_{n+1}=x_n-\eta\nabla f(x_n),\qquad
\delta_n=f(x_n)-f(x_{n+1})\qquad(0\le n\le5).
\]
Under the projection-table hypothesis, \(f\) is convex and \(1\)-smooth, \(\|\nabla f(x_n)\|\le7\) for \(0\le n\le6\), and
\[
\begin{aligned}
\delta_0&=\frac{41963}{46000},&
\delta_1&=\frac{6017208588963}{4708100000000},\\
\delta_2&=\frac{45469808645918221323}{29331463000000000000},&
\delta_3&=\frac{327542620028664417389162271}{182735014490000000000000000},\\
\delta_4&=\frac{2232169408180702634733045693308319}{1138439140272700000000000000000000},&
\delta_5&=\frac{581383522370464119754302945518457552083}{283699033755956840000000000000000000000}.
\end{aligned}
\]
The five successive margins \(m_n=\delta_{n+1}-\delta_n\) are
\[
\begin{aligned}
m_0&=\frac{1722295538963}{4708100000000},\\
m_1&=\frac{7982599136678731323}{29331463000000000000},\\
m_2&=\frac{44265712164593898546872271}{182735014490000000000000000},\\
m_3&=\frac{191578885402123314398564744978319}{1138439140272700000000000000000000},\\
m_4&=\frac{25126905851833023178827958746024457283}{283699033755956840000000000000000000000}.
\end{aligned}
\]
In particular \(0<m_4\le m_3\le m_2\le m_1\le m_0\).

Now put
\[
K=4\pi\int_0^1 r^2\exp\!\left(-\frac1{1-r^2}\right)\,dr,
\qquad
\phi(z)=
\begin{cases}
K^{-1}\exp\!\left(-\dfrac1{1-\|z\|^2}\right),&\|z\|<1,\\
0,&\|z\|\ge1,
\end{cases}
\]
and, for \(\varepsilon=1/10000\), define
\[
\phi_\varepsilon(z)=\varepsilon^{-3}\phi(z/\varepsilon),\qquad
f_\varepsilon=f*\phi_\varepsilon.
\]
Let \(y_0=x_0\), \(y_{n+1}=y_n-\eta\nabla f_\varepsilon(y_n)\), and
\(\delta_n^\varepsilon=f_\varepsilon(y_n)-f_\varepsilon(y_{n+1})\). Then \(\phi\) is a nonnegative \(C_c^\infty(\mathbb R^3)\) probability density with
\(M_1=\int\|z\|\phi(z)\,dz\le1\) and \(M_2=\int\|z\|^2\phi(z)\,dz\le1\).
The function \(f_\varepsilon\) is \(C^\infty\), convex, and \(1\)-smooth, and
\[
\delta_0^\varepsilon<\delta_1^\varepsilon<\delta_2^\varepsilon<
\delta_3^\varepsilon<\delta_4^\varepsilon<\delta_5^\varepsilon.
\]
More explicitly, the finite-horizon estimate gives
\[
d_6\le\frac{597}{500000},\qquad
E_6\le\frac{4529418609}{500000000000},\qquad
4E_6\le\frac{4529418609}{125000000000},
\]
and
\[
m_4-4E_6\ge
\frac{14846972389036622573253274266024457283}
{283699033755956840000000000000000000000}>0.
\]
Thus, conditionally on the displayed projection table, the same \(T\), \(\eta\), and \(x_0\) have a \(C^\infty\) convex \(1\)-smooth realization of five consecutive strict convexity violations.

## F043 · Explicit C-infinity strongly convex log-sum-exp GD example with a length-two block [verified]

Let \(a_1=(0,0)\), \(a_2=(1,0)\), \(a_3=(14/15,1/3)\), \(\tau=12\), and \(c=48/49\). Define
\[
f(x_1,x_2)=\frac{48}{49}\left[\frac{x_1^2+x_2^2}{2}+12\log\left(1+e^{(1/2-x_1)/12}+e^{(221/450-(14/15)x_1-(1/3)x_2)/12}\right)\right].
\]
Let \(\eta=637/320\), let \(x_0=(28,11)\), and define \(x_{n+1}=x_n-\eta\nabla f(x_n)\). Then \(f\) is \(C^\infty\), convex, \(1\)-smooth, \(48/49\)-strongly convex, and nonseparable. It is not the squared distance to any polytope, and hence is not merely piecewise quadratic of that projection type. For \(\delta_n=f(x_n)-f(x_{n+1})\), one has \(\delta_0<\delta_1\); more precisely, \(\delta_1-\delta_0>5.47\). Thus this is a closed-form coupled example with a consecutive concave block of length two.
