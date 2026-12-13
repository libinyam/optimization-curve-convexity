# Newton fact statements

Fact numbers restart inside each project. `newton-tail` F010 is not the gradient-descent fact F010 in `notes/statements.md`. Only rows with status `verified` are premises. A `controller-revalidated` label means the fact was inside a passing controller full-proof revalidation whose completion record has `formal_certificate: false`. `independent-verifier-only` means the independent verifier recorded verdict `correct`, and that fact was not inside such a passing completion chain.

`newton-isolated` has no passing completion report in the archive. Earlier completion attempts were not accepted: one outcome was `fact_defect` on the later-revoked fact F008, and a later attempt was `stale` because it cited the revoked fact F017. The active target is still F019, accepted by the independent verifier together with its closure F005, F016, F015, F001, and F002.

Passing completion chains:

- `newton-tail`: F001, F004, F005, F008, F010, plus the original-problem bridge.
- `newton-concave`: F002, plus the original-problem bridge.
- `newton-concave-length`: F015, plus the original-problem bridge.
- `newton-concave-dimension`: F003, F013, F015, F017, F019, plus the original-problem bridge. F021 and F025 are outside this chain.


## newton-tail

### F001 · Scalar comparison 2R(lambda) <= omega(lambda) on [0,1/4] [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/tail/F001-0856bbeb578ace3f.md`](../../proofs/newton/tail/F001-0856bbeb578ace3f.md).

For every $\lambda\in[0,1/4]$, let $\omega(t)=t-\log(1+t)$ for $t\ge0$, let $\omega_*(s)=-s-\log(1-s)$ for $0\le s<1$, let $q(\lambda)=(\lambda/(1-\lambda))^2$, and let $R(\lambda)=\omega_*(q(\lambda))$, where $\log$ is the natural logarithm. Then $2R(\lambda)\le\omega(\lambda)$.

### F002 · Positivity of the quartic on [0,1/4] [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/tail/F002-3c9c0c8ce351a9d3.md`](../../proofs/newton/tail/F002-3c9c0c8ce351a9d3.md).

For every \(\lambda\in[0,1/4]\), the polynomial \(p(\lambda)=4\lambda^4-16\lambda^3+17\lambda^2-14\lambda+3\) is nonnegative.

### F003 · Closed form and exact polynomial reduction for the Newton-tail scalar bound [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/tail/F003-e7eaa08218b9410f.md`](../../proofs/newton/tail/F003-e7eaa08218b9410f.md).

For \(0\leq\lambda<1/2\), define
\[
q(\lambda)=\left(\frac{\lambda}{1-\lambda}\right)^2,\qquad
\omega(t)=t-\log(1+t),\qquad
\omega_*(s)=-s-\log(1-s),
\]
and \(R(\lambda)=\omega_*(q(\lambda))\). Then
\[
R(\lambda)=-\frac{\lambda^2}{(1-\lambda)^2}-\log(1-2\lambda)+2\log(1-\lambda).
\]
Moreover, for \(0\leq\lambda\leq 1/4\),
\[
2R(\lambda)\leq \frac{\lambda^4}{(1-\lambda)^2(1-2\lambda)},
\qquad
\omega(\lambda)\geq \frac{\lambda^2(3-2\lambda)}{6}.
\]
For \(0<\lambda\leq 1/4\), comparison of these two bounds is equivalent to
\[
p(\lambda):=4\lambda^4-16\lambda^3+17\lambda^2-14\lambda+3\geq 0.
\]
At \(\lambda=0\), \(2R(0)=\omega(0)=0\). Finally, \(p(\lambda)\geq 21/64>0\) on \([0,1/4]\), and consequently
\[
2R(\lambda)\leq\omega(\lambda)\qquad(0\leq\lambda\leq 1/4).

### F004 · Decrease comparison from nonnegative next residuals [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/tail/F004-809a2b89bd592b7b.md`](../../proofs/newton/tail/F004-809a2b89bd592b7b.md).

For every integer \(k\) and real numbers \(r_k,r_{k+1},r_{k+2}\) satisfying
\[
r_{k+1}\geq 0,\qquad r_{k+2}\geq 0,\qquad 2r_{k+1}\leq r_k,
\]
define \(\delta_j=r_j-r_{j+1}\). Then \(\delta_{k+1}\leq\delta_k\). This comparison requires no monotonicity of any sequence \(\lambda_j\) and no sign assumption on \(\delta_k\).

### F005 · Newton decrement invariance below 1/4 under attained exact line search [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/tail/F005-4561ab89cfb4dc95.md`](../../proofs/newton/tail/F005-4561ab89cfb4dc95.md).

Let \(f\) be a standard self-concordant function on an open convex domain \(\Omega\subseteq\mathbb R^d\), with positive definite Hessian and a minimizer \(x^\star\). Let \(d(x)=-\nabla^2f(x)^{-1}\nabla f(x)\), \(\lambda(x)=\sqrt{\nabla f(x)^\top\nabla^2f(x)^{-1}\nabla f(x)}\), and \(r(x)=f(x)-f(x^\star)\). Define
\[
\omega(t)=t-\log(1+t)\quad(t\ge0),\qquad
\omega_*(t)=-t-\log(1-t)\quad(0\le t<1),
\]
\[
q(\lambda)=\left(\frac{\lambda}{1-\lambda}\right)^2,\qquad
R(\lambda)=\omega_*(q(\lambda))\quad(0\le\lambda<1/2).
\]
Consider exact-line-search Newton iterates \(x_{k+1}=x_k+t_kd(x_k)\), where for each \(k\) the minimum of \(f(x_k+td(x_k))\) over \(t\ge0\) with \(x_k+td(x_k)\in\Omega\) is attained and \(t_k\) is a minimizer. Then
\[
\lambda_k\le\frac14\quad\Longrightarrow\quad\lambda_{k+1}\le\frac14.
\]
Consequently, if \(\lambda_N\le1/4\), then \(\lambda_k\le1/4\) for every \(k\ge N\). Attainment is used only to compare with the feasible competitor \(t=1\); neither uniqueness of the line-search minimizer nor \(t_k=1\) is assumed.

### F006 · Direct derivative certificate for the scalar residual comparison [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/tail/F006-4bc03c2584398e74.md`](../../proofs/newton/tail/F006-4bc03c2584398e74.md).

For every lambda in [0,1/4], 2 R(lambda) <= omega(lambda), where q(lambda)=(lambda/(1-lambda))^2, R(lambda)=omega_*(q(lambda)), omega(t)=t-log(1+t), and omega_*(t)=-t-log(1-t).

### F007 · Exact Newton line search can fail to be attained even for lambda < 1/4 [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/tail/F007-a3e14846e93db877.md`](../../proofs/newton/tail/F007-a3e14846e93db877.md).

Let
\[
\phi(s)=(s-1)^2+\frac14(s-1)^4,\qquad
x_0=\left(\frac{17}{16},\frac{33}{32}\right),\qquad
T=\frac{2049}{2048},
\]
\[
d=\left(-\frac{513}{8240},-\frac{2049}{65632}\right),\qquad
c=\frac{33794333}{67600960},\qquad
D=\{(x,y)\in\mathbb R^2:y-\tfrac12x>c\},
\]
and let \(f:D\to\mathbb R\) be \(f(x,y)=\phi(x)+\phi(y)\). Then \(f\) is a standard self-concordant function on the open convex domain \(D\), with positive definite Hessian and unique minimizer \((1,1)\). At \(x_0\), its Newton direction is \(d\), and its Newton decrement satisfies \(\lambda(x_0)^2\le 5/512<1/16\). The feasible nonnegative parameters on this Newton ray are exactly \(0\le t<T\). The restriction \(t\mapsto f(x_0+td)\) is strictly decreasing on \([0,T)\), and its infimum is the finite boundary limit \(\phi((x_0+td)_1)+\phi((x_0+td)_2)\), which is not attained. Thus exact line search need not be attained under the stated hypotheses, even when \(\lambda(x_0)<1/4\) and the full Newton step is feasible.

### F008 · Residual contraction for exact-line-search Newton below decrement 1/4 [controller-revalidated]

Predecessors: F001. Proof: [`proofs/newton/tail/F008-9a11455045393a70.md`](../../proofs/newton/tail/F008-9a11455045393a70.md).

Let \(f\) be a standard self-concordant function on an open convex domain \(\Omega\subseteq\mathbb R^d\), with positive definite Hessian and a minimizer \(x^\star\). Let \(d(x)=-\nabla^2f(x)^{-1}\nabla f(x)\), \(\lambda(x)=\sqrt{\nabla f(x)^\top\nabla^2f(x)^{-1}\nabla f(x)}\), and \(r_k=f(x_k)-f(x^\star)\). Define
\[
\omega(t)=t-\log(1+t)\quad(t\ge0),\qquad
\omega_*(t)=-t-\log(1-t)\quad(0\le t<1),
\]
\[
q(\lambda)=\left(\frac{\lambda}{1-\lambda}\right)^2,\qquad
R(\lambda)=\omega_*(q(\lambda))\quad(0\le\lambda<1/2).
\]
Consider exact-line-search Newton iterates \(x_{k+1}=x_k+t_kd(x_k)\), where for each \(k\) the minimum of \(f(x_k+td(x_k))\) over \(t\ge0\) with \(x_k+td(x_k)\in\Omega\) is attained and \(t_k\) is a minimizer. If \(\lambda_k\le1/4\), then
\[
2r_{k+1}\le r_k.
\]
The attainment assumption is used only to compare with the feasible competitor \(t=1\); uniqueness of the minimizing step and \(t_k=1\) are not assumed.

### F009 · Continuity, strict monotonicity, and threshold bound for the Newton-tail scalar function [independent-verifier-only]

Predecessors: F003, F001. Proof: [`proofs/newton/tail/F009-a454be6d42398972.md`](../../proofs/newton/tail/F009-a454be6d42398972.md).

Let \(\log\) denote the natural logarithm. Define
\[
\omega(t)=t-\log(1+t)\quad(t\ge0),\qquad
\omega_*(s)=-s-\log(1-s)\quad(0\le s<1),
\]
\[
q(\lambda)=\left(\frac{\lambda}{1-\lambda}\right)^2,\qquad
R(\lambda)=\omega_*(q(\lambda))\quad(0\le\lambda<1/2).
\]
Then \(R\) is continuous on \([0,1/2)\), in particular continuous at \(0\), and \(R(0)=0\). Moreover, \(R\) is strictly increasing on \([0,1/2)\), with
\[
R'(\lambda)=\frac{2\lambda^3}{(1-\lambda)^3(1-2\lambda)}>0
\qquad(0<\lambda<1/2).
\]
Finally, for every \(\lambda\in[0,1/4]\),
\[
R(\lambda)\le\omega(1/4).
\]

### F010 · Exact-line-search Newton tail convexity with threshold 1/4 [controller-revalidated]

Predecessors: F005, F008, F004. Proof: [`proofs/newton/tail/F010-007052e1516a4e07.md`](../../proofs/newton/tail/F010-007052e1516a4e07.md).

Let f be a standard self-concordant function on an open convex domain in R^d, with positive definite Hessian and a minimizer x^*, and suppose exact-line-search Newton iterates are well-defined with attained minimizing steps. Put r_k=f(x_k)-f(x^*) and delta_k=r_k-r_{k+1}. If lambda_N<=1/4, then delta_{k+1}<=delta_k for every integer k>=N.

### F011 · Ray-endpoint blow-up ensures attained Newton line search [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/tail/F011-ee6a288d4027e61f.md`](../../proofs/newton/tail/F011-ee6a288d4027e61f.md).

Let \(f\) be a standard self-concordant function on an open convex domain \(\Omega\subseteq\mathbb R^d\), with positive definite Hessian and a minimizer. Fix \(x\in\Omega\), let \(d=-\nabla^2f(x)^{-1}\nabla f(x)\), and put
\[
I=\{t\ge0:x+td\in\Omega\}=[0,T),\qquad T\in(0,\infty].
\]
If \(d=0\), then \(t=0\) minimizes \(f(x+td)\) on \(I\). If \(d\ne0\) and
\[
\lim_{t\uparrow T}f(x+td)=+\infty
\]
(with \(t\to\infty\) when \(T=\infty\)), then \(f(x+td)\) attains its minimum on \(I\). Consequently, if \(f\) is a barrier on \(\Omega\), meaning \(f(z)\to+\infty\) as \(z\to\partial\Omega\), then every Newton-ray line-search infimum is attained. The ray-local endpoint blow-up is sufficient; the global barrier assumption is stronger than necessary.


## newton-isolated

### F001 · Singular boundary limit of exact line search for the separable logarithmic function [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/isolated/F001-5c4f36556a58e503.md`](../../proofs/newton/isolated/F001-5c4f36556a58e503.md).

Let \(f(x,y)=x-\log x+y-\log y\) on \((0,\infty)^2\). Fix \(x>0\) with \(x\ne1\). For \(0<y<1\), let \(t_y\) be the exact line-search minimizer for the Newton step from \((x,y)\), and put
\[
q_y=x+t_yx(1-x),\qquad r_y=y+t_yy(1-y).
\]
Then, as \(y\to0^+\),
\[
t_y\to t(x):=\frac{T(x)-x}{x(1-x)},\qquad q_y\to T(x),\qquad \frac{r_y}{y}\to1+t(x),
\]
where
\[
T(x)=\begin{cases}
\dfrac{x^2+2-\sqrt{x^4+4}}2,&x>1,\\[4pt]
\dfrac{x^2+2+\sqrt{x^4+4}}2,&0<x<1.
\end{cases}
\]
Moreover, with \(h(u)=u-\log u\),
\[
f(q_y,r_y)-f(x,y)\to\Delta(x):=h(T(x))-h(x)-\log(1+t(x)).
\]
Thus the positive decrease \(f(x,y)-f(q_y,r_y)\) converges to \(-\Delta(x)\).

### F002 · Uniform finite-y perturbation of the boundary line-search map [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/isolated/F002-dff917688a194eee.md`](../../proofs/newton/isolated/F002-dff917688a194eee.md).

Let h(u)=u-log u for u>0 and f(x,y)=h(x)+h(y). For x>0, y>0, let t(x,y) be the exact nonnegative line-search step for f along (x(1-x),y(1-y)), and put X(x,y)=x(1+t(x,y)(1-x)), Y(x,y)=y(1+t(x,y)(1-y)), and delta(x,y)=f(x,y)-f(X(x,y),Y(x,y)). For x in I=(0,1) union (1,infinity), define T(x)=(x^2+2-sgn(x-1)*sqrt(x^4+4))/2, tau(x)=(T(x)-x)/(x(1-x)), and D(x)=h(x)-h(T(x))+log(1+tau(x)). If K is a compact subset of I, then there are eta_K>0 and C_K<infinity such that, for every x in K and 0<y<=eta_K, the exact step exists uniquely and satisfies |t(x,y)-tau(x)|<=C_K*y, |X(x,y)-T(x)|<=C_K*y, Y(x,y)<=C_K*y, and |delta(x,y)-D(x)|<=C_K*y.

### F003 · Strict limiting decrease alternation at any boundary period-two orbit [independent-verifier-only]

Predecessors: F001. Proof: [`proofs/newton/isolated/F003-1415f980aa432146.md`](../../proofs/newton/isolated/F003-1415f980aa432146.md).

Let T, t, and h be as in the verified singular-limit fact, and define the positive limiting decrease D(x)=h(x)-h(T(x))+\log(1+t(x)). If a>1>b>0 satisfy T(a)=b and T(b)=a, then D(a)<D(b).

### F004 · Uniform singular boundary limit on compact subsets of x>1 [independent-verifier-only]

Predecessors: F001. Proof: [`proofs/newton/isolated/F004-e966cb50a02a6ef8.md`](../../proofs/newton/isolated/F004-e966cb50a02a6ef8.md).

Let \(f(x,y)=x-\log x+y-\log y\). For \(x>1\) and \(0<y<1\), let \(t_y(x)\) be the exact line-search minimizer for the Newton step from \((x,y)\), and put
\[
q_y(x)=x+t_y(x)x(1-x),\qquad r_y(x)=y+t_y(x)y(1-y).
\]
Define
\[
T(x)=\frac{x^2+2-\sqrt{x^4+4}}2,\qquad
t(x)=\frac{T(x)-x}{x(1-x)},
\]
\[
h(u)=u-\log u,\qquad
\Delta(x)=h(T(x))-h(x)-\log(1+t(x)).
\]
For every compact set \(K\subset(1,\infty)\), as \(y\to0^+\) the convergences
\[
t_y(x)\to t(x),\qquad q_y(x)\to T(x),\qquad
f(q_y(x),r_y(x))-f(x,y)\to\Delta(x)
\]
are uniform for \(x\in K\). Equivalently, the positive decrease \(f(x,y)-f(q_y(x),r_y(x))\) converges uniformly to \(-\Delta(x)\).

### F005 · Exact boundary two-cycle and corrected strict decrease inequality [independent-verifier-only]

Predecessors: F001. Proof: [`proofs/newton/isolated/F005-4455630b645ba25e.md`](../../proofs/newton/isolated/F005-4455630b645ba25e.md).

For \(x>0\), \(x\ne1\), define
\[
T(x)=\begin{cases}
(x^2+2-\sqrt{x^4+4})/2,&x>1,\\
(x^2+2+\sqrt{x^4+4})/2,&0<x<1,
\end{cases}
\qquad
t(x)=\frac{T(x)-x}{x(1-x)}.
\]
Let \(h(u)=u-\log u\), and define the actual limiting decrease and its negative by
\[
\delta(x)=h(x)-h(T(x))+\log(1+t(x)),\qquad
\Delta(x)=-\delta(x)=h(T(x))-h(x)-\log(1+t(x)).
\]
There exist \(a>2\) and \(b\in(83/100,5/6)\) such that
\[
a+b=1+\sqrt5,\qquad ab=2,\qquad T(a)=b,\qquad T(b)=a.
\]
Explicitly, with \(s=1+\sqrt5\),
\[
a=\frac{s+\sqrt{2\sqrt5-2}}2,\qquad
b=\frac{s-\sqrt{2\sqrt5-2}}2.
\]
Moreover \(b^4-2b^3-4b+4=0\), and
\[
\delta(b)-\delta(a)
=4\left(\log\frac ab-\frac{a-b}{2}\right)>0.
\]
Thus the actual limiting decreases satisfy \(\delta(a)<\delta(b)\); with the sign convention \(\Delta=-\delta\), the correct inequality is \(\Delta(a)>\Delta(b)\).

### F006 · Existence of a boundary period-two orbit via a quartic root [independent-verifier-only]

Predecessors: F001. Proof: [`proofs/newton/isolated/F006-4a393c2f5a47123b.md`](../../proofs/newton/isolated/F006-4a393c2f5a47123b.md).

Let \(T\) be the boundary map verified in F001 (fact ID `5c4f36556a58e503`): \(T(x)=(x^2+2-\sqrt{x^4+4})/2\) for \(x>1\) and \(T(x)=(x^2+2+\sqrt{x^4+4})/2\) for \(0<x<1\). There exists \(u\in(4159/5000,104/125)\) such that, with \(x=2/u\), one has \(x>1\) and
\[
T(x)=u,\qquad T(u)=x.
\]
Thus the boundary map has a period-two orbit, and the product of its two coordinates is \(xu=2\).

### F009 · Explicit invariant compact cycle neighborhood and small-y step bounds [independent-verifier-only]

Predecessors: F002, F005. Proof: [`proofs/newton/isolated/F009-804260061cf0b436.md`](../../proofs/newton/isolated/F009-804260061cf0b436.md).

Let \(h(u)=u-\log u\), \(f(x,y)=h(x)+h(y)\), and \(I=(0,1)\cup(1,\infty)\). For \(x\in I\), put
\[
T(x)=\frac{x^2+2-\operatorname{sgn}(x-1)\sqrt{x^4+4}}2,
\qquad \tau(x)=\frac{T(x)-x}{x(1-x)}.
\]
Let \(s=1+\sqrt5\), and let
\[
a=\frac{s+\sqrt{2\sqrt5-2}}2,\qquad
b=\frac{s-\sqrt{2\sqrt5-2}}2
\]
be the exact cycle from F005. Thus \(a>2\), \(b\in(83/100,5/6)\), \(ab=2\), \(T(a)=b\), and \(T(b)=a\). Define
\[
K=[2,3]\cup[3/4,9/10].
\]
Then the following compact-set and step bounds hold.

1. \(K\) is a compact subset of \(I\), contains \(a,b\), has distance \(1/10\) from \(1\), and satisfies \(T(K)\subseteq K\). Hence every finite alternating orbit segment \(a,b,a,b,\ldots\) lies in \(K\).

2. For \(x\in[2,3]\),
\[
\frac13\le \tau(x)\le 1,
\]
and for \(x\in[3/4,9/10]\),
\[
\frac{22}{5}\le \tau(x)\le 25.
\]
In particular \(0<\tau(x)\le25\) on \(K\). At the cycle,
\[
\frac1a<\tau(a)<\frac1{a-1},
\qquad
\frac{40000}{4233}<\tau(b)<\frac{1431}{125}.
\]

3. F002 applies to this \(K\): there are \(\eta>0\) and \(C<\infty\) such that for every \(x\in K\) and \(0<y\le\eta\), the exact nonnegative line-search step \(t(x,y)\) exists uniquely and satisfies \(|t(x,y)-\tau(x)|\le Cy\). For every \(x\in K\) and \(0<y\le\min(\eta,1)\), its small-coordinate update obeys
\[
Y(x,y)=y\bigl[1+t(x,y)(1-y)\bigr]\le (26+Cy)y.
\]
Consequently, if also \(Cy\le1\), then \(Y(x,y)\le27y\). Along any finite exact trajectory \((x_j,y_j)\) for which \(x_j\in K\) and \(0<y_j\le\min(\eta,1,1/C)\) at each step, it follows that \(y_{j+1}\le27y_j\).

### F012 · Exact cycle step and decrease formulas with a fixed one-quarter gap [independent-verifier-only]

Predecessors: F001, F003, F005. Proof: [`proofs/newton/isolated/F012-ec3c282feae527bd.md`](../../proofs/newton/isolated/F012-ec3c282feae527bd.md).

Let T, t, h, and Delta be as in F001 (fact ID 5c4f36556a58e503), so Delta(x)=h(T(x))-h(x)-log(1+t(x)), and put D(x)=-Delta(x)=h(x)-h(T(x))+log(1+t(x)). Let a>1>b>0 be the exact boundary two-cycle supplied by F005 (fact ID 4455630b645ba25e). Thus, with
s=1+sqrt(5), r=sqrt(2*sqrt(5)-2),
a=(s+r)/2, b=(s-r)/2,
we have ab=2, a+b=s, T(a)=b, and T(b)=a. Define u=a/b, c_a=1+t(a), and c_b=1+t(b). Then
u=a^2/2=s(2+r)/4,
t(a)=r/(a(a-1)), t(b)=r/(b(1-b)),
c_a=b/(a(a-1)(1-b)), c_b=a/(b(a-1)(1-b)),
D(a)=r-log(u)+log(c_a),
D(b)=-r+log(u)+log(c_b).
In particular,
D(b)-D(a)=4*log(u)-2*r > 1/4.
Equivalently, in F001's signed-change convention, Delta(a)-Delta(b)>1/4. This is a fixed quantitative margin for the strict alternation D(a)<D(b) proved in F003 (fact ID 1415f980aa432146).

### F015 · Isolated failure counting from strict even-odd alternation [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/isolated/F015-426b8f0617676b51.md`](../../proofs/newton/isolated/F015-426b8f0617676b51.md).

Let \(\delta_0,\delta_1,\delta_2,\ldots\) be a real sequence, and let \(M\ge1\) be an integer. Assume that
\[
\delta_{2j}<\delta_{2j+1}\quad\text{and}\quad \delta_{2j+1}>\delta_{2j+2}
\qquad(0\le j\le M-1).
\]
Call a nonnegative integer \(n\) a failure index if \(\delta_n<\delta_{n+1}\). Then the failure indices in \(\{0,1,\ldots,2M-1\}\) are exactly
\[
\{0,2,4,\ldots,2M-2\}=\{2j:0\le j\le M-1\}.
\]
Consequently there are at least \(M\) failure indices, and each counted index \(n=2j\) is isolated in the following precise sense: \(\delta_n<\delta_{n+1}>\delta_{n+2}\), and, when \(n>0\), also \(\delta_{n-1}>\delta_n\). In particular, no two counted failure indices are consecutive, and no counted index belongs to a consecutive strict-increase block of failure comparisons.

### F016 · Finite-horizon shadowing of a separated boundary two-cycle [independent-verifier-only]

Predecessors: F001, F002, F005. Proof: [`proofs/newton/isolated/F016-104dd8d5d001101a.md`](../../proofs/newton/isolated/F016-104dd8d5d001101a.md).

Let \(f(x,y)=x-\log x+y-\log y\) on \((0,\infty)^2\), and let \(z_k=(x_k,y_k)\) be an exact-line-search Newton trajectory. Use the verified boundary notation of F002 (fact ID `dff917688a194eee`) and F005 (fact ID `4455630b645ba25e`): \(T\), \(\tau\), \(D\), and \(\delta(x,y)\) have the meanings given in F002, while F005's one-variable \(\delta(x)\) agrees with \(D(x)\) because its \(t(x)\) is F002's \(\tau(x)\). Assume that \(a>1>b>0\) satisfy \(T(a)=b\), \(T(b)=a\), and
\[
0<D(a)<D(b).
\]
Fix an integer \(M\ge1\) and a number \(\varepsilon>0\) with
\(3\varepsilon<D(b)-D(a)\). Then there exist open intervals
\(U_a\ni a\), \(U_b\ni b\), numbers \(0<y_*<\eta<1\), and a constant
\(0<T_*<\infty\) such that, for every \(x_0\in U_a\) and every
\(0<y_0<y_*\), the exact-line-search trajectory is defined through
\(z_{2M+1}\). For its exact steps \(t_k\), for \(0\le k\le2M\), one has
\[
x_{2j}\in U_a\quad(0\le j\le M),\qquad
x_{2j+1}\in U_b\quad(0\le j\le M),
\]
and
\[
0<y_k<\eta\quad(0\le k\le2M+1),\qquad
0<t_k<T_*\quad(0\le k\le2M).
\]
Writing
\(\delta_k=f(z_k)-f(z_{k+1})\),
\[
|\delta_{2j}-D(a)|<\varepsilon,\qquad
|\delta_{2j+1}-D(b)|<\varepsilon
\]
for all applicable indices \(0\le2j,2j+1\le2M\). In particular,
\[
\delta_{2j}<\delta_{2j+1}\quad(0\le j<M),
\qquad
\delta_{2j+1}>\delta_{2j+2}\quad(0\le j<M).
\]
Thus the first \(2M\) decreases alternate strictly between values close
to \(D(a)\) and values close to \(D(b)\). The threshold \(y_*\) may
depend on \(M\); the statement makes no infinite-time shadowing claim.

### F019 · Unbounded isolated exact-line-search failures via the active F016+F015 backup [independent-verifier-only]

Predecessors: F005, F016, F015. Proof: [`proofs/newton/isolated/F019-81d4aa572804357d.md`](../../proofs/newton/isolated/F019-81d4aa572804357d.md).

For \(f(x,y)=x-\log x+y-\log y\) on \((0,\infty)^2\), let
\[
z_{k+1}=z_k+t_kd(z_k),\qquad d(x,y)=(x(1-x),y(1-y)),
\]
where \(t_k\) is the exact nonnegative line-search minimizing step, and put
\(\delta_k=f(z_k)-f(z_{k+1})\). A nonnegative integer \(n\) is a failure
index if \(\delta_n<\delta_{n+1}\). It is isolated if
\[
\delta_n<\delta_{n+1}>\delta_{n+2},
\]
and, when \(n>0\), also \(\delta_{n-1}>\delta_n\).

For every integer \(M\ge1\), there exists an initial point
\(z_0\in(0,\infty)^2\) whose exact-line-search Newton trajectory has at
least \(M\) failure indices. More precisely, that trajectory has \(M\)
distinct isolated failure indices. Consequently, the number of failure
indices on one trajectory is unbounded as the initial point varies.


## newton-concave

### F001 · Sharp scalar decrease and step-length bounds for exact-line Newton steps [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F001-4af0800ca77b5258.md`](../../proofs/newton/concave/F001-4af0800ca77b5258.md).

Let f be standard self-concordant on an open convex domain D⊆R^d, in the convention |D^3 f(x)[v,v,v]| ≤ 2 (v^T ∇^2 f(x) v)^(3/2). Fix z∈D with positive definite Hessian and nonzero Newton decrement λ = (∇f(z)^T ∇f(z)^(-1) ∇f(z))^(1/2). Let d = -∇^2 f(z)^(-1)∇f(z), and suppose the exact line minimum along z+t d, t≥0, is attained at t_*>0. Put a = λ t_* and δ = f(z)-f(z+t_* d). Then
(1) λ/(1+λ) ≤ a; if λ<1, also a ≤ λ/(1-λ).
(2) λ - log(1+λ) ≤ δ. If λ<1, then also δ ≤ -λ - log(1-λ).
Both decrease bounds are sharp in the class of one-dimensional standard self-concordant functions with an attained line minimum.

### F002 · Explicit three-dimensional self-concordant Newton counterexample [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/concave/F002-208761b7fc65b020.md`](../../proofs/newton/concave/F002-208761b7fc65b020.md).

There exists a standard self-concordant function on an open convex domain, with positive definite Hessian everywhere and an attained minimum, for which exact-line-search Newton's method has a consecutive concave block. Explicitly, take
\[
D=(0,\infty)^3,\qquad a=(1600,1/25000,32),\qquad
f(x_1,x_2,x_3)=\sum_{i=1}^3(a_i x_i-\log x_i),
\]
and start at
\[
z_0=(17/10000,\;3/4,\;23/500).
\]
For the exact-line-search Newton trajectory, with \(\delta_k=f(z_k)-f(z_{k+1})\), one has
\[
\delta_0<\delta_1<\delta_2.
\]
Thus the answer to the project question is affirmative, and \(n=0\) is a consecutive concave block.

### F003 · Explicit two-dimensional self-concordant exact-line-search counterexample [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F003-1450bb3147d0c026.md`](../../proofs/newton/concave/F003-1450bb3147d0c026.md).

There exist a standard self-concordant function on $\mathbb R^2$ with positive definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton trajectory has a consecutive concave block. Explicitly, let
\[
\phi(u)=urctan u-rac12\log(1+u^2),\qquad
f(x,y)=rac{x^2+y^2}{100}-rac32x+7y+\phi(x)+\phi(y),
\]
where $\log$ is the natural logarithm. For $z_0=(-10,0)$ and the exact-line-search Newton iterates specified in the problem, the first three decreases satisfy $\delta_0<\delta_1<\delta_2$.

### F004 · Log-cosh self-concordance correction and explicit failure of L001 hypothesis [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F004-0dffbb392ed4a6ca.md`](../../proofs/newton/concave/F004-0dffbb392ed4a6ca.md).

Use the convention that a \(C^3\) function \(f\) with positive definite Hessian on an open convex set \(D\subseteq\mathbb R^d\) is standard self-concordant if
\[
|D^3f(x)[v,v,v]|\le 2\bigl(v^T\nabla^2f(x)v\bigr)^{3/2}
\qquad(x\in D,\ v\in\mathbb R^d).
\]
Under this convention:
(a) \(\log\cosh\) is not standard self-concordant on \(\mathbb R\), and arbitrary positive scalar multiplication does not preserve standard self-concordance.
(b) Finite sums of standard self-concordant functions on a common open convex domain are standard self-concordant; adding a positive-semidefinite quadratic preserves the property; and multiplying by a scalar \(c\ge1\) preserves the property.
(c) The function from lead L001,
\[
f_L(x,y)=\frac{909}{100}\log\cosh x+\frac{2757}{100}\log\cosh y
+\frac{11}{100}x^2+\frac{78}{25}y^2+\frac{23}{20}xy,
\]
is not standard self-concordant on \(\mathbb R^2\). Nevertheless its quadratic matrix
\[
Q=\begin{pmatrix}11/100&23/40\\23/40&78/25\end{pmatrix}
\]
is positive definite: \(Q_{11}=11/100>0\) and \(\det Q=503/40000>0\); equivalently \(2Q\) has determinant \(503/10000=0.0503>0\).

### F005 · L001 log-cosh quadratic candidate fails standard self-concordance [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F005-28e788199c5b2455.md`](../../proofs/newton/concave/F005-28e788199c5b2455.md).

Let
\[
f_L(x,y)=\frac{909}{100}\log\cosh x+\frac{2757}{100}\log\cosh y
+\frac{11}{100}x^2+\frac{78}{25}y^2+\frac{23}{20}xy
\]
on \(\mathbb R^2\). This function is not standard self-concordant. More precisely, at \(z=(4,6)\) and for \(v=(1,-1/5)\),
\[
|D^3f_L(z)[v,v,v]|>2\bigl(v^T\nabla^2f_L(z)v\bigr)^{3/2}.
\]
Thus the candidate in lead L001 does not satisfy the self-concordance hypothesis of the project problem.

### F006 · Explicit two-dimensional self-concordant counterexample with certified decreases [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F006-7b0fd2db33424c59.md`](../../proofs/newton/concave/F006-7b0fd2db33424c59.md).

There exist a standard self-concordant function on $\mathbb R^2$ with positive definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton trajectory has a consecutive concave block. Explicitly, let
\[
\phi(u)=u\arctan u-\frac12\log(1+u^2),\qquad
f(x,y)=\frac{x^2+y^2}{100}-\frac32x+7y+\phi(x)+\phi(y),
\]
where $\log$ is the natural logarithm. For $z_0=(-10,0)$ and the exact-line-search Newton iterates specified in the problem, the first three decreases satisfy $\delta_0<\delta_1<\delta_2$.

### F007 · Explicit self-concordant triangle barrier with a consecutive concave block [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave/F007-9ffe808970af211a.md`](../../proofs/newton/concave/F007-9ffe808970af211a.md).

Let
\[
D=\{(x,y)\in\mathbb R^2:x>0,\ y>0,\ x+y<1\},
\qquad
f(x,y)=\frac{17}{2}x-19y-\log x-\log y-\log(1-x-y).
\]
Then \(f\) is a standard self-concordant function on \(D\), its Hessian is positive definite everywhere on \(D\), and it attains its minimum on \(D\). If exact-line-search Newton's method is started at
\[
z_0=\left(\frac{13}{50},\frac{67}{10000}\right)
\]
and \(\delta_k=f(z_k)-f(z_{k+1})\), then the following rigorous bounds hold:
\[
1.08202753<\delta_0<1.08202755,\qquad
6.01389172<\delta_1<6.01389174,\qquad
10.7246174<\delta_2<10.7246205.
\]
Consequently \(\delta_0<\delta_1<\delta_2\). Thus a consecutive concave block exists, in dimension \(d=2\) and with \(n=0\).


## newton-concave-length

### F001 · Length-three consecutive concave block for a separable logarithmic barrier [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F001-fd9ed0bad284d3d3.md`](../../proofs/newton/concave-length/F001-fd9ed0bad284d3d3.md).

Let \(f(x)=\sum_{i=1}^3(x_i-\log x_i)\) on \(D=(0,\infty)^3\), and let \(z_0=(68/25,\,3/100000,\,184/125)\). For exact-line-search Newton iterates \(z_{k+1}=z_k+t_kd(z_k)\), with \(\delta_k=f(z_k)-f(z_{k+1})\), the first four line-search minima are attained and
\[
\delta_0<\delta_1<\delta_2<\delta_3.
\]
Thus there is a consecutive concave block of length \(3\).

### F002 · Explicit standard self-concordant example with a length-three concave block [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F002-5ed6503398ad1ac3.md`](../../proofs/newton/concave-length/F002-5ed6503398ad1ac3.md).

There exist a standard self-concordant function \(f\) with positive definite Hessian on an open convex domain, an initial point, and an index \(n\) for which exact-line-search Newton's method has a consecutive concave block of length at least \(3\). Explicitly, on \(D=(0,\infty)^3\), take
\[
f(x)=1600x_1-\log x_1+\frac{x_2}{25000}-\log x_2+32x_3-\log x_3,
\qquad z_0=\left(\frac{17}{10000},\frac34,\frac{23}{500}\right).
\]
If \(\delta_k=f(z_k)-f(z_{k+1})\) denotes the exact-line-search Newton decreases along this trajectory, then
\[
\delta_0<\delta_1<\delta_2<\delta_3.
\]
In particular, the block at \(n=0\) has length \(L=3\).

### F003 · A certified consecutive concave block of length 3 [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F003-68b43fda2e2c321b.md`](../../proofs/newton/concave-length/F003-68b43fda2e2c321b.md).

Let $F(q)=\sum_{i=1}^3(q_i-\log q_i)$ on $D=(0,\infty)^3$, let $q^{(0)}=(68/25,\,3/100000,\,184/125)$, and let $q^{(k+1)}$ be obtained from $q^{(k)}$ by one exact-line-search Newton step for $F$ (the steps below are certified to exist and be attained). If $\delta_k=F(q^{(k)})-F(q^{(k+1)})$, then
$$\delta_0<\delta_1<\delta_2<\delta_3.$$
Thus there exist a standard self-concordant function with positive definite Hessian and an attained minimum, an initial point, and an index whose consecutive concave block has length at least $3$.

### F004 · Sharp scalar exact-line-search step and decrease bounds [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F004-552c4cdcc8540476.md`](../../proofs/newton/concave-length/F004-552c4cdcc8540476.md).

Let f be standard self-concordant on an open convex domain D, with positive definite Hessian H_f. Fix z in D, put g=\nabla f(z), d=-H_f(z)^{-1}g, and suppose \lambda=g^T H_f(z)^{-1}g>0. Suppose the exact line minimum over feasible t\ge0 is attained at z+td with t>0, and define \delta=f(z)-f(z+td), r=\sqrt{\lambda}, and a=rt. Then
\[
\frac{r}{1+r}\le a,\qquad r-\log(1+r)\le\delta.
\]
If r<1, then also
\[
a\le\frac{r}{1-r},\qquad \delta\le-\log(1-r)-r.
\]
All four bounds are sharp in the scalar class.

### F005 · Scalar decreases are unbounded at fixed Newton decrement at least one [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F005-2b10b8851727ecc8.md`](../../proofs/newton/concave-length/F005-2b10b8851727ecc8.md).

For every real r\ge1 and every M>0, there exist a one-dimensional standard self-concordant function \psi on an open interval, a point 0 in that interval, and an attained exact-line-search minimum \psi(a) such that \psi(0)=0, \psi'(0)=-r, \psi''(0)=1, and
\[
\psi(0)-\psi(a)>M.
\]
Thus, when the Newton decrement \lambda=r^2 is at least 1, the exact-line-search decrease has no finite upper bound depending only on \lambda.

### F006 · Pointwise products of standard self-concordant log-barriers need not be self-concordant [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F006-980ccaa8c7e03dba.md`](../../proofs/newton/concave-length/F006-980ccaa8c7e03dba.md).

Let \(h(x)=x-\log x\) on \((0,\infty)\). Then \(h\) is standard self-concordant, has positive definite Hessian, and attains its minimum. Nevertheless, the pointwise product
\[
F(x,y)=h(x)h(y)
\]
is not standard self-concordant on \((0,\infty)^2\). In particular, standard self-concordance is not preserved by this natural product construction.

### F009 · Terminal-tie augmentation by a synchronized log-barrier gadget [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F009-40d232cf36c5ceaf.md`](../../proofs/newton/concave-length/F009-40d232cf36c5ceaf.md).

Let \(K\ge3\), let \(\mathcal F(x)=\sum_{i=1}^d(x_i-\log x_i)\) on \((0,\infty)^d\), and let \(p\in(0,\infty)^d\) be a nonstationary initial point whose first \(K\) exact-line-search Newton steps are attained. Write \(t_0(p),\ldots,t_{K-1}(p)\) for their step lengths, set \(T(p)=(t_0(p),\ldots,t_{K-1}(p))\), and write \(\delta_0(p),\ldots,\delta_{K-1}(p)\) for the corresponding decreases. Assume:

1. The decreases satisfy \(\delta_0(p)<\delta_1(p)<\cdots<\delta_{K-2}(p)=\delta_{K-1}(p)\).
2. There is a \(C^1\) curve \(p(s)\) with \(p(0)=p\), \(T(p(s))=T(p)\), and
\[
\left.\frac{d}{ds}\bigl(\delta_{K-1}(p(s))-\delta_{K-2}(p(s))\bigr)\right|_{s=0}>0.
\]

Then, for all sufficiently small \(s>0\), there is \(0<\lambda\le1\) such that the standard self-concordant function
\[
F_{s,\lambda}(x,y)=\mathcal F(x)+\lambda\mathcal F(y)
\]
on \((0,\infty)^{2d}\), started at \((p,p(s))\), has attained exact-line-search Newton steps with the same first \(K\) step lengths and decreases
\[
\Delta_k=\delta_k(p)+\lambda\delta_k(p(s)).
\]
For sufficiently small \(s>0\) and every \(0<\lambda\le1\),
\[
\Delta_0<\Delta_1<\cdots<\Delta_{K-2}<\Delta_{K-1}.
\]
Thus a block of length \(K-2\) with a tied next decrease can be augmented to a strict block of length \(K-1\) whenever the stated fiber nondegeneracy condition holds.

### F010 · Exact Newton line-search equations for separable weighted logarithms [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F010-003019d0e2e0a986.md`](../../proofs/newton/concave-length/F010-003019d0e2e0a986.md).

Let \(d\ge1\), let \(a_1,\ldots,a_d>0\), and define \(f(x)=\sum_{i=1}^d(a_i x_i-\log x_i)\) on \(D=(0,\infty)^d\). Then \(f\) is standard self-concordant, its Hessian is positive definite everywhere, and its unique minimum is attained at \(x_i^*=1/a_i\). For any nonoptimal \(x\in D\), put \(u_i=a_i x_i\), \(r_i=u_i-1\), and
\[
F_x(t)=\sum_{i=1}^d r_i\left(\frac{1}{1-t r_i}-u_i\right).
\]
On the feasible interval \(0\le t<T\), where \(T=\min_{r_i>0}1/r_i\) and \(T=+\infty\) if every \(r_i\le0\), the exact-line-search Newton step is \(x_i^+=x_i(1-t_*r_i)\), where \(t_*>0\) is the unique root of \(F_x(t)=0\). The attained decrease is
\[
f(x)-f(x^+)=\sum_{i=1}^d\left(t_*u_i r_i+\log(1-t_*r_i)\right).
\]
If \(x=x^*\), the Newton direction is zero and the decrease is zero.

### F011 · A certified consecutive concave block of length 5 [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F011-95bbe268bba72566.md`](../../proofs/newton/concave-length/F011-95bbe268bba72566.md).

Let $F(q)=\sum_{i=1}^6(q_i-\log q_i)$ on $D=(0,\infty)^6$, and start at the exact rational point
$$q^{(0)}=(1.18420069933,\ 1.37362554017,\ 3.88661847530,\ 0.0000477406802888,\ 0.000238955417262,\ 0.0000000000782091453).$$
Let $q^{(k+1)}$ be obtained from $q^{(k)}$ by one exact-line-search Newton step for $F$; the first six such steps are certified below to exist and be attained. With $\delta_k=F(q^{(k)})-F(q^{(k+1)})$, one has
$$\delta_0<\delta_1<\delta_2<\delta_3<\delta_4<\delta_5.$$
Thus a consecutive concave block of length at least $5$ exists for exact-line-search Newton on a standard self-concordant function with positive definite Hessian and an attained minimum.

### F012 · A standard self-concordant exact-line-search Newton example with a length-10 concave block [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F012-ce5bd485c81a6975.md`](../../proofs/newton/concave-length/F012-ce5bd485c81a6975.md).

A consecutive concave block of length \(10\) exists. More explicitly, let \(D=(0,\infty)^{10}\), let
\[
c=(10.993726970452796,\ 1977.2599663706103,\ 39.07403262891344,\ 1.176485246993498,\ 7173.19745044093,\ 3.5221900697877513,\ 663.1292919187993,\ 3985.9675015240173,\ 2026.4442437880682,\ 5391.14731672491),
\]
and define
\[
f(x)=\sum_{i=1}^{10}c_i(x_i-\log x_i),\qquad
z_0=(25.73733978369739,\ 9.478424315925697\cdot10^{-8},\ 1.051212007122044\cdot10^{-7},\ 743.2178241837349,\ 4.5110627436664315,\ 71.00831953495165,\ 2.0281575940350667,\ 2.1866911379525845\cdot10^{-8},\ 5.644869341723045\cdot10^{-9},\ 1.497875256182342\cdot10^{-6}).
\]
All displayed decimals are exact rationals. Then \(f\) is standard self-concordant on \(D\), its Hessian is positive definite, and \(f\) attains its unique minimum at \((1,\ldots,1)\). For exact-line-search Newton's method started at \(z_0\), the first eleven line-search minima are attained and their decreases satisfy
\[
\delta_0<\delta_1<\cdots<\delta_{10}.
\]
Thus the block at \(n=0\) has length \(10\).

### F013 · A certified consecutive concave block of length 6 [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F013-699b7ddaae3e686b.md`](../../proofs/newton/concave-length/F013-699b7ddaae3e686b.md).

Let $F(q)=\sum_{i=1}^7(q_i-\log q_i)$ on $D=(0,\infty)^7$, and start at the exact rational point
$$q^{(0)}=(1.09321078985175,\ 1.59219485696287,\ 3.59177842900537,\ 0.0000477975948965,\ 0.000000000909299042168,\ 0.0000000000842201098775,\ 0.0000000000000000000000366971997449).$$
Let $q^{(k+1)}$ be obtained from $q^{(k)}$ by one exact-line-search Newton step for $F$; the first seven such steps are certified below to exist and be attained. With $\delta_k=F(q^{(k)})-F(q^{(k+1)})$, one has
$$\delta_0<\delta_1<\delta_2<\delta_3<\delta_4<\delta_5<\delta_6.$$
Thus a consecutive concave block of length at least $6$ exists for exact-line-search Newton on a standard self-concordant function with positive definite Hessian and an attained minimum.

### F014 · Five-dimensional log-barrier example with a length-four concave block [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F014-a5d62ca98fc06a12.md`](../../proofs/newton/concave-length/F014-a5d62ca98fc06a12.md).

There exist a standard self-concordant function $f$ with positive definite Hessian on an open convex domain, an attained minimum, an initial point $z_0$, and an index $n$ such that $\delta_n<\delta_{n+1}<\delta_{n+2}<\delta_{n+3}<\delta_{n+4}$. Explicitly, one may take
\[
D=(0,\infty)^5,\qquad f(x)=\sum_{i=1}^5(x_i-\log x_i),
\]
\[
z_0=(0.0005061371,\ 3.553264913,\ 0.0000157908963,\ 0.0000539780222,\ 1.618740615),
\qquad n=0.
\]
Thus a consecutive concave block of length $4$ exists.

### F015 · Arbitrary-length concave blocks via smooth quadratic-model interpolation [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/concave-length/F015-c9d8aafa435078fd.md`](../../proofs/newton/concave-length/F015-c9d8aafa435078fd.md).

For every integer $L\ge1$ there exist an open convex domain $D\subseteq\mathbb R^{L+1}$, a $C^\infty$ standard self-concordant function $f$ on $D$ with positive definite Hessian and an attained minimum, an initial point $z_0\in D$, and an index $n=0$ such that, for the exact-line-search Newton iterates $z_{k+1}=z_k+t_kd(z_k)$ and decreases $\delta_k=f(z_k)-f(z_{k+1})$, one has
$$
\delta_0<\delta_1<\cdots<\delta_L.
$$
A consecutive concave block of length $L$ means $L$ consecutive strict increases $\delta_n<\delta_{n+1}<\cdots<\delta_{n+L}$. Consequently, for every integer $L\ge2$, the requested consecutive concave block of length $L$ exists.

### F016 · Short-step Newton decrement transition and upward-crossing obstruction [independent-verifier-only]

Predecessors: F004. Proof: [`proofs/newton/concave-length/F016-2192f09f3ab28c1e.md`](../../proofs/newton/concave-length/F016-2192f09f3ab28c1e.md).

Let f be standard self-concordant on an open convex domain D, with positive definite Hessian H_f. Fix x in D with lambda(x)=nabla f(x)^T H_f(x)^{-1} nabla f(x)>0, write d=-H_f(x)^{-1}nabla f(x), r=sqrt(lambda(x)), and suppose the exact line minimum y=x+t d, t>0, is attained. Put a=rt, delta=f(x)-f(y), and lambda'=lambda(y). Define
G(a)=log(1+a)-a/(1+a),
L(r)=r-log(1+r),
B(s)=-log(1-s)-s (0<s<1),
C(a)=1/(3(1-a)^2)-1+2(1-a)/3 (0<a<1).
Then delta>=G(a). If 0<a<1, then
sqrt(lambda') <= C(a)/(1-a) <= a^2/(1-a)^3.
Consequently, if r<1/2, then a<=r/(1-r)<1 and
sqrt(lambda') <= U(r):=r^2(1-r)/(1-2r)^3.
The function U is strictly increasing from 0 to infinity on (0,1/2). Let rho in (0,1/2) be the unique solution of rho^2(1-rho)=(1-2rho)^3. If lambda(x)<rho^2, then lambda'<1; thus an upward crossing of lambda=1 from lambda(x)<rho^2 is impossible.
Finally, suppose a further exact-line-search step from y is attained, put delta'=f(y)-f(z), and assume delta'>delta and lambda'<1. Then L(r)<B(sqrt(lambda')). In particular, if r<1/2 and U(r)<1, necessarily L(r)<B(U(r)).

### F017 · Asymptotic prepend augmentation for separable weighted-log Newton blocks [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-length/F017-0ed75dfc7b4bd8cf.md`](../../proofs/newton/concave-length/F017-0ed75dfc7b4bd8cf.md).

Let \(L\ge1\). Suppose that, for some \(d\ge1\) and coefficients \(c_1,\ldots,c_d\ge1\), the function
\[
F(x)=\sum_{i=1}^d c_i(x_i-\log x_i),\qquad x\in(0,\infty)^d,
\]
started at \(p\in(0,\infty)^d\), has attained exact-line-search Newton steps with decreases
\[
\Delta_0<\Delta_1<\cdots<\Delta_L.
\]
Then there exist \(d+1\) coefficients \(\widetilde c_1,\ldots,\widetilde c_{d+1}\ge1\) and a point \(\widetilde p\in(0,\infty)^{d+1}\) for which
\[
\widetilde F(x,y)=\sum_{i=1}^{d+1}\widetilde c_i(x_i-\log x_i)
\]
has a consecutive concave block of length \(L+1\). More explicitly, for every sufficiently large integer \(Y\ge2\), if
\[
S_Y=\left\lceil\frac{2Y}{\Delta_0}\right\rceil,\qquad
\widetilde F_Y(x,y)=S_YF(x)+y-\log y,\qquad
\widetilde p_Y=(p,Y),
\]
then \(\widetilde F_Y\) has a block of length \(L+1\) at initial index \(0\).

### F018 · No pointwise decrease cap can depend only on the two Newton decrements [independent-verifier-only]

Predecessors: F005. Proof: [`proofs/newton/concave-length/F018-3cbb0f32f8354e68.md`](../../proofs/newton/concave-length/F018-3cbb0f32f8354e68.md).

There is no function C:[0,infinity)^2 -> [0,infinity) such that every attained exact-line-search Newton transition of a standard self-concordant function satisfies
delta_k <= C(lambda_k,lambda_{k+1}).
More strongly, for every r>=1 and every M>0 there exist a one-dimensional standard self-concordant function psi on an open interval, a point 0 in that interval, and an attained exact-line-search minimum psi(a) such that
lambda(0)=r^2, lambda(a)=0, and psi(0)-psi(a)>M.

### F019 · Every prescribed consecutive concave block length occurs for exact-line-search Newton [independent-verifier-only]

Predecessors: F003, F017. Proof: [`proofs/newton/concave-length/F019-d724f59a7d41ea5f.md`](../../proofs/newton/concave-length/F019-d724f59a7d41ea5f.md).

For every integer \(L\ge2\), there exist a dimension \(d\), a standard self-concordant function \(f\) on an open convex domain \(D\subseteq\mathbb R^d\) with positive definite Hessian everywhere and an attained minimum, an initial point \(z_0\in D\), and an index \(n\) such that the exact-line-search Newton decreases satisfy
\[
\delta_n<\delta_{n+1}<\cdots<\delta_{n+L}.
\]
Thus consecutive concave blocks of exact-line-search Newton decreases have unbounded length; indeed every prescribed length \(L\ge2\) occurs.

### F020 · A certified consecutive concave block of length seven [independent-verifier-only]

Predecessors: F010. Proof: [`proofs/newton/concave-length/F020-a58018f185584881.md`](../../proofs/newton/concave-length/F020-a58018f185584881.md).

There is a consecutive concave block of length \(7\). More explicitly, in dimension \(8\) let
\[
f(x)=\sum_{i=1}^8(x_i-\log x_i),\qquad D=(0,\infty)^8,
\]
and let \(z_0\) have normalized coordinates \(u_{0,i}=z_{0,i}\) equal to
\[
(3.995417121060,\ 0.448764429793,\ 4.601015844280,\ 0.371565926402,\ 10^{-20},\ 10^{-20},\ 10^{-20},\ 10^{-20}).
\]
For the exact-line-search Newton trajectory, with \(\delta_k=f(z_k)-f(z_{k+1})\), one has
\[
\delta_8<\delta_9<\delta_{10}<\delta_{11}<\delta_{12}<\delta_{13}<\delta_{14}<\delta_{15}.
\]
Thus the block at \(n=8\) has seven consecutive strict increases.


## newton-concave-dimension

### F001 · Finite max-quadratic jet certificate for exact Newton paths [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F001-0da3be900876d9df.md`](../../proofs/newton/concave-dimension/F001-0da3be900876d9df.md).

Let d>=1 and M>=1 be integers. Let x_0,...,x_M be distinct points of R^d, let H_0,...,H_M be symmetric positive-definite matrices, let g_0,...,g_M belong to R^d, and let v_0,...,v_M be real numbers. For 0<=k<=M define
q_k(x)=v_k+g_k^T(x-x_k)+(1/2)(x-x_k)^T H_k(x-x_k).
Assume that there is m>0 such that H_k succeq m I for every k, and that the finite max-of-quadratics activity inequalities
q_k(x_k)>q_j(x_k) whenever j!=k
hold. Then there exists a C-infinity, coercive, strongly convex function F:R^d->R with a globally bounded third derivative such that, for every k,
F(x_k)=v_k, grad F(x_k)=g_k, and D^2F(x_k)=H_k.
Consequently there is S>0 such that f=SF is standard self-concordant on R^d and has positive-definite Hessian. If g_r=0 for some r, then x_r is the unique global minimizer of F and of f, so the minimum is attained.

The result also gives an exact finite Newton-path certificate. Suppose additionally that, for k<M, d_k=x_{k+1}-x_k and
g_k=-H_k d_k, g_{k+1}^T d_k=0, g_M=0,
and put delta_k=v_k-v_{k+1}>0 and A_k=d_k^T H_k d_k. For the standard self-concordant function f constructed above, the points x_0,...,x_M are exact-line-search Newton iterates, their decreases are S delta_k, and
0<delta_k<A_k for every k<M.

### F002 · Adjacent max-quadratic activity imposes two-sided decrease constraints [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F002-5d50621c8b8c1bcf.md`](../../proofs/newton/concave-dimension/F002-5d50621c8b8c1bcf.md).

Let x_0,...,x_M be distinct points of R^d, let H_0,...,H_M be symmetric positive-definite matrices, let g_0,...,g_M be vectors, and let v_0,...,v_M be real numbers. Define
q_k(x)=v_k+g_k^T(x-x_k)+(1/2)(x-x_k)^T H_k(x-x_k).
Assume q_k(x_k)>q_j(x_k) for every j!=k. For k<M put d_k=x_{k+1}-x_k and delta_k=v_k-v_{k+1}>0, and assume the Newton jet identities g_k=-H_k d_k and g_{k+1}^T d_k=0. Then, with A_k=d_k^T H_k d_k and B_k=d_k^T H_{k+1}d_k, one has
A_k>2 delta_k and B_k<2 delta_k.
Conversely, these two strict inequalities are exactly the two adjacent activity inequalities q_k(x_{k+1})<v_{k+1} and q_{k+1}(x_k)<v_k. The full max-of-quadratics certificate also includes the activity inequalities for nonadjacent models.

### F003 · Compact smooth one-dimensional Hessian interpolation with small negative curvature [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F003-d568b356c8043016.md`](../../proofs/newton/concave-dimension/F003-d568b356c8043016.md).

For every real A>0, every R>0, and every epsilon>0, there exists a C^infinity function phi:R->R whose support is contained in [-R,R], such that phi(0)=0, phi'(0)=0, phi''(0)=A, and phi''(x)>=-epsilon for every x.

### F005 · Certified two-dimensional self-concordant block of length three [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F005-f047c7ddc0b96cde.md`](../../proofs/newton/concave-dimension/F005-f047c7ddc0b96cde.md).

There exists a standard self-concordant function on $\mathbb R^2$ with positive definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton trajectory has a consecutive concave block of length three. Explicitly, let
\[
\phi(u)=u\arctan u-\frac12\log(1+u^2),
\]
where $\log$ is the natural logarithm, and define
\[
f(x,y)=\frac{3}{500}x^2+\frac{1}{1000}y^2-\frac{1}{500}xy-5x-\frac18y+\phi(x)+\phi(y).
\]
For $z_0=(18,-26)$ and the exact-line-search Newton iterates specified in the problem, the first four decreases satisfy $\delta_0<\delta_1<\delta_2<\delta_3$.

### F007 · Two-dimensional simplex barrier with a certified length-five concave block [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F007-7067181a7ae81453.md`](../../proofs/newton/concave-dimension/F007-7067181a7ae81453.md).

Let D={(x,y) in R^2: x>0, y>0, x+y<1} and define f(x,y)=-24y-log x-log y-log(1-x-y) on D. Then f is standard self-concordant, its Hessian is positive definite everywhere on D, and it attains its minimum on D. If exact-line-search Newton's method is started at z_0=(7/200,1/100000) and delta_k=f(z_k)-f(z_{k+1}), then the first seven steps are attained and
1.281050244802597 < delta_1 < 1.281050244802608 < 1.400721690941283 < delta_2 < 1.400721690941611 < 1.554186577020059 < delta_3 < 1.554186577031543 < 2.482113102432681 < delta_4 < 2.482113102982844 < 8.904598727365283 < delta_5 < 8.904598777638906 < 9.759628706045671 < delta_6 < 9.759630468532757.
In particular, delta_1<delta_2<delta_3<delta_4<delta_5<delta_6, so dimension two admits a consecutive concave block of length five.

### F008 · Certified two-dimensional simplex-barrier block of length eight [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F008-0b2d2700890fb568.md`](../../proofs/newton/concave-dimension/F008-0b2d2700890fb568.md).

There exist an open convex domain $D\subseteq\mathbb R^2$, a $C^\infty$ standard self-concordant function $f$ on $D$ with positive-definite Hessian and an attained minimum, and a point $z_0\in D$ such that the exact-line-search Newton decreases satisfy
\[
\delta_0<\delta_1<\cdots<\delta_8.
\]
Explicitly, one may take
\[
D=\{(x,y)\in\mathbb R^2:x>0,\ y>0,\ x+y<1\},
\]
\[
f(x,y)=-\frac{175309332307}{4000000000}x-\frac{3473963739019}{100000000000000}y
-\log x-\log y-\log(1-x-y),
\]
and
\[
z_0=\left(\frac{215073247430}{100000000000000000},\frac{68578282394348}{100000000000000}\right).
\]
Thus a consecutive concave block of length $8$ occurs in dimension $2$.

### F009 · Two-dimensional simplex barrier with a certified consecutive concave block of length 13 [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F009-79b464931528b3e2.md`](../../proofs/newton/concave-dimension/F009-79b464931528b3e2.md).

There exist a standard self-concordant function on \(\mathbb R^2\) with positive definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton trajectory has a consecutive concave block of length \(13\). Explicitly, let
\[
D=\{(x,y)\in\mathbb R^2:x>0,\ y>0,\ x+y<1\},\qquad
f(x,y)=\frac{x}{12800}-50y-\log x-\log y-\log(1-x-y),
\]
where \(\log\) is natural, and start at \(z_0=(16383/16332,10^{-16})\) corrected to \(z_0=(16383/16384,10^{-16})\). For the exact-line-search Newton iterates and \(\delta_k=f(z_k)-f(z_{k+1})\), one has \(\delta_7<\delta_8<\cdots<\delta_{20}\).

### F011 · Fixed-path semidefinite reduction and strip obstruction for 2D Newton certificates [independent-verifier-only]

Predecessors: F001, F002. Proof: [`proofs/newton/concave-dimension/F011-66b0794a3c5d23a7.md`](../../proofs/newton/concave-dimension/F011-66b0794a3c5d23a7.md).

Let M>=2 be an integer, let x_0,...,x_M be distinct points of R^2, let H_0,...,H_M be symmetric positive-definite matrices, and let g_k in R^2 and v_k in R. Put d_k=x_{k+1}-x_k for 0<=k<M and q_k(x)=v_k+g_k^T(x-x_k)+(1/2)(x-x_k)^TH_k(x-x_k). Assume the strict activity inequalities q_k(x_k)>q_j(x_k) for all j!=k and the Newton jet identities g_k=-H_kd_k for k<M, g_{k+1}^Td_k=0 for k<M, and g_M=0.

For every 1<=k<=M-1, the vectors a_k=d_{k-1} and b_k=d_k are linearly independent. Define A_k=b_k^TH_kb_k>0, C_k=a_k^TH_ka_k>0, and P_k=[a_k b_k]. Then
H_k=P_k^{-T} diag(C_k,A_k) P_k^{-1}.
For each j!=k, write uniquely x_j-x_{k+1}=alpha_{jk}a_k+beta_{jk}b_k. The activity inequality q_k(x_j)<v_j is equivalent to the linear inequality
C_k alpha_{jk}^2 + A_k(beta_{jk}^2-1) < 2(v_j-v_k).
At the two endpoints the exact activity inequalities are
(x_j-x_1)^TH_0(x_j-x_1) < d_0^TH_0d_0+2(v_j-v_0),  1<=j<=M,
and
(x_j-x_M)^TH_M(x_j-x_M) < 2(v_j-v_M),  0<=j<M.
Consequently, for a fixed polyline and fixed values v_k, the existence of Hessians and gradients giving a full active Newton certificate is exactly a convex semidefinite feasibility problem: its variables are H_0,H_M and the positive scalars A_k,C_k (1<=k<=M-1); all activity inequalities are linear, and the only matrix constraints are H_0,H_M positive definite.

The same reduction gives the following path-only necessary condition. For 1<=k<=M-1 and every j>=k+2,
|det(d_{k-1},x_j-x_{k+1})| < |det(d_{k-1},d_k)|.
In particular, |det(d_{k-1},d_{k+1})|<|det(d_{k-1},d_k)| whenever k+2<=M.

For the monotone axis-aligned staircase d_i=s_i e_1 for even i and d_i=s_i e_2 for odd i, with every s_i>0 (or with the two axes interchanged), this path-only condition is equivalent to
sum_{k<i<=M-1, i congruent to k mod 2} s_i < s_k for every 1<=k<=M-2.
Thus an equal-step staircase with M>=4 cannot satisfy the full activity inequalities, irrespective of its Hessians and values.

### F012 · Certified two-dimensional self-concordant block of length four [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F012-f059dfa0e9c1b5fb.md`](../../proofs/newton/concave-dimension/F012-f059dfa0e9c1b5fb.md).

There exists a standard self-concordant function on $\mathbb R^2$ with positive definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton trajectory has a consecutive concave block of length four. Explicitly, let
\[
\phi(u)=u\arctan u-\frac12\log(1+u^2),
\]
where $\log$ is the natural logarithm, and define
\[
f(x,y)=0.003749x^2+0.003852y^2+0.007596xy-1.788455x+1.384963y+\phi(x)+\phi(y).
\]
For $z_0=(3.916368,-22.342255)$ and the exact-line-search Newton iterates specified in the problem, the first five decreases satisfy $\delta_0<\delta_1<\delta_2<\delta_3<\delta_4$.

### F013 · Finite-direction Hessian interpolation avoiding prescribed nonzero vectors [controller-revalidated]

Predecessors: F003. Proof: [`proofs/newton/concave-dimension/F013-cc0e06327dce6da4.md`](../../proofs/newton/concave-dimension/F013-cc0e06327dce6da4.md).

Let A be a symmetric positive-definite 2 by 2 matrix, let Delta_1,...,Delta_q be finitely many nonzero vectors in R^2, and let epsilon>0. Then there exists a bounded C-infinity function psi:R^2->R such that psi(0)=0, grad psi(0)=0, D^2psi(0)=A, and D^2psi(x)>=-epsilon*I for every x. Moreover, psi vanishes on a neighborhood of each Delta_j. In particular, psi can be used to change the Hessian at one prescribed point by A without disturbing any finite collection of other prescribed points, while keeping a uniform lower Hessian bound.

### F015 · Arbitrary-length two-dimensional blocks via finite-direction polygon interpolation [controller-revalidated]

Predecessors: F013. Proof: [`proofs/newton/concave-dimension/F015-f7949290c2de2a8a.md`](../../proofs/newton/concave-dimension/F015-f7949290c2de2a8a.md).

For every integer L>=2, there exist a standard self-concordant function f on R^2 with positive-definite Hessian everywhere and an attained minimum, and a point z_0 in R^2, whose exact-line-search Newton decreases satisfy delta_0<delta_1<...<delta_L. Consequently, no finite bound L(2) exists for consecutive concave blocks in dimension two.

### F016 · Nonadjacent activity obstruction for three-step axis-aligned Newton staircases [independent-verifier-only]

Predecessors: F011, F002. Proof: [`proofs/newton/concave-dimension/F016-6bfa3055caeaccfb.md`](../../proofs/newton/concave-dimension/F016-6bfa3055caeaccfb.md).

Let x_0=(0,0), x_1=(s_0,0), x_2=(s_0,s_1), and x_3=(s_0+s_2,s_1), where s_0,s_1,s_2>0. Let H_0,H_1,H_2,H_3 be symmetric positive-definite 2 by 2 matrices, and suppose there are gradients g_k and values v_k such that q_k(x)=v_k+g_k^T(x-x_k)+(1/2)(x-x_k)^TH_k(x-x_k) satisfy the strict activity inequalities q_k(x_k)>q_j(x_k) for all j!=k and the Newton jet identities g_k=-H_k(x_{k+1}-x_k) for k<3, g_{k+1}^T(x_{k+1}-x_k)=0 for k<3, and g_3=0. Put delta_k=v_k-v_{k+1}>0. Then
(2*s_0/s_2+(s_0/s_2)^2)*delta_2 < delta_0+delta_1.
Consequently, if delta_0<delta_1<delta_2, one must have s_0/s_2<sqrt(3)-1. In particular, no such active three-step staircase exists when s_0=s_2, including the equal-step axis-aligned staircase.

### F017 · Product with Euclidean quadratics preserves self-concordant Newton trajectories [controller-revalidated]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F017-a26b0af43eab6ff5.md`](../../proofs/newton/concave-dimension/F017-a26b0af43eab6ff5.md).

Let \(d\ge2\) be an integer, let \(f:\mathbb R^2\to\mathbb R\) be a standard self-concordant \(C^3\) function with positive-definite Hessian everywhere and an attained minimum, and let \(z_0\in\mathbb R^2\). Suppose exact-line-search Newton's method for \(f\), with Newton direction \(d(z)=-\nabla^2f(z)^{-1}\nabla f(z)\), gives a trajectory \(z_0,z_1,\ldots,z_{L+1}\) whose decreases \(\delta_k=f(z_k)-f(z_{k+1})\) satisfy \(\delta_0<\delta_1<\cdots<\delta_L\). Define \(F:\mathbb R^d\to\mathbb R\) by
\[
F(x_1,\ldots,x_d)=f(x_1,x_2)+\frac12\sum_{i=3}^d x_i^2.
\]
Then \(F\) is standard self-concordant on \(\mathbb R^d\), its Hessian is positive definite everywhere, and its minimum is attained. The exact-line-search Newton trajectory for \(F\) started at \(Z_0=(z_0,0,\ldots,0)\) is \(Z_k=(z_k,0,\ldots,0)\) for \(0\le k\le L+1\), and its decreases are exactly the same numbers \(\delta_0,\ldots,\delta_L\).

### F018 · No uniform concave-block bound exists in any fixed dimension [independent-verifier-only]

Predecessors: F015. Proof: [`proofs/newton/concave-dimension/F018-49658c2e6a6f23b3.md`](../../proofs/newton/concave-dimension/F018-49658c2e6a6f23b3.md).

For every integer d>=2 and every integer L>=2, there exist a standard self-concordant function g on R^d with positive-definite Hessian everywhere and an attained minimum, and an initial point, whose exact-line-search Newton decreases satisfy delta_0<delta_1<...<delta_L. Consequently, no finite bound L(d) on consecutive concave block length exists in any fixed dimension d>=2.

### F019 · No finite consecutive-concave-block bound in any fixed dimension at least two [controller-revalidated]

Predecessors: F015, F017. Proof: [`proofs/newton/concave-dimension/F019-adb824b9425d532b.md`](../../proofs/newton/concave-dimension/F019-adb824b9425d532b.md).

For every integer \(d\ge2\), there is no finite bound \(L(d)\) on the length of consecutive concave blocks of exact-line-search Newton decreases for standard self-concordant functions with positive-definite Hessian and attained minimum. More explicitly, for every integer \(d\ge2\) and every integer \(L\ge2\), there exist a standard self-concordant function \(F:\mathbb R^d\to\mathbb R\) with positive-definite Hessian everywhere and an attained minimum, and a point \(Z_0\in\mathbb R^d\), such that the exact-line-search Newton decreases \(\Delta_k=F(Z_k)-F(Z_{k+1})\) satisfy
\[
\Delta_0<\Delta_1<\cdots<\Delta_L.
\]

### F020 · Regular-polygon affine-max jet certificate with strict adjacent margin [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F020-caed53816d499f73.md`](../../proofs/newton/concave-dimension/F020-caed53816d499f73.md).

For every integer M>=3, put theta=2*pi/M, x_k=(cos(k*theta),sin(k*theta)) for 0<=k<M, and x_M=0. For 1<=k<M let n_k=(cos((k-1/2)*theta),sin((k-1/2)*theta)), and let n_0=(1,0). Thus n_k is the outward unit normal to the edge [x_{k-1},x_k] for k>=1, while n_0 is in the interior of the outward normal cone at x_0. Put d_k=x_{k+1}-x_k for k<M.

There exist lambda>0, 0<mu<1, eta>0, vectors G_k, scalars v_k, and positive-definite matrices H_k with the following properties. For 0<=k<j<=M define a_{k,j}=-n_k.(x_j-x_k), b_{k,j}=||x_j-x_k||^2, and S_{k,j}=sum_{r=k}^{j-1}(r+1), and extend b_{k,j} symmetrically. One has
  n_k.(x_j-x_k)<=0 for k<M and j!=k,
with equality possible only for k>=1 and j=k-1, and n_k.d_k<0 for every k<M. Consequently a_{k,j}>0 for k<j. The parameters can be chosen so that lambda*a_{k,j}>b_{k,j} for all k<j and so that, with
  A_0=max({mu*b_{j,k}/(2*S_{j,k}):0<=j<k<=M} union {mu*||x_j||^2/(2*S_{j,M}):0<=j<M}),
  B_0=min{(lambda*a_{k,j}-mu*b_{k,j}/2)/S_{k,j}:0<=k<j<=M},
one has A_0<eta<B_0 and also
  lambda*(-n_k.d_k)>2*eta*(k+1) for every k<M.
Set G_k=lambda*n_k for k<M, G_M=0, v_k=eta*S_{k,M} for k<M, and v_M=0. Then v_k-v_{k+1}=eta*(k+1), and for every k<M and j!=k,
  v_j-v_k>G_k.(x_j-x_k)+(mu/2)*||x_j-x_k||^2,
while mu*||x_j||^2/2<v_j for j<M.

For k<M put w_k=-G_k-2*mu*d_k and alpha_k=w_k.d_k. Then alpha_k>0, and the matrices
  H_k=2*mu*I+w_k*w_k^T/alpha_k,  0<=k<M,
  H_M=mu*I
are positive definite and satisfy H_k*d_k=-G_k. With delta_k=v_k-v_{k+1}=eta*(k+1) and kappa_k=d_k^T*H_k*d_k, one has
  kappa_k=-G_k.d_k=lambda*(-n_k.d_k)>2*delta_k.
Moreover G_{k+1}.d_k=0 for every k<M.

Define ell_k(x)=v_k-(mu/2)*||x_k||^2+(G_k-mu*x_k).(x-x_k) for 0<=k<=M, and F_0(x)=(mu/2)*||x||^2+max_{0<=k<=M}ell_k(x). Then ell_M is identically zero, ell_k is uniquely active at x_k for every k, and F_0 is mu-strongly convex and coercive. It is C-infinity near each x_k and has exact jets
  F_0(x_k)=v_k, grad F_0(x_k)=G_k, D^2F_0(x_k)=mu*I.
In particular F_0(0)=grad F_0(0)=0.

Finally, if a C^2 function F on R^2 has positive-definite Hessian everywhere and has jets (F(x_k),grad F(x_k),D^2F(x_k))=(v_k,G_k,H_k) at every x_k, then the points x_0,...,x_M are exact-line-search Newton iterates. More precisely, the Newton direction at x_k is d_k, the restriction phi_k(t)=F(x_k+t*d_k) has phi_k'(0)=-kappa_k<0 and phi_k'(1)=0, and phi_k''(t)>0; hence t=1 is the unique attained global minimizer of phi_k on [0,infinity). The decreases are F(x_k)-F(x_{k+1})=delta_k=eta*(k+1). Positive scalar rescaling preserves all these assertions, with kappa_k and delta_k scaled by the same factor.

### F021 · Arbitrary finite concave blocks in a fixed two-dimensional simplex barrier [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F021-befbb07e5a4e2c61.md`](../../proofs/newton/concave-dimension/F021-befbb07e5a4e2c61.md).

For every integer L>=2 there exist x_0>0, y_0>0 with x_0+y_0<1 such that, for
f(x,y)=-24y-log x-log y-log(1-x-y)
on the open simplex D={(x,y):x>0,y>0,x+y<1}, exact-line-search Newton's method started at (x_0,y_0) has attained first L+1 steps and decreases satisfying
delta_0<delta_1<...<delta_L.
Consequently, no finite L(2) bounds the lengths of consecutive concave blocks in dimension two.

### F022 · Repaired affine-max smoothing with direction-safe Hessian strips and explicit curvature bound [independent-verifier-only]

Predecessors: F003. Proof: [`proofs/newton/concave-dimension/F022-56d67d0f080cc169.md`](../../proofs/newton/concave-dimension/F022-56d67d0f080cc169.md).

Let $M\ge1$, let $x_0,\ldots,x_{M-1}\in\mathbb R^2$ be distinct, and put $x_M=0$, distinct from the other points. Let $\mu>0$, let $v_k\in\mathbb R$ and $G_k\in\mathbb R^2$ for $0\le k<M$, and put $v_M=0$ and $G_M=0$. For $0\le k<M$, let $B_k$ be symmetric positive definite and put $H_k=\mu I+B_k$; put $H_M=\mu I$. Define
\[
\ell_k(x)=v_k-\frac\mu2\|x_k\|^2+(G_k-\mu x_k)^T(x-x_k)\quad(0\le k<M),
\qquad \ell_M(x)=0.
\]
Assume the strict activity inequalities
\[
\ell_k(x_j)<\ell_j(x_j)\qquad\text{for all }0\le k,j\le M\text{ with }k\ne j.
\]
Then there exist a $C^\infty$ coercive function $F:\mathbb R^2\to\mathbb R$ and a constant $C<\infty$ such that
\[
F(x_k)=v_k,\qquad \nabla F(x_k)=G_k,\qquad D^2F(x_k)=H_k
\]
for every $0\le k\le M$,
\[
D^2F(x)\succeq \frac{61\mu}{64}I\quad\text{for all }x,
\qquad
|D^3F(x)[u,u,u]|\le C\|u\|^3\quad\text{for all }x,u.
\]
Moreover $F(0)=\nabla F(0)=0$, so strong convexity makes zero the unique global minimizer.

In particular, the corrected polygon Hessians are admissible: if $w_k\ne0$ and $\alpha_k=w_k^Td_k>0$, then
\[
H_k=2\mu I+\frac{w_kw_k^T}{\alpha_k}=\mu I+B_k,
\qquad B_k=\mu I+\frac{w_kw_k^T}{\alpha_k},
\]
and $B_k$ has eigenvalues $\mu$ and $\mu+\|w_k\|^2/\alpha_k$, both positive.

### F023 · Endpoint activity inequalities for the contracting staircase [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F023-a122366360cde9e4.md`](../../proofs/newton/concave-dimension/F023-a122366360cde9e4.md).

For every integer M>=3, define
E_k=sum_{0<=i<k, i even}4^{-i}, O_k=sum_{0<=i<k, i odd}4^{-i} for 0<=k<=M,
where an empty sum is zero, and put x_k=(E_k,O_k) and v_k=2^M-2^k. Let
H_0=diag(2^{M+2},1) and H_M=(1/4)I. Then, for every 1<=j<=M,
(x_j-x_1)^T H_0(x_j-x_1) < 2^{M+2}+2(1-2^j),
and, for every 0<=j<M,
(1/4)||x_j-x_M||^2 < 2(2^M-2^j).
Since d_0=x_1-x_0=(1,0), the first right-hand side is d_0^T H_0d_0+2(v_j-v_0), while the second is 2(v_j-v_M). Thus these are exactly the two endpoint activity inequalities for the prescribed contracting staircase.

### F024 · Compact Hessian retuning for any strongly convex smooth coercive base in the plane [independent-verifier-only]

Predecessors: F003. Proof: [`proofs/newton/concave-dimension/F024-7a30fc5b5f3772e5.md`](../../proofs/newton/concave-dimension/F024-7a30fc5b5f3772e5.md).

Let $M\ge1$, let $x_1,\ldots,x_M\in\mathbb R^2$ be distinct, and let $f:\mathbb R^2\to\mathbb R$ be a coercive $C^\infty$ function. Suppose that there are constants $\mu>0$ and $C_f<\infty$ such that
\[
D^2f(x)\succeq\mu I\quad\text{for all }x,
\qquad
|D^3f(x)[u,u,u]|\le C_f\|u\|^3\quad\text{for all }x\in\mathbb R^2,\ u\in\mathbb R^2.
\]
For each $1\le k\le M$, let $S_k$ be a symmetric positive-definite $2$ by $2$ matrix. Then there exist a coercive $C^\infty$ function $F:\mathbb R^2\to\mathbb R$, a compactly supported $C^\infty$ function $\Psi:\mathbb R^2\to\mathbb R$, and a constant $C<\infty$ such that $F=f+\Psi$ and
\[
F(x_k)=f(x_k),\qquad \nabla F(x_k)=\nabla f(x_k),\qquad
D^2F(x_k)=D^2f(x_k)+S_k
\]
for every $1\le k\le M$,
\[
D^2F(x)\succeq\frac\mu2 I\quad\text{for all }x,
\qquad
|D^3F(x)[u,u,u]|\le C\|u\|^3\quad\text{for all }x,u.
\]
In particular, $F$ agrees with $f$ outside a compact set.

### F025 · Arbitrary finite simplex-barrier blocks above an exact vertical-tilt threshold [independent-verifier-only]

Predecessors: none. Proof: [`proofs/newton/concave-dimension/F025-eb4987791ad9dcca.md`](../../proofs/newton/concave-dimension/F025-eb4987791ad9dcca.md).

Let \(B_*=\frac{15}{4}(\sqrt3-1)\). For every real \(B>B_*\) and every integer \(L\ge2\), there exist \(x_0>0\), \(y_0>0\) with \(x_0+y_0<1\) such that exact-line-search Newton's method for
\[
f_B(x,y)=-By-\log x-\log y-\log(1-x-y)
\]
on \(D=\{(x,y):x>0,\ y>0,\ x+y<1\}\), started at \((x_0,y_0)\), has attained first \(L+1\) line minima and decreases satisfying
\[
\delta_0<\delta_1<\cdots<\delta_L.
\]
Thus the two-dimensional simplex-barrier family has arbitrary finite consecutive concave-block length throughout the open half-line \(B>B_*\).
