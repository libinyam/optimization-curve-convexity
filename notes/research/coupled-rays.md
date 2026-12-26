# Comparing two exact Newton rays

Independent research supplement. Assumptions and notation follow the
[Newton index](README.md). This proof uses the [earlier 4/5 theorem](exact-transport.md)
and the [moving frame](damped-sharp.md). The [integer and rational checker](../../checks/check_coupled_rays.py)
and [seven coefficient tables](../../checks/ray_certificates/) accompany it.

**Theorem.** On every existing trajectory of exact Newton line search
the following assertions hold. They also hold when boundary blow-up
is dropped provided that the ray minima are attained.

* If $\lambda_N\le0.825$, then $2r_{j+1}\le r_j$ for all $j\ge N$.
* If $\lambda_N\le0.844$, then $\delta_{j+1}\le\delta_j$ for all $j\ge N$.
* If $\lambda_N\le0.868$, then $\delta_{j+1}\le\delta_j$ for all $j\ge N+1$.
* Every failure $\delta_N<\delta_{N+1}$ costs $\delta_N>0.31$.
  If also $\delta_{N+1}<\delta_{N+2}$, then $\delta_N>0.325$.

Consequently in the class allowing open restrictions, in each dimension
at least two, the supremal universal tail threshold equals the infimum of
initial decrements admitting a **first-comparison** violation. It belongs
to $[0.844,0.851311)$ by the [explicit example](triangle.md). The [endpoint argument](realization.md) below shows that the threshold itself is valid. The delayed guarantee precludes a
smaller threshold caused by a later violation. For closed objectives [the off-ray trial](closed-rays.md) gives a strictly larger threshold.
The triangle example also violates residual halving, so the optimal
halving threshold in the open class lies in $[0.825,0.851311)$.

## Four comparisons on the same first ray

Let $X_0,X_1,X_2$ be successive iterates, $q=f(X_0)-f(X_1)$ and
$\lambda=\lambda(X_0)$. We exclude $f(X_0)-f(Y)>kq+m$ in each row.

$$
\begin{array}{c|c|c|r|r|r}
 Y & \lambda\text{ range} & \text{file} & k&m&b_0\\ \hline
 X_2 &[0.8,0.843]&\text{orthogonal}&2&0&0.212\\
 x^\star &[0.8,0.868]&\text{residual}&1&0.59&0.59\\
 X_2 &[0.84,0.88]&\text{cost low}&3.5&-0.465&0.11\\
 X_2 &[0.88,0.891]&\text{cost high}&4&-0.62&0.125
\end{array}
$$

The first row proves the one-step comparison. The second bounds the
residual after that step by $0.59$. In the last two rows
$m=(2-k)0.31$, so a failure with $q\le0.31$ would give
$f(X_0)-f(X_2)>2q\ge kq+m$.

Restrict the objective to the plane of $X_0,X_1,Y$. Collinearity is
impossible in any violation since the stationary ray minimizer also
minimizes on its whole feasible line. The first Newton equation restricts
to the plane and so does the second when $Y=X_2$. In particular
$Y-X_1$ is orthogonal to $X_1-X_0$ for the Hessian inner product at $X_1$
when $Y=X_2$, by exact stationarity at $X_1$.

On the first ray write $X$ for the current point, $H=\nabla^2 f(X)$,
$g=\nabla f(X)$. In the moving orthonormal frame $e,w$ choose the
transverse sign so that

$$
 h=Y-X=Ue-Vw,\quad V>0,\quad R=\sqrt{U^2+V^2},\quad
 a=-g^\top e,\quad D=f(X_0)-f(X).
$$

Here $e$ is the forward unit tangent. A dot denotes intrinsic arc length.
Write $u,b,c$ for the entries of the symmetric contraction
$\tfrac12 D^3f[e,\cdot,\cdot]$ in this frame and
$P=uU^2-2bUV+cV^2$. Then

$$
 \dot a=-1-ua,\quad \dot D=a,\quad
 \dot U=-1+uU-2bV,\qquad \dot V=cV,\quad R\dot R=-U+P .
$$

Indeed $\dot e=-ue$, and differentiating $e^\top Hh$ and $h^\top Hh$
gives the last three identities. The scalar self-concordance bound
towards the **same** $Y$ at every point gives

$$
 J=D-g^\top h-\omega(R)\ge f(X_0)-f(Y),\qquad
 \dot J=-\frac{UR+P}{1+R}.
$$

In the derivative the terms from $\dot D$ and $\dot h=-e$ cancel.
At $X_0$, $J=\lambda U-\omega(R)$ by the Newton equation.

## Differential inequality

Suppose $J>kq+m$ along
the ray. For any continuously differentiable nondecreasing $\gamma(a)\in[0,1]$ define

$$
 K=\gamma(a)(J-kq-m)+k(q-D)+m.
$$

It starts at most at $J(X_0)$, ends at least at $m$, and satisfies
$\dot K\le-ka-\gamma(UR+P)/(1+R)$. We provide a function $L(a,U,V)$
such that at the start $L\ge J(X_0)$, at the end $L<m$, and

$$
 -(1+ua)L_a+(-1+uU-2bV)L_U+cV L_V
 +ka+\gamma\frac{UR+P}{1+R}\ge0. \tag{C}
$$

Thus $\dot L\ge\dot K$ contradicts the endpoints. When
$Y=X_2$ it suffices to check $U=0$ by the orthogonality above. This is
where the second Newton direction enters.

The necessary domain for the inequalities is small. Let $Z(a)$ bound
the transverse gradient norm using (E1) with multiplier zero and start
$T$ at the upper endpoint of the row. At every point,

$$
 aU+Z(a)V-\omega(R)\ge b_0+\omega(a). \tag{D}
$$

Indeed $q-D\ge\omega(a)$ and $(k-1)q+m\ge(k-1)\omega(\lambda)+m\ge b_0$
by the lower endpoint of each row. At the start use $Z=0$ in (D).

## Finite certificate

Use $t=R/(1+R)$, $x=U/R=2w/(1+w^2)$ and
$y=V/R=(1-w^2)/(1+w^2)$, now writing $w\in[-1,1]$ for an angular
parameter. Put $\phi(t)=t+(1-t)\log(1-t)$, extended at one.
A table row specifies seven coefficients. The first six multiply

$$
 (1-t),\quad ty,\quad tx,\quad t^2y^2,\quad t^2xy,\quad t^2x^2
$$

to give $(1-t)L$. The last coefficient gives $\gamma$. On each interval
$a=(i+s)T/n$, $0\le s\le1$, blend consecutive rows $i,i+1,i+2$
with weights $(1-s)^2/2,\ 1/2+s-s^2,\ s^2/2$, numbering from zero.
Here $n$ is the number of table rows minus two.
These weights give a continuously differentiable spline and preserve
monotonicity of the last column. The tables were found by numerical
linear optimization with cuts for adverse controls. Only the rational
values in the tables are used in the proof.

Multiply (C) by $(1-t)(1+w^2)^4$. The four coefficients of
$1,u,b,c$ are polynomials of degrees at most $(2,3,8)$ in $(s,t,w)$.
If their values are $d_0,d_1,d_2,d_3$, it suffices that

$$
 d_0\ge |d_1+d_3|,\qquad
 d_0^2\ge(d_1-d_3)^2+d_2^2.
$$

These tests handle the two scalar extreme matrices and every trace-zero
reflection. They define a convex cone, so testing every tensor Bernstein
coefficient vector suffices. Exact interpolation on the equispaced
degree grids gives these coefficients up to a common positive factor.
The checker bisects by de Casteljau averaging until a box passes or is
excluded by (D). For the endpoint inequalities it checks the scaled
difference with the same positive factor. Strictness at the end is
verified directly by the sign of every coefficient on retained boxes.

For (D) multiply by $1-t$. Bound $ax+Zy$ by maximizing over each
endpoint of the $a$ interval with $Z$ replaced by its largest upper
bound there. The angular maximum is at an endpoint or is bounded by
$\sqrt{a^2+Z^2}$. For $\phi(t)$ use the affine lower tangent
$v-(1-t)\log(1/(1-v))$ at a grid point $v$ near the box midpoint.
This also verifies $L\ge J$ at the start. Only elementary rational
bounds on logarithms are needed. The envelope $Z$ uses mesh $1/16000$
and checks both ends of each cell as in [the earlier comparison](exact-tail.md).
There is no assumption on interpolation error or floating-point rounding.

The four tests use respectively 6093, 431, 3462 and 9770 terminal
boxes, including those excluded by necessary conditions.

## Large decrements and the cost of a second failure

We give a separate comparison for arbitrarily large initial decrements.
Write $z$ for the transverse gradient norm as in (E1), $Q$ for an
assumed cap on $q$. We will certify $D\ge A z-B$ by the transport
inequality (E3) in the [earlier proof](exact-transport.md). Use the two
sets of initial and final data

$$
 \begin{array}{c|c|c|c}
 \text{start }a_0&A(a_0)&Q&\text{stop }a_1\\ \hline
 0.891&0.35&0.31&0.41\\
 0.84&0.49&0.325&0
 \end{array}
$$

Each row applies for every $\lambda\ge a_0$. Before $a$ first reaches
$a_0$, arc length gives $\dot z\le\sqrt{4a^2+z^2}$ by the contraction
bound on the pair of entries $(b,c)$. Thus while $z\le1/5$,
$\dot D=a>A(a_0)\dot z$ in either row. Reaching $z=1/5$ would imply
$q\ge A(a_0)/5+\omega(a_0)>Q$, since the rest of the exact search
decreases by at least $\omega(a)$. This proves the initial line with
$B(a_0)=0$ even if $a$ was not monotone before that point. After it
the clock $-a$ increases strictly.

On each cell of length $1/5000$ take $A,B$ affine, with $A>0$.
The key saving is that (E3) with $r=1$, $p=B'-A'z$ need only be
checked for $0\le z\le Z_c$ where the chosen cell bound satisfies

$$
 (\min A) Z_c>Q+\max B-\omega(\min a).
$$

Indeed at any contact $D=Az-B$ the remaining decrease gives
$z\le(Q+B-\omega(a))/A<Z_c$. In a neighborhood of any contact within
the cell, (E3) therefore implies $(Az-B-D)'\le0$ almost everywhere.
Continuity prevents crossing, also at cell boundaries by the right
cell. The checker tests the eight corners of the box in $a,A,z$ as in
(E3), with integer arithmetic. Trial slopes and $Z_c$ may be proposed
by floating point, but all acceptance tests are exact.

In the first row $\omega(0.41)>h=0.06641$ and
$0.253<\omega(0.891)\le q\le0.31$. At $a=0.41$ one has
$z\le(q+B-h)/A$ and the endpoint tests give

$$
 \omega_*\left(\sqrt{0.41^2+((q+B-h)/A)^2}\right)<q+h .
$$

Both arguments are in range, and convexity extends the check to the
entire interval. The residual here would have to exceed $2q-D\ge q+h$
in any failure. This contradiction settles the remaining large
decrements. The second row gives $\lambda_+=z<0.838$ at the end.
Thus a failure followed immediately by another cannot have $q\le0.325$,
since both failure indices have decrement greater than $0.843$.

## From one step to the whole tail

The earlier $4/5$ theorem, the first row, the two cost rows and the
large-decrement bound imply that every failure requires $\lambda>0.843$
and $q>0.31$. Its starting residual therefore exceeds $0.62$.

Return now to (C) for $0.843\le\lambda\le0.844$, taking $Y=X_2$,
$k=2$ and $m=0$. In the event of a failure, (D) holds with $b_0=0.31$
because the cost bound just proved replaces $q\ge\omega(\lambda)$.
The additional table after_cost.txt uses $T=0.844$, $n=22$. The same
checker accepts all 9509 terminal boxes. Thus every failure in fact
requires $\lambda>0.844$. After one step from $0.8\le\lambda\le0.868$
the residual is at most $0.59$, precluding all later failures. For
$\lambda<0.8$ use the earlier theorem.

For the stronger residual assertion take $Y=x^\star$ throughout
$0.8\le\lambda\le0.825$. Use (C) and (D) twice. The halving table
uses $(k,m,b_0)=(2,0,0.212)$ with $n=22$ and 11559 terminal boxes.
The cap table uses $(1,0.446,0.446)$ with $n=12$ and 1114 boxes.
Both tables check the full angular interval at $a=0$, as the displacement
to a minimizer need not be orthogonal to the first ray. They give
$r_+\le q$ and $r_+\le0.446<2\omega(0.825)$, respectively. At any
later step with decrement above $0.825$ the decrease therefore exceeds
half the current residual. At smaller or equal decrements use the same
comparison or the earlier $4/5$ theorem. This proves persistence.

Run from the repository root with Python 3, NumPy and SymPy, with
assertions enabled.

    python3 checks/check_coupled_rays.py
    python3 checks/check_failure_cost.py

These independent proofs assign no historical controller or formal
verification status.
