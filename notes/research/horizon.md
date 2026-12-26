# Four dimensions suffice for the two closed thresholds

Independent research under the [Newton assumptions](README.md), using [the transverse comparison](closed-rays.md).

**Theorem.** On closed objectives with attained minimum, exact Newton search
satisfies the following statements.
Every violation of residual halving costs $\delta_j>0.295$.
If $\lambda_0\le0.83$ then $2r_{j+1}\le r_j$ for every $j\ge0$.
Moreover,
$$
 \begin{array}{lll}
 \lambda_0\le0.957 &\Longrightarrow& \delta_{j+1}\le\delta_j\quad(j\ge3),\\
 \lambda_0\le0.942 &\Longrightarrow& 2r_{j+1}\le r_j\quad(j\ge3).
 \end{array}
$$
Consequently the optimal closed-class tail threshold and the optimal
closed-class halving threshold are each constant in dimensions $d\ge4$.
In every dimension at least two the halving threshold lies in
$[0.83,0.94146)$.

## A free endpoint in the transverse comparison

Use the notation of (F) and (G), now with $Y=x^\star$. A failure of
halving is precisely $f(X_0)-f(Y)>2q$. Collinearity is again impossible
in a failure. In the plane write
$Y-X_1=U_1 e_1-V_1 w_1$, retaining $U_1$. Projection modulo the first
ray still gives $w_0=(V_1/V_0)w_1$ modulo that ray, since both $e_0$
and $e_1$ are parallel to it. Hence (F) and (G) apply as written,
except that the terminal test must now cover every angle.
In particular, the transverse component at the trial still has
positive sign and the transport term is still $+2\mu\beta abV$.

For $\lambda\le T<1$ the compactified radius $t=R/(1+R)$ is at most
$1-(1-T)^2$. Indeed, stationarity at $Y$ and the scalar lower
curvature bound give
$$
 \lambda R_0\ge -g_0^\top(Y-X_0)\ge R_0^2/(1+R_0).
$$
Along the segment $\dot R\le1+R$, and the arc length is at most
$-\log(1-T)$ by $-\dot a\ge1-a$. Thus $1+R\le(1-T)^{-2}$.
In the following tables we rescale the interpolation interval of $t$
to this range. The polynomial degrees are unchanged.

By [the two-ray theorem](coupled-rays.md) a violation requires $\lambda>0.825$ and hence
$q\ge\omega(\lambda)>0.223$. Also for $\lambda\ge0.891$ the
large-decrement checkpoint there already excludes $q\le0.31$.
In fact that proof uses only $r_0>2q$, since at the checkpoint
$r_0-D>2q-D\ge q+\omega(0.41)$. For the remaining cases we use
the same parameters and tests as in (F) and (G) with lower decrement
endpoint $0.825$. In each row $n$ is the number of spline intervals.
$$
\begin{array}{c|c|r|c|r|r|r}
 \text{file}&T& n & q\text{ range}&\mu&v&\text{boxes}\\ \hline
 \text{half7}&0.891&16&[0.223,0.27]&0.72&-1.36&8382\\
 \text{half8}&0.891&16&[0.27,0.295]&0.55&-1.81&23092\\
 \text{half1}&0.83&18&[0.295,0.33]&0.46&0.83&10629\\
 \text{half2}&0.83&18&[0.33,0.35]&0.43&1.10&15127\\
 \text{half3}&0.83&18&[0.35,0.37]&0.415&1.27&13562\\
 \text{half4}&0.83&18&[0.37,0.39]&0.41&1.44&8734\\
 \text{half5}&0.83&18&[0.39,0.44]&0.33&2.65&3516\\
 \text{half6}&0.83&18&[0.44,0.59]&0.42&1.02&1342
\end{array}
$$
The first two rows finish the proof that a violation costs more than
$0.295$. For $0.825\le\lambda\le0.83$ we have $r_1\le0.59$
by the earlier free-endpoint comparison. Therefore any violation at
the start would have $q<0.59$, excluded by the full table. A violation
at any later index would require residual greater than $2(0.295)$,
also impossible.

## How long can a violation be delayed?

Use (C) with unrestricted terminal angle, $Y=x^\star$ and $k=1$.
The table files `horizon_h` and `horizon_t` respectively give
$$
 \begin{array}{c|c|c|r}
 \lambda\text{ range}&m=b_0&n&\text{boxes}\\ \hline
 [0.83,0.942]&1.18&13&1060\\
 {[0.942,0.957]}&1.31&17&2856
 \end{array}
$$
Thus $r_1\le m$ on each interval. We also use three instances of
the scalar transport test with a cost cap from [the two-ray theorem](coupled-rays.md). Take
$A(a_0)=0.49$, $B(a_0)=0$ and stop at $a=0$. The rows are
$$
 \begin{array}{c|c|c}
 a_0&Q&\text{lower bound for }\omega(a_0)\\ \hline
 0.83&0.318&0.225\\
 0.844&0.327&0.232\\
 0.87&0.335&0.243
 \end{array}
$$
In each row the entrance check and all contact tests pass and
$(Q+B(0))/A(0)<a_0$. Thus if both the initial and next decrement
are at least $a_0$, the decrease exceeds $Q$. This last implication
uses no closedness.

If a halving violation occurs at $j\ge3$, every decrement through
$j$ exceeds $0.83$. Thus $r_1>2(0.318)+0.59>1.18$, a contradiction
when $\lambda_0\le0.942$. If a convex-tail violation occurs at
$j\ge3$, every decrement through $j$ exceeds $0.87$. We have
$r_3>0.62$ and $r_2>0.62+0.335=0.955$. Since
$\omega_*(0.83)<0.955$, [the gradient comparison](progress.md) gives
$$
 r_1>0.955+0.52(0.83)^2>1.31,
$$
impossible for $\lambda_0\le0.957$. The extra row at $0.844$
will also give a block cost without closedness.

## Restricting the objective

Both upper examples are strictly below the corresponding delay
cutoffs. Thus when taking the infimum of violating initial decrements
we can restrict attention to violations at indices $0,1,2$.
For a convex-tail violation at $j$ restrict to the affine span of
$X_0,\ldots,X_{j+2}$. For a halving violation restrict to the span
of $X_0,\ldots,X_{j+1},x^\star$ in the same affine sense. In both
cases the dimension is at most four. Compact sublevels give a
minimizer on the slice and ensure continuation. The restricted
Newton equations give exactly the same directions through the required
steps, because each such direction lies in the slice and the restricted
Hessian is positive definite. The minimizing times and initial decrement
are preserved. For halving the minimum value is preserved as well.
Quadratic lifting back to any larger dimension proves the claim.

The same restriction to $X_0,\ldots,X_{L+1}$ shows that the
closed-class infimal cost of a fixed block of length $L$ stabilizes
by dimension $L+1$. Indeed the restriction can only increase the
minimum value, hence can only reduce the starting residual.

## Reproduction

    python3 checks/check_closed_horizon.py

Use [these tables](../../checks/ray_certificates/) with assertions enabled.
