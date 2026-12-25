# A shifted logarithm with an attained exact-search trajectory

The [closed example](exact-witness.md) has a different domain assumption.
This independent example is for the class requiring an attained minimum
and an existing exact-search trajectory, without requiring boundary blow-up.

**Proposition.** With all decimals exact, take

$$
 k=0.47828,\qquad c=0.106525137,\qquad d=1.117864620,
$$

$$
 f(x,y)=-\log(xy+k)+cx+dy,\qquad
 \mathcal D=\{x,y>0:xy>2k\},\qquad X_0=(1,1).
$$

The objective is standard self-concordant, has positive definite Hessian
and an attained minimum, and admits exact Newton searches at every step.
Yet $0.88915<\lambda_0<0.88916$ and $\delta_1-\delta_0>2\cdot10^{-6}$.

**Proof.** The domain is the strict epigraph of $2k/x$ for $x>0$.
For a direction $(u,v)$ write
$p=(yu+xv)/(xy+k)$ and $q=uv/(xy+k)$. The second derivative is
$H=p^2-2q$ and half the third derivative is $B=-p^3+3pq$, since the
logarithm along the line changes by $-\log(1+pt+qt^2)$.
For $q>0$, the arithmetic-geometric mean inequality gives
$p^2\ge 4xyq/(xy+k)>8q/3$. Thus $H>0$ and
$H^3-B^2=q^2(3p^2-8q)\ge0$. These conclusions also hold for $q\le0$
in every nonzero direction. The boundary $xy=2k$ is exactly where
the estimate for $u=x,v=y$ reaches equality. The function is finite
there.

At infinity $cx+dy$ dominates the logarithm. At finite boundary points,

$$
 f\ge 2\sqrt{2kcd}-\log(3k)>0
$$

in the limiting sense, since $8kcd>(3k-1)^2$ and $\log(3k)<3k-1$.
Consequently the sublevel at zero, if nonempty, is compact in the domain.

The [rational checker](../../checks/check_shifted_log.py) computes the
initial direction and squared decrement using

$$
 g=(c-y/r,d-x/r),\qquad
 H=r^{-2}\begin{pmatrix}y^2&-k\\-k&x^2\end{pmatrix},\qquad r=xy+k .
$$

Opposite derivative signs on the feasible first ray at steps
$1.18255676$ and $1.18255681$ bracket its exact minimizer $X_1$.
With $d_1=-H_1^{-1}g_1$, the feasible competitor
$Y=X_1+1.245067d_1$ passes

$$
 f(Y)<0,\qquad 2f(X_1)-f(X_0)-f(Y)>2\cdot10^{-6}.
$$

The checker evaluates rational intervals, rounding each positive
logarithm argument down to a multiple of $10^{-15}$ and using the first
50 odd terms for twice the inverse hyperbolic tangent with a geometric
remainder. The negative competitor ensures an attained global minimum
and an attained second search, by compactness of the sublevel at zero.
All subsequent points stay in this compact set, so their searches
are attained too. Exact minimization gives at least the displayed
violation. This proves the claim.

    python3 checks/check_shifted_log.py

A quadratic lift at zero gives the same example in all dimensions
at least two. The example does not certify a smaller upper bound for
the subclass with blow-up at finite boundary points.
