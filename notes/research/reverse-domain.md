# A smaller state domain for reverse comparisons
**Proposition.**
Assume an attained global minimum and two successive attained exact
Newton searches, with $\lambda\in[0.873,0.875]$. If their decreases
satisfy $\delta_1>q=\delta_0$, then in the notation of (C) with
$Y=X_2$ one has
$$
 0.31<q<0.57,\qquad 0.5<V_1<2.66,\qquad
 \frac{R}{1+R}<0.904,\quad
 \frac{R}{1+R}\le 1-\frac{1-a}{3.66}
$$
along the first ray. In addition let $W$ satisfy
$X_1-\kappa e_1-X=W e$ with $\kappa=0.329$. If $q\le0.43$,
then throughout the first ray
$$
 \frac{(1-\kappa)a}{1+a}-\kappa
 \le W\le\frac{(1+\kappa)a}{1-a}-\kappa,\qquad W<0.88.
$$
These state restrictions do not require boundary blow-up.

**Proof.**
For the residual bound use (C) with $Y=x^\star$, $k=1$ and
$m=b_0=0.57$. The 16-interval table [reverse-cap.txt](../../checks/ray_certificates/reverse-cap.txt)
gives $r_1\le0.57$ with no terminal angle restriction, in 1321
Bernstein boxes. The cost bound gives $q>0.31$. On the second ray
write its relative curvature as $h_2(t)$ in the unit direction at
the beginning of that ray. Stationarity gives
$\delta_1=\int_0^{V_1} t h_2(t)\,dt$.
The lower curvature model implies
$\delta_1\ge\log(1+V_1)-V_1/(1+V_1)$, which exceeds $0.57$ at
$V_1=2.66$. If $V_1\le0.5$, the upper curvature model gives
$\delta_1\le 1-\log 2<0.31$. The first radius cap follows from
the midpoint inequality with $r_1\le0.57$. For the other cap,
$\dot R\ge-1-R$ and the remaining arc length is at most
$-\log(1-a)$, so $1+R\le(1+V_1)/(1-a)$.

For the axial state, normalize the horizontal direction at the
current $X$ to have unit curvature. Let $T$ denote the remaining
distance to $X_1$ in this coordinate, $h(t)$ the line curvature
and $\rho=h(T)^{-1/2}$. Then
$$
 a=\int_0^T h(t)\,dt,\qquad
 q-D=\int_0^T t h(t)\,dt,\qquad W=T-\kappa\rho .
$$
The scalar inequalities $a/(1+a)\le T\le a/(1-a)$ and
$1-T\le\rho\le1+T$ give the first two bounds on $W$.

## A lower bound for the remaining decrease.
Write $p(t)=h(t)^{-1/2}$. It is positive and 1-Lipschitz with
endpoints $1,\rho$. Thus
$\max(1-t,\rho-T+t)\le p(t)\le\min(1+t,\rho+T-t)$,
which in particular gives
$$
 \frac{1}{1+a}\le\rho\le\frac{1}{1-a},\qquad
 T_{\min}=1+\rho-\frac4{1+1/\rho+a}
 \le T\le \frac4{1+1/\rho-a}-1-\rho=T_{\max}.
$$
These distance formulas follow by integrating the reciprocal squares
of the endpoint envelopes. If a lower endpoint envelope reaches zero,
it imposes no finite upper bound on the gradient integral, and the
inequality $T\ge T_{\min}$ is already true.

For fixed $a,\rho,T$, clip $t+k$ to the endpoint envelopes. Vary
$k$ over $[\rho-T,1]$ so that the reciprocal square of the clipped
profile has integral $a$. The extreme profiles at these two
parameter endpoints give the largest and smallest gradient
integrals, using limits if an endpoint envelope reaches zero.
Since $p(t)-(t+k)$ is nonincreasing, the actual $p$ crosses the
clipped profile from above to below at most once in sign.
The actual $h$ therefore shifts mass to later times, with the same
total mass, so its first moment is at least the moment of the
clipped profile. This is the endpoint-envelope method for scalar
interpolation specialized to the remaining Newton search. The
underlying univariate interpolation principle appears in
[Rubbens et al.](https://arxiv.org/abs/2506.22764).

Put $d=(T+\rho-1)/2$, $C=a+1-1/\rho$ and
$P=d/2+\sqrt{d^2/4+2d/C}$ for $d,C>0$. The clipped profile has
slopes $-1,+1,-1$ with middle segment ranging from $P-d$ to $P$.
Its reciprocal square integrates to $a$ since
$(P-d)P=2d/C$. Integrating the first moment gives
$$
 q-D\ \ge\ a+\log\rho+\frac{2d}{\rho}-\frac{4d}{P}. \tag{AX}
$$
The degenerate purely decreasing profile has $C=d=0$ and the
last term is zero. In the feasible range $P\ge\rho$.
Differentiating $p_*=P-d$ with respect to $d$ gives
$C p_*'=2p_* /(P(2p_*+d))$, hence the right side of
(AX) is nondecreasing in $T$ with $a,\rho$ fixed.
All clipped profiles used here are Lipschitz. The bound applies
to the original $C^3$ objectives whether or not the sharp
scalar profile has a curvature derivative at each breakpoint.

For $a\le0.45$ the earlier upper bound on $W$ is below $0.88$.
For larger $a$, if $W\ge0.88$ then one can use
$T=\max(T_{\min},0.88+\kappa\rho)$ in (AX) when it does not
exceed $T_{\max}$. The remaining cost is at most
$0.43-\omega(0.873)+\omega(a)$ because
$D\ge\omega(\lambda)-\omega(a)$ in the $-a$ clock.
The code compares these bounds over the full two-dimensional
$(a,\rho)$ rectangle. The common $a$ cancels. For interval
evaluation it uses $4d/P=8/(1+\sqrt{1+8/(Cd)})$ and the value
zero at $Cd=0$. All 8168 terminal boxes are excluded by rational
tests of distance feasibility or cost. The code also verifies
the logarithmic margins for the two radius bounds.


    python3 checks/check_reverse_domain.py

## Propagating the terminal distance along the first ray

The following intervals apply for any terminal range
$V_1\in[v_-,v_+]$. Besides the global caps above, use
$$
 V\in[v_-(1-a),v_+/(1-a)],\qquad
 \frac{R}{1+R}\le1-\frac{1-a}{1+v_+}.
$$
Put $B(a)=(1-a)^{-2}-1$. Then
$$
 \frac{a}{1+a}-VB(a)\le U\le\frac{a}{1-a}+VB(a),\qquad
 \frac{\kappa}{1+a}-VB(a)\le U-W\le\frac{\kappa}{1-a}+VB(a).
$$
In fact $\dot V=cV$, so any two positions a remaining intrinsic
length $s$ apart have $V$ ratio between $e^{-s}$ and $e^s$. The
remaining length is at most $-\log(1-a)$. In backward arc length,
$U$ satisfies $U'=1-uU+2bV$ with terminal value zero. Its
inhomogeneous term 1 contributes exactly the remaining distance
$T$ in current units, between $a/(1+a)$ and $a/(1-a)$. The mixed
term has magnitude at most
$$
 \int_0^s 2V\exp(2(s-\tau))\,d\tau
 = V(e^{2s}-1).
$$
One factor of the exponential bounds the longitudinal integrating
factor and the other bounds the earlier $V$ by the current $V$.
For $U-W$, the same evolution has homogeneous initial data
$\kappa$ and the term 1 is absent. The homogeneous factor is the
ratio of the endpoint to current unit tangent, between $1/(1+a)$
and $1/(1-a)$ by scalar integration in the decrement clock.
This proves the asserted intervals. In particular at small $a$,
the reachable choices of $U$ contract to zero and the reachable
choices of $W$ contract to $-\kappa$.

## A midpoint bound that uses the decrease already accrued

Let $t=R/(1+R)$, $t_*=0.904$ and
$\psi(t)=\log((2-t)^2/[4(1-t)])$. Under a first comparison failure,
$r(X)\le r_1+q-D$ and $r(Y)<r_1-q$. The midpoint estimate therefore
gives $\psi(t)<2r_1-D\le 1.14-D$. The decrement clock yields
$$
 D\ge\int_a^\lambda\frac{b}{1+b}\,db
 \ge\frac{\lambda^2-a^2}{2(1+\lambda)}
 \ge D_-(a):=\max\left\{0,\frac{0.873^2-a^2}{2(1+0.873)}\right\}.
$$
The last inequality uses $a\le\lambda$ and monotonicity in
$\lambda$. Convexity, $\psi(t_*)>1.14$ and
$\psi'(t_*)=t_*/[(1-t_*)(2-t_*)]$ give the exact cap
$$
 t<t_*-\frac{D_-(a)}{\psi'(t_*)}. \tag{MC}
$$
Its right side is nondecreasing in $a$. It is convex on the two
separate intervals split at $a=0.873$.

## Closed threshold 0.873125

**Theorem.** Suppose there is an attained global minimum and
the exact searches attain their minima. If $\lambda_N\le0.873125$
and the open ball of radius $0.567$ in the initial Hessian norm
at $X_N$ lies in the domain, then $\delta_{j+1}\le\delta_j$
for every $j\ge N$. This includes the closed class.

The [earlier midpoint theorem](midpoint.md) covers
$\lambda_N\le0.873$ and rules out later failures for
$\lambda_N\le0.875$. For a possible first failure in the remaining
interval, use the residual cap and the bounds $0.31<q<0.57$ and
$0.5<V_1<2.66$. Apply the same forward trial and the same ten
comparison splines as in the earlier proof, adding the constant
$1/20000$ to the fifth spline and rescaling the $a$ grid
rescaled to the new threshold. On each spline interval replace
the compactified radius cap by the smaller of (MC) and
$1-(1-a)/3.66$, evaluated at its largest $a$. The cap is
constant on that interval. In adaptive subdivision, exclude a
motion box if its radius or its $(U,V)$ bounds are incompatible
with the propagated intervals above. The starting inequality is
checked at both cost endpoints and the terminal comparison
is orthogonal. The Bernstein degree is still $(2,3,8)$.

| Table | Range of $q$ | Terminal boxes |
| --- | --- | ---: |
| `mid0` | $[0.31,0.37]$ | 4053 |
| `mid1` | $[0.37,0.39]$ | 5917 |
| `mid2` | $[0.39,0.40]$ | 6104 |
| `mid3` | $[0.40,0.41]$ | 7712 |
| `mid4-refined` | $[0.41,0.42]$ | 9351 |
| `mid5` | $[0.42,0.43]$ | 9539 |
| `mid6` | $[0.43,0.44]$ | 6867 |
| `mid7` | $[0.44,0.46]$ | 6148 |
| `mid8` | $[0.46,0.50]$ | 4329 |
| `mid9` | $[0.50,0.57]$ | 3861 |

    python3 checks/check_midpoint_refinement.py
