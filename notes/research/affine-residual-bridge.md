# Delayed affine-slice guarantees at 0.958 and 0.975

In the [attained affine-slice classes](slices.md), the residual after
one exact Newton step from decrement at most $0.958$ is at most $0.872$.
If $r\le0.872$ and the current decrement exceeds $0.956$, the next
step halves the residual. Consequently, from a start with decrement at
most $0.958$, the exact decreases from the **second** iteration onward
are nonincreasing. A start at decrement at most $0.975$ gives the
same guarantee from the **third** iteration onward. The initial
comparison at $0.958$ remains open.

The proof uses the normalized scalar product comparisons for affine
sums, positive definite matrix pencils, and hyperbolic log terms,
with the weight, positivity, and attainment assumptions of the scalar
comparison. In particular, a scalar comparator can be restricted to
the segment toward the attained minimizer. Its maximizing coordinate
need not have vanishing derivative at that segment's endpoint.

## First-step remainder

For a start of decrement at most $\Lambda$, let $p$ be the largest
unnormalized scalar speed and $q$ the norm of its companions. When
$p\le0.75$, the earlier $0.85$ comparison halves the initial residual,
which is less than $2R$ by the bound
$\Lambda^2\omega_*(0.75)/0.75^2$. If $p>0.75$ and its comparator time
is at most one, the same conclusion follows from the $0.7$ comparison
and the initial residual bound $\Lambda^2+\omega_*(q)$.

Otherwise use the earlier $A_1+B_1$ upper bound on the remainder,
selecting a trial simultaneously for each largest-speed interval.
If the comparator time in the largest coordinate is below the trial,
truncate to it as in the preceding proof. The largest remaining
component is then zero, and the companion bound is increasing in
trial time. The $B_1$ term is convex in $q^2$. The $A_1$ term is convex
in $p^2$ on an interval with lower endpoint $p_-$ whenever
$(1+s p_-)^2\ge s^3(1-p_-)^2$. The verifier uses this explicit test,
allowing comparison times up to five. It certifies

| Initial decrement at most | Residual after one step at most |
| --- | --- |
| $0.958$ | $0.872$ |
| $0.960$ | $0.897$ |
| $0.962$ | $0.924$ |
| $0.975$ | $1.15$ |

## Halving above the proven tail threshold

For $r\le0.872$, a failure of halving requires $\delta<0.436$. The
standard damped comparison $\delta\ge\omega(\lambda)$ then gives
$\lambda<1.2445$. Cover $0.956<\lambda\le1.2445$ by the three
intervals in the checker. Their different trials allow us to retain
the lower and upper norm bounds of the companions simultaneously.

For any candidate scalar speed $p$, put $q$ for the companion norm.
A common trial $v$ with $v\max(p,q)<1$ gives the independent lower
comparison
$$
 \delta\ \ge\ V_v(p)+V_v(q),\qquad V_v(x)=v x^2-\omega_*(v x).
$$
Indeed the upper scalar curvature models sum to no more than
$\omega_*(v q)$ for the companions, by convexity in squared speed.
The function $V_v$ is concave in $x^2$, so its minimum over a norm
interval is attained at an endpoint. Each speed box first checks
this lower comparison at $v=1/(1+\max(p_+,q_+))$.

Fix a row of the certificate. Let $s$ denote its long trial and $d$
its short-speed cutoff. If a speed greater than $d$ has comparator
time below $s$, use the short trial $t$ when the largest speed is at
most the row cutoff $P$. Negative $B(P,t)$ and $s\le2t$ prevent the
short coordinate from giving a positive contribution to $r-2D(t)$.
Any positive scalar contributor has speed above the row's lower
contributor bound and comparator time greater than $2t$, by the
scalar endpoint and middle comparisons. Thus its companions include
the short coordinate and have norm at least $d$. Their norm is
also between the bounds from the row's decrement interval and the
chosen contributor-speed interval. The concave lower curve $V_t$
is tested at those companion norm endpoints. If the largest speed
exceeds $P$, the remaining norm is less than $d$, so the short
coordinate must be the largest. Use the row's other short trial.
The $B$ bound for the short coordinate and the small remaining norm
bounds then exclude positive excess in every coordinate.

In the long case use trial $s$. Since $B(d,s)<0$, every positive
scalar contributor has comparator time greater than $2s$. It also
has speed above the row's long contributor bound by the $A$ test.
The companion cutoff $c\ge d$ is chosen so at most one companion
is above $c$. The lower bound if one is above $c$ is
$\log(1+sc)-sc/(1+sc)$ for it, by integrating lower curvature back
from its nonpositive trial derivative. Every other companion gives
a nonnegative trial decrease. If all companions are at most $c$,
the lower bound for their group is
$q^2[s-\omega_*(s\min(q,c))/\min(q,c)^2]$.
Beyond $q=c$ this is at least $V_s(c)>0$. The verifier can use the
minimum of $V_s(\min(q,c))$ at the two interval endpoints and the
high-companion lower bound if the box allows that case.

In each remaining short or long box let $I$ be the resulting lower
companion decrease. The earlier scalar excess test gives a lower
decrease greater than $0.436-I$ for the positive contributor. For
completeness, if its trial displacement is $x=s p$ and the remaining
scalar decrement is $z$, then $D\ge\log(1+x)-(1-z)x/(1+x)$ by the
backward curvature model. The assumed positive excess implies
$\omega_*(z)\ge D$ when $z<1$. At a positive target $H'$ it suffices
to check $\omega_*(z_0)<H'$ and
$\log(1+x)-(1-z_0)x/(1+x)>H'$. This follows from concavity in $D$
of the lower model with $z=\omega_*^{-1}(D)$ and from its value at
$D=0$. The checker applies this with an outward upper target
$H'\ge0.436-I$. Thus the total exact decrease would exceed $0.436$,
a contradiction.

If an iterate after the initial step has decrement at most $0.956$,
invoke the [proven full tail](slice-dual-certificate.md) from it.
Until the first such iterate, the residual stays below $0.872$ and
halves. Each of those steps ensures that the next decrease is at
most the current decrease, including across a transition to the
$0.956$ range. This yields the delayed conclusion without needing
an a priori bound on the next decrement.

More generally, start at any iterate with $r\le 0.872+k\omega(0.956)$,
where $k$ is a nonnegative integer. A decrement at most $0.956$ before
the $k$-th step already gives the full conclusion from that iterate.
Otherwise, the standard decrease at each of the first $k$ steps is at
least $\omega(0.956)$. The residual after those $k$ steps is then at
most $0.872$, where the same halving argument gives the full tail.
From $\lambda_N\le0.975$, the first step gives $r_{N+1}\le1.15$.
The exact checker verifies $1.15<0.872+\omega(0.956)$, so at most
one more step is needed. In particular $\delta_{N+3}\le\delta_{N+2}$,
with all subsequent comparisons ordered as well.

    python3 checks/check_affine_residual_bridge.py
