# A narrow tail-threshold bracket for two equally weighted logarithms

**Theorem.** For the two-coordinate tilted sum of logarithms
$$
 f(x,y)=x-\log x+y-\log y\qquad(x,y>0),
$$
the optimal universal initial decrement threshold for a nonincreasing
tail satisfies
$$
 0.96236950\ \le \tau_{\log,2}\ <\ 0.96236956.
$$
The same universal threshold applies to its invertible affine
reparametrizations and the class of two logarithms of independent
positive affine forms with a common weight at least one, plus an
affine tilt, with attained minima. The lower bound holds for exact
line searches and the upper bound is an immediate strict failure
with two unit weights. No equality with the threshold for
general affine sums or unequal log weights is asserted.

## Exact two-step expressions

After scaling the positive tilted coordinates, take the displayed
unit-weight objective. For initial signed coordinates
$p=1-x$, $q=1-y$, the initial squared decrement is $S=p^2+q^2$.
The point on the Newton ray is
$((1-p)(1+t p),(1-q)(1+t q))$. The stationarity condition is
$$
 \frac{t p^2}{1+t p}+\frac{t q^2}{1+t q}=S.
$$
Clearing the positive denominators gives
$$
 A t^2+B t-S=0,\qquad
 A=pq(p+q-S),\quad B=S(1-p-q).
$$
The strictly convex exact search has the first positive root,
which can be written $2S/(B+\sqrt{B^2+4AS})$.
The expression also covers a vanishing $A$ whenever the root
is finite. At a stationary pair no step is needed.
The next signed coordinates and the decrease are
$$
 P=p[1-t(1-p)],\quad Q=q[1-t(1-q)],\qquad
 D(p,q)=\sum_{u=p,q}[\log(1+t u)-(1-u)t u].
$$
Apply the same operations at $(P,Q)$ to find the second decrease.
The product residual at $(P,Q)$ is
$-P-\log(1-P)-Q-\log(1-Q)$.

## Finite interval comparison

For the lower bound it suffices to check
$\lambda\in[0.95,0.96236950]$ by the earlier affine-slice theorem.
By swapping the coordinates, let $|p|\ge |q|$. Use
$$
 p=\epsilon_1\lambda/\sqrt{1+v^2},\qquad
 q=\epsilon_2 v\lambda/\sqrt{1+v^2},\quad 0\le v\le1,
$$
and check all four signs. The checker uses the quadratic root
and positive ray-slack enclosures. If the entire second residual
upper bound is below the first decrease's lower bound, no
second root is needed. Otherwise bound
$G(p,q)=D(P,Q)-D(p,q)$ and use first derivative comparisons.

The envelope formula for $D$ is
$D_p=2tp-t^2p/(1+tp)$ and similarly for $q$.
By implicit differentiation of the stationarity condition,
$$
 t_p=-\frac{2p(t/(1+tp)-1)-t^2p^2/(1+tp)^2}
 {p^2/(1+tp)^2+q^2/(1+tq)^2}.
$$
The ordinary chain rule gives $G_\lambda,G_v$.
If an interval derivative has fixed sign, the verifier
checks the corresponding face of its rectangular box.
Otherwise test the center using the derivative magnitude
bounds times the corresponding half widths. Subdivide only
when neither the face reduction nor
the center comparison settles the sign. All operations
use rational intervals with outward rounding, including
the square roots and logarithms. The four sign charts
take 243, 346, 1653, and 59 terminal boxes.

For persistence a separate interval check verifies that
after the first step one has either $\lambda_1\le0.95$
or $r_1\le0.8$. The former enters the proven monotone
range and the latter enters the low-residual halving
range. The continuation check uses 98, 12, 194, and 6 boxes
in the same four charts. This checks the full tail rather than assuming
the decrement decreases.

## Strict two-log upper witness

Use first affine coordinate lengths
$(1.364992425595,0.537293479095)$ and logarithmic signs
$(+1,-1)$ in the [finite profile parametrization](finite-slice-profiles.md).
Compute the rational second trial by the scalar multiplier
with its mixed equation imposed exactly. The trial lies
in the two true logarithmic regions and has negative
directional derivative at its start. The exact check gives
$$
 0.96236955<\lambda_0<0.96236956,\qquad
 \delta_1-\delta_0>7.9\cdot10^{-8}.
$$
The two affine forms are independent and the positively
tilted logarithms have compact sublevels. Thus feasibility,
global attainment, and exact ray attainment all hold.

For independent forms and a common weight $\mu\ge1$,
divide the objective by $\mu$ and scale the two tilted
positive coordinates. Attainment forces positive linear
tilts in those coordinates. The rays are unchanged and
the initial decrement for the unit-weight objective is
the original one divided by $\sqrt\mu$. This transfers the
lower bound for the union over weights. For a fixed common
weight $\mu$ the entire threshold scales by $\sqrt\mu$.
The union includes the unit-weight witness.
An attained exact search on an open convex restriction is
stationary and still minimizes the same full ray, so the
argument also covers such restrictions.

    python3 checks/check_two_log_threshold.py
